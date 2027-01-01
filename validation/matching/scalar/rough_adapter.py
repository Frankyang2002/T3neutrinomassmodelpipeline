"""Strict, lossless Stream-1/2 -> existing Workstream-C input adapter.

The producer's numerical tensors, not its display names, establish the bridge.
Native RGBeta beta-coordinate trajectories alone CANNOT determine the full
Matchete-normalised real quartic tensor or the scalar coordinate rotation.
Those objects must be supplied independently with explicit conventions.

Only C-owned temporary files are written; no A/B product is modified.
"""
from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import json
import math
import re
from typing import Any

import numpy as np

from Numerical.matching.mass_basis.ScalarMassBasis import n_real, normalize_model, scalar_labels
from Numerical.Pipeline import B_FORMAT, W_FORMAT, Q_CONVENTION, W_CONVENTION


class AdapterBlocked(ValueError):
    """Explicitly unavailable or inconsistent numerical producer input."""


@dataclass(frozen=True)
class PreparedPair:
    wilson: Path
    background: Path
    provenance: dict


def _sha(path: Path) -> str:
    h = sha256()
    with path.open('rb') as stream:
        for buf in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(buf)
    return h.hexdigest()


def _read_input(path: Path, *, nominal_npz: str) -> tuple[dict, dict, dict]:
    if not path.is_file():
        raise AdapterBlocked(f'Missing producer manifest: {path}')
    try:
        meta = json.loads(path.read_text(encoding='utf-8-sig'))
    except (ValueError, UnicodeError) as exc:
        raise AdapterBlocked(f'Invalid manifest {path}: {exc}') from exc
    if not isinstance(meta, dict):
        raise AdapterBlocked(f'{path}: expected JSON object')
    npzname = meta.get('tensor_npz', nominal_npz)
    if not isinstance(npzname, str) or not re.fullmatch(r'[A-Za-z0-9_.-]+\.npz', npzname):
        raise AdapterBlocked('Input NPZ must be a sibling basename')
    npz = path.with_name(npzname)
    if not npz.is_file():
        raise AdapterBlocked(f'Missing producer tensor NPZ: {npz}')
    digest = _sha(npz)
    for key in ('tensor_npz_sha256', 'npz_sha256', 'background_npz_sha256'):
        if key in meta and meta[key] != digest:
            raise AdapterBlocked(f'{key}: failed original producer checksum')
    outputs = meta.get('outputs', {})
    if isinstance(outputs, dict) and npz.name in outputs and outputs[npz.name] != digest:
        raise AdapterBlocked('Producer output-hash record disagrees with NPZ')
    with np.load(npz, allow_pickle=False) as loaded:
        arrays = {key: loaded[key].copy() for key in loaded.files}
    return meta, arrays, {'json_path':str(path), 'npz_path':str(npz),
                          'json_sha256':_sha(path), 'npz_sha256':digest}


def _numerical_array(value: Any, label: str, *, shape: tuple[int, ...] | None = None,
                     real: bool = False) -> np.ndarray:
    if value is None:
        raise AdapterBlocked(f'Missing required numerical array: {label}')
    a = np.asarray(value)
    if a.dtype.kind not in 'fiuc':
        raise AdapterBlocked(f'{label}: expected numeric real/complex array')
    if shape is not None and a.shape != shape:
        raise AdapterBlocked(f'{label}: expected {shape}; received {a.shape}')
    if not np.isfinite(a).all():
        raise AdapterBlocked(f'{label}: nonfinite data')
    if real and np.max(abs(a.imag)) > 1e-10 * max(1., float(np.max(abs(a.real)))):
        raise AdapterBlocked(f'{label}: imaginary components in real-field tensor')
    return np.asarray(a.real if real else a, dtype=np.float64 if real else np.complex128)


def _identity_fields(meta: dict, model: str, *, label: str) -> dict:
    """Require genuine shared provenance rather than deriving matching IDs from model."""
    if normalize_model(meta.get('model', '')) != model:
        raise AdapterBlocked(f'{label} model mismatch')
    ids = {}
    for key in ('matching_context_id', 'matched_seed_id', 'lagrangian_source_id'):
        value = meta.get(key)
        if not isinstance(value, str) or not value.strip():
            raise AdapterBlocked(f'{label} missing {key}; cannot assert same A/B input state')
        ids[key] = value
    mf = meta.get('mu_f_gev', meta.get('MF_gev'))
    ms = meta.get('mu_s_gev', meta.get('MS_gev'))
    try:
        mf, ms = float(mf), float(ms)
    except (TypeError, ValueError) as exc:
        raise AdapterBlocked(f'{label} missing explicit MF and MS scale') from exc
    if not (math.isfinite(mf) and math.isfinite(ms) and mf > ms > 0):
        raise AdapterBlocked(f'{label}: invalid MF > MS > 0')
    if abs(ms - 1e3) > 1e-9:
        raise AdapterBlocked(f'{label}: rough benchmark requires MS=1000 GeV, got {ms}')
    if meta.get('scheme') != 'MSbar' or meta.get('units') != 'GeV':
        raise AdapterBlocked(f'{label}: requires declared MSbar and GeV conventions')
    if type(meta.get('synthetic_fixture')) is not bool:
        raise AdapterBlocked(f'{label}: synthetic_fixture must be declared explicitly')
    return {**ids, 'model':model, 'mu_f_gev':mf, 'mu_s_gev':ms,
            'scheme':'MSbar', 'units':'GeV',
            'synthetic_fixture':meta['synthetic_fixture']}


def _same_input(w: dict, b: dict) -> None:
    for key in ('matching_context_id','matched_seed_id','lagrangian_source_id',
                'mu_f_gev','mu_s_gev','synthetic_fixture'):
        if w[key] != b[key]:
            raise AdapterBlocked(f'Cross-stream mismatch: {key} ({w[key]!r} != {b[key]!r})')
    if not w['synthetic_fixture'] and any('synthetic' in w[k].lower() for k in
                                         ('matching_context_id','matched_seed_id','lagrangian_source_id')):
        raise AdapterBlocked('Synthetic provenance cannot be relabelled as a genuine model')


def _documented_scalar_labels(model: str, basis_id: str, *,
                              full_wilson: np.ndarray | None = None,
                              lepton_indices: Any = None) -> list[str] | None:
    """Recover labels ONLY from an exact, already-declared component-frame ID.

    This supplies labels for known ordered coordinates; it does not perform a
    Matchete/RGBeta transform or infer the coordinates from array dimensions.
    """
    if basis_id == f'{model}:canonical_interleaved':
        return scalar_labels(model)
    if basis_id == f'{model}:native_named':
        return scalar_labels(model, 'native_named')
    if basis_id == 'T3_RGBeta_reference_Weyl45_real_interleaved_v1':
        from validation.rge.wilson.basis import build_basis
        basis = build_basis(model)
        if full_wilson is not None:
            if np.shape(full_wilson) != (basis.nf,basis.nf,basis.ns,basis.ns):
                raise AdapterBlocked('A standard Weyl45 basis ID conflicts with full Wilson shape')
            if lepton_indices != [list(x) for x in basis.leptons]:
                raise AdapterBlocked('A standard Weyl45 basis ID conflicts with lepton index map')
        return list(basis.scalar_labels[4:])
    return None


def _source_scalar_labels(meta: dict, data: dict, model: str,
                          tensor: np.ndarray) -> tuple[list[str], str]:
    """Attach A heavy labels via source indices, never from B dimensions.

    Explicit source labels win, while the known reference ordered bases may
    reconstruct absent labels only when every scalar index is standard.
    """
    n = n_real(model)
    labels = data.get('scalar_source_real_labels')
    basis_id = data.get('scalar_basis_id')
    if not isinstance(basis_id, str) or not basis_id:
        raise AdapterBlocked('A scalar_basis_id missing: cannot identify component frame')
    if labels is not None:
        if not isinstance(labels,list) or len(labels)!=n or len(set(labels))!=n or not all(isinstance(x,str) and x for x in labels):
            raise AdapterBlocked('A source scalar labels malformed or incomplete')
        return labels, 'explicit_A_manifest'
    full_labels = meta.get('scalar_full_real_labels')
    if full_labels is None:
        nested = meta.get('basis')
        if isinstance(nested,dict):full_labels = nested.get('scalar_labels')
    heavy = data.get('heavy_source_indices')
    if isinstance(full_labels,list):
        if (len(full_labels)!=n+4 or len(set(full_labels))!=n+4 or
                not isinstance(heavy,list) or len(heavy)!=n or
                any(type(i) is not int or i<0 or i>=n+4 for i in heavy)):
            raise AdapterBlocked('A explicit full scalar labels/indices are inconsistent')
        h = data.get('higgs_source_indices')
        if [full_labels[i] for i in h] != ['H[1,R]','H[1,I]','H[2,R]','H[2,I]']:
            raise AdapterBlocked('A full scalar labels and Higgs index map disagree')
        return [full_labels[i] for i in heavy], 'indexed_A_full_scalar_labels'
    known = _documented_scalar_labels(model,basis_id,full_wilson=tensor,
                       lepton_indices=data.get('lepton_indices'))
    if known is None:
        raise AdapterBlocked('A source scalar labels missing; unrecognised scalar_basis_id '
                             f'{basis_id!r}; supply explicit scalar_source_real_labels')
    if (data.get('higgs_source_indices')!=[0,1,2,3] or
            data.get('heavy_source_indices')!=list(range(4,4+n))):
        raise AdapterBlocked('A standard basis ID cannot reconstruct labels for permuted scalar indices')
    return known, 'declared_standard_A_basis_id'


def _background_scalar_labels(meta: dict, model: str) -> tuple[list[str],str]:
    """Require explicit heavy labels or a completely specified standard basis."""
    n = n_real(model)
    supplied = meta.get('scalar_background_real_labels')
    if supplied is not None:
        if (not isinstance(supplied,list) or len(supplied)!=n or
                len(set(supplied))!=n or not all(isinstance(x,str) and x for x in supplied)):
            raise AdapterBlocked('B source scalar labels malformed or incomplete')
        return supplied,'explicit_B_manifest'
    full=meta.get('scalar_full_real_labels')
    if isinstance(full,list) and len(full)==n+4 and len(set(full))==n+4:
        h=['H[1,R]','H[1,I]','H[2,R]','H[2,I]']
        if not all(x in full for x in h):
            raise AdapterBlocked('B full scalar labels do not identify all Higgs components')
        if meta.get('format') == B_FORMAT and full[:4] != h:
            raise AdapterBlocked('Canonical B format contradicts non-Higgs-first full labels')
        return [x for x in full if x not in h], 'B_full_real_scalar_labels'
    bid=meta.get('background_scalar_basis_id')
    known=_documented_scalar_labels(model,bid)
    if known is None:
        raise AdapterBlocked('B scalar_background_real_labels absent and background basis '
                             f'{bid!r} is not an attested standard scalar basis')
    if meta.get('format',meta.get('schema'))!='t3-parallel-c-background-input-v1' and \
            meta.get('quartic_scalar_order')!='H_RI_interleaved_then_heavy_background_v1':
        raise AdapterBlocked('B native array scalar ordering was not independently declared')
    return known,'declared_standard_B_basis_id'


def _source_wilson(meta: dict, z: dict, model: str, identity: dict) -> tuple[dict,dict]:
    n = n_real(model)
    fmt = meta.get('format')
    if fmt == W_FORMAT:
        if meta.get('canonical_wilson_convention') != W_CONVENTION:
            raise AdapterBlocked('Workstream A does not declare the C no-factorial Wilson basis')
        if 'C_psi2phi2_ms' not in z:
            raise AdapterBlocked('Canonical Wilson endpoint lacks full C_psi2phi2_ms')
        data = {k:np.asarray(v) for k,v in z.items()}
        out = {**meta, **identity, 'model':model, 'format':W_FORMAT,
               'tensor_npz':'wilson_at_MS.npz'}
    elif fmt == 't3-parallel-a-wilson-output-v1':
        if (meta.get('all_F_integrated_out_at_MF') is not True or
            meta.get('both_S1_S2_remain_until_MS') is not True or
            meta.get('no_posthoc_fixed_order_leading_log') is not True or
            meta.get('C5_mutual_mixing_present') is not True):
            raise AdapterBlocked('Legacy A output is not a verified fermion-first full EFT1 endpoint')
        basis = meta.get('basis', {})
        if not isinstance(basis, dict):
            raise AdapterBlocked('Missing A full Weyl/real scalar basis')
        fermion_labels = basis.get('fermion_labels')
        scalars = basis.get('scalar_labels')
        if not isinstance(fermion_labels,list) or not isinstance(scalars,list):
            raise AdapterBlocked('Missing A ordered fermion/scalar label lists')
        if len(set(fermion_labels)) != len(fermion_labels) or len(set(scalars)) != len(scalars):
            raise AdapterBlocked('A basis contains duplicated field labels')
        if len(scalars) != 4+n or scalars[:4] != ['H[1,R]','H[1,I]','H[2,R]','H[2,I]']:
            raise AdapterBlocked('A Higgs basis is not canonical H(real,imag) interleaved')
        try:
            lep = [[fermion_labels.index(f'L[{p},{w}]') for w in (1,2)] for p in (1,2,3)]
        except ValueError as exc:
            raise AdapterBlocked('A full tensor has no complete three-generation lepton doublets') from exc
        c = _numerical_array(z.get('C_full'), 'A/C_full',
                             shape=(len(fermion_labels),)*2+(4+n,)*2)
        if meta.get('C5_projection_definition') != 'C5[p,q]=4*C[L[p,1],L[q,1],H[2,R],H[2,R]]':
            raise AdapterBlocked('A C5 normalization not known to agree with Workstream C')
        out = {**identity, 'model':model, 'format':W_FORMAT,'tensor_npz':'wilson_at_MS.npz',
               'canonical_wilson_convention':W_CONVENTION,
               'wilson_evolved_to_ms':True,'includes_eft1_weinberg':True,
               'legacy_direct_llss_to_c5_log_added':False,
               'scalar_basis_id':basis.get('basis_id'),
               'scalar_source_real_labels':scalars[4:],
               'lepton_indices':lep,
               'higgs_source_indices':list(range(4)),
               'heavy_source_indices':list(range(4,4+n)),
               'wilson_adm_certified':False, 'wilson_dim5_closure_certified':False,
               'signed_GammaCC_to_Weyl_certified':False,
               'source_A_format':fmt}
        data = {'C_psi2phi2_ms':c}
        if 'C5_EFT1_MS' in z:
            data['C5_EFT1_ms']=_numerical_array(z['C5_EFT1_MS'],'A/C5_EFT1_MS',shape=(3,3))
        # A's optional linearised leading log is diagnostic only and is NOT inserted.
    else:
        raise AdapterBlocked(f'Unrecognised A format {fmt!r}. Export a declared C-v1 endpoint')
    # The existing threshold preflight checks full Weyl pair symmetry and C5 purity.
    full=data['C_psi2phi2_ms']
    labels,origin=_source_scalar_labels(meta,out,model,full)
    out['scalar_source_real_labels']=labels
    out['scalar_labels_origin']=origin
    return out, data


def _end_of_eft1(z: dict, *, name: str, ms: float) -> np.ndarray:
    """Numerically select MS endpoint of a genuine descending RGBeta trajectory."""
    key = 'eft1__' + name
    if key not in z:
        raise AdapterBlocked(f'B missing {name} at MS, neither canonical nor eft1__ trajectory')
    mu = _numerical_array(z.get('mu_eft1_gev'),'B/mu_eft1_gev',real=True)
    if mu.ndim != 1 or len(mu)<2 or not np.all(np.diff(mu)<0) or not np.isclose(mu[-1],ms,rtol=1e-10,atol=1e-8):
        raise AdapterBlocked('B trajectory must descend and terminate at the common MS')
    traj = _numerical_array(z[key],key)
    if traj.shape[0] != len(mu):
        raise AdapterBlocked(f'B/{key}: time axis differs from EFT1 scales')
    return traj[-1]


def _sm_from_b(meta: dict, z: dict, ms: float) -> tuple[dict, dict]:
    sm = meta.get('sm_couplings_at_ms')
    if isinstance(sm, dict) and all(k in sm for k in ('gY','g2','g3','lambdaH')):
        constants = {}
        for k in ('gY','g2','g3','lambdaH'):
            val = _numerical_array(sm[k],f'B/{k}',shape=(),real=True)
            constants[k] = float(val)
    else:
        constants={}
        for k in ('gY','g2','g3','lambdaH'):
            v = _numerical_array(_end_of_eft1(z,name=k,ms=ms),f'B/{k} at MS',shape=(),real=True)
            constants[k]=float(v)
    matrices={}
    for k in ('ye','yu','yd'):
        src=z.get(k)
        if src is None:
            src=_end_of_eft1(z,name=k,ms=ms)
        matrices[k]=_numerical_array(src,'B/'+k,shape=(3,3))
    return constants, matrices


def _permute_full_scalar_axes(meta:dict, n:int, z:dict) -> tuple[np.ndarray, np.ndarray | None]:
    """Require an actual Higgs-first scalar component map, not positional renaming."""
    q=_numerical_array(z.get('quartic_real_full_ms'),'B/full scalar quartic',shape=(4+n,)*4,real=True)
    channels = z.get('quartic_real_channels_ms')
    if channels is not None:
        channels=_numerical_array(channels,'B/quartic channels',real=True)
        if channels.ndim != 5 or channels.shape[1:] != (4+n,)*4:
            raise AdapterBlocked('B full quartic channels have incorrect shape')
    if meta.get('format')==B_FORMAT:
        return q,channels
    full_labels=meta.get('scalar_full_real_labels')
    if isinstance(full_labels,list) and len(full_labels)==n+4:
        targets=['H[1,R]','H[1,I]','H[2,R]','H[2,I]']
        try:
            hidx=[full_labels.index(x) for x in targets]
        except ValueError as exc:
            raise AdapterBlocked('B full quartic labels lack standard Higgs R/I components') from exc
        order=hidx+[i for i in range(n+4) if i not in hidx]
        if len(set(full_labels))!=n+4:
            raise AdapterBlocked('B full scalar labels are duplicated')
        for ax in range(4):q=np.take(q,order,axis=ax)
        if channels is not None:
            for ax in range(1,5):channels=np.take(channels,order,axis=ax)
        # The heavy basis of the mass matrix must be in the same relative order.
        listed=[full_labels[i] for i in order[4:]]
        declared = meta.get('scalar_background_real_labels')
        if declared is not None and listed != declared:
            raise AdapterBlocked('B full quartic and mass/background heavy-scalar label ordering mismatch')
    elif meta.get('quartic_scalar_order') != 'H_RI_interleaved_then_heavy_background_v1':
        raise AdapterBlocked('B full real quartic lacks explicit Higgs-first axis convention')
    return q,channels


def _source_background(meta: dict, z: dict, model: str, identity: dict) -> tuple[dict,dict]:
    fmt=meta.get('format',meta.get('schema'))
    if fmt not in (B_FORMAT,'t3-parallel-B-background-v1'):
        raise AdapterBlocked(f'Unrecognised B format {fmt!r}')
    if meta.get('quartic_potential_convention') != Q_CONVENTION or meta.get('quartic_inventory_status') != 'full_tensor':
        raise AdapterBlocked('B full Matchete/RGBeta-to-V4/4! quartic tensor is not declared complete')
    n=n_real(model)
    q,channels=_permute_full_scalar_axes(meta,n,z)
    m=z.get('mass_squared_gev2_ms')
    if m is None:
        # Native B's mS1Sq/mS2Sq are NOT silently turned into a mass Hessian.
        # This path is allowed only when the owner explicitly attests to the
        # source quadratic convention and the canonical mass frame.
        if meta.get('mass_hessian_constructor') != 'explicit_t3_native_quadratic_v1':
            raise AdapterBlocked('B lacks full scalar mass Hessian; native mS* beta variables are not sufficient without an attested mass-basis conversion')
        if meta.get('background_scalar_basis_id') != model+':canonical_interleaved':
            raise AdapterBlocked('Native quadratic constructor requires the canonical-interleaved mass frame')
        from Numerical.matching.mass_basis.ScalarMassBasis import from_parameters
        s1=complex(_end_of_eft1(z,name='mS1Sq',ms=identity['mu_s_gev']))
        s2=complex(_end_of_eft1(z,name='mS2Sq',ms=identity['mu_s_gev']))
        if max(abs(s1.imag),abs(s2.imag))>1e-10:
            raise AdapterBlocked('Real scalar mass-square parameters must be real')
        mu=(complex(_end_of_eft1(z,name='muT3',ms=identity['mu_s_gev']))
            if model in ('B_-1','C_-1','A_-2','A_+0','D_-2','D_+0','E_-2','E_+0') else None)
        m=from_parameters(model,s1.real,s2.real,mu_sq=mu).mass2_canonical_gev2
    elif np.asarray(m).shape == (4+n,4+n):
        if not isinstance(meta.get('scalar_full_real_labels'),list):
            raise AdapterBlocked('Full H+S Hessian requires explicit full scalar ordering')
        original=meta['scalar_full_real_labels']
        hidx=[original.index(x) for x in ('H[1,R]','H[1,I]','H[2,R]','H[2,I]')]
        heavy=[i for i in range(n+4) if i not in hidx]
        m=_numerical_array(m,'B/H+S Hessian',real=True)
        if np.max(abs(m[np.ix_(hidx,heavy)]))>1e-9*max(1.,np.max(abs(m))):
            raise AdapterBlocked('B Hessian mixes Z2-even Higgs with Z2-odd heavy scalars')
        m=m[np.ix_(heavy,heavy)]
    m=_numerical_array(m,'B/heavy scalar Hessian',shape=(n,n),real=True)
    R=_numerical_array(z.get('R_wilson_from_background'), 'B/Wilson-to-background rotation',shape=(n,n),real=True)
    if not np.allclose(R@R.T,np.eye(n),rtol=1e-10,atol=1e-10):
        raise AdapterBlocked('B claimed scalar rotation is not orthogonal')
    b_labels,b_labels_origin=_background_scalar_labels(meta,model)
    if not isinstance(meta.get('background_scalar_basis_id'),str) or not meta['background_scalar_basis_id']:
        raise AdapterBlocked('B background mass/quartic basis identifier absent')
    if not isinstance(meta.get('wilson_scalar_basis_id'),str) or not meta['wilson_scalar_basis_id']:
        raise AdapterBlocked('B rotation source basis identifier absent')
    if meta.get('single_common_scalar_threshold') is not True:
        raise AdapterBlocked('B must explicitly integrate BOTH scalars at ONE MS')
    if meta.get('scalar_mass_origin') not in ('unbroken_electroweak','EWSB_resummed','synthetic_algebra_only'):
        raise AdapterBlocked('B scalar mass origin not identified')
    sm, mats=_sm_from_b(meta,z,identity['mu_s_gev'])
    data={'mass_squared_gev2_ms':m, 'R_wilson_from_background':R,
          'quartic_real_full_ms':q, **mats}
    if channels is not None:data['quartic_real_channels_ms']=channels
    if 'scalar_gauge_generators_full' in z:
        data['scalar_gauge_generators_full']=z['scalar_gauge_generators_full']
    out={**identity,'model':model,'format':B_FORMAT,'tensor_npz':'background.npz',
         'quartic_potential_convention':Q_CONVENTION,
         'quartic_inventory_status':'full_tensor',
         'wilson_scalar_basis_id':meta['wilson_scalar_basis_id'],
         'background_scalar_basis_id':meta['background_scalar_basis_id'],
         'scalar_background_real_labels':b_labels,
         'scalar_labels_origin':b_labels_origin,
         'single_common_scalar_threshold':True,
         'scalar_mass_origin':meta['scalar_mass_origin'],
         'sm_couplings_at_ms':sm,
         'quartic_channel_names':meta.get('quartic_channel_names', []),
         'scalar_operator_inventory_certified':meta.get('scalar_operator_inventory_certified',False),
         'native_matchete_rgbeta_normalization_certified':meta.get('native_matchete_rgbeta_normalization_certified',False),
         'source_B_format':fmt}
    return out,data


def _save_pair(path: Path, meta: dict, arrays: dict) -> Path:
    path.parent.mkdir(parents=True,exist_ok=True)
    npz=path.with_name(meta['tensor_npz'])
    np.savez_compressed(npz,**arrays)
    meta['tensor_npz_sha256']=_sha(npz)
    path.write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return path


def prepare_pair(model: str, wilson_json: Path, background_json: Path,
                 destination: Path, *, allow_synthetic: bool=False) -> PreparedPair:
    """Adapt both producers without regenerating any fermion or scalar EFT running."""
    model=normalize_model(model)
    wm,wz,wh=_read_input(Path(wilson_json),nominal_npz='wilson_at_MS.npz')
    bm,bz,bh=_read_input(Path(background_json),nominal_npz='background.npz')
    wi=_identity_fields(wm,model,label='A')
    bi=_identity_fields(bm,model,label='B')
    _same_input(wi,bi)
    if wi['synthetic_fixture'] and not allow_synthetic:
        raise AdapterBlocked('Synthetic input forbidden for RoughNumericalBenchmark')
    wout, wa = _source_wilson(wm,wz,model,wi)
    bout, ba = _source_background(bm,bz,model,bi)
    if wout['scalar_basis_id'] != bout['wilson_scalar_basis_id']:
        raise AdapterBlocked('B rotation does not identify the A real scalar source basis')
    # Source-coordinate labels have now been either verified from the manifest
    # or reconstructed from an explicitly named standard basis.
    for key in ('matching_context_id','matched_seed_id','lagrangian_source_id','mu_s_gev','mu_f_gev'):
        if wout.get(key) != bout.get(key):
            raise AdapterBlocked(f'Post-conversion A/B provenance mismatch {key}')
    outdir=Path(destination)
    a=_save_pair(outdir/'wilson.json',wout,wa)
    b=_save_pair(outdir/'background.json',bout,ba)
    prov={'A':wh,'B':bh,'C_input_A_manifest':str(a),'C_input_B_manifest':str(b),
          'adapted_A_format':wm.get('format'),
          'adapted_B_format':bm.get('format',bm.get('schema')),
          'synthetic_fixture':wi['synthetic_fixture'],
          'no_native_coupling_guess':True,
          'no_recomputed_EFT1_log':True}
    return PreparedPair(a,b,prov)

# Source endpoint preflight and lossless scalar threshold handoff
from pathlib import Path
from typing import Any
import math
import numpy as np

from Numerical.matching.mass_basis.ScalarMassBasis import ALL_MODELS, n_real, normalize_model
from Numerical.matching.ScalarMatching import (
    check_quartic, check_rotation, extract_lepton_sectors, mass_eigenbasis,
    match_scalar_threshold, project_master, scalar_gauge_ward_residuals,
    symmetric3,
)
from Numerical.Pipeline import (
    B_FORMAT, W_FORMAT, _contract, _load_pair, _load_sm,
)

PREFLIGHT_FORMAT = 't3-parallel-c-real-endpoint-preflight-v2'


def _maxabs(x: np.ndarray) -> float:
    return float(np.max(np.abs(x))) if np.size(x) else 0.0


def _check_full_wilson(c: np.ndarray, size: int, *, label: str) -> dict:
    """Assert full A tensor is finite and (ij),(ab) exchange symmetric.

    Checks use max-norm, scaled to the input's *own* Wilson magnitude.
    Individual complex entries are not conjugated in either exchange.
    """
    c = np.asarray(c)
    if c.ndim != 4 or c.shape[0] != c.shape[1] or c.shape[2:] != (size, size):
        raise ValueError(f'{label} must have shape (nW,nW,{size},{size})')
    if c.shape[0] < 6 or not np.isfinite(c).all():
        raise ValueError(f'{label} has too few Weyl entries or nonfinite entries')
    scale = max(_maxabs(c), 1e-100)
    ij = _maxabs(c - c.swapaxes(0, 1)) / scale
    ab = _maxabs(c - c.swapaxes(2, 3)) / scale
    if max(ij, ab) > 1e-8:
        raise ValueError(f'{label}: full fermion/scalar pair symmetry failed: {ij:g}, {ab:g}')
    return {'n_weyl': int(c.shape[0]), 'n_real_scalars_with_higgs': size,
            'flavour_pair_relative_residual': ij,
            'scalar_pair_relative_residual': ab}


def _verify_channels(q: np.ndarray, arrays: dict, meta: dict) -> dict:
    names = tuple(meta.get('quartic_channel_names', ()))
    if not all(isinstance(s, str) and s.strip() for s in names) or len(set(names)) != len(names):
        raise ValueError('Quartic channel names must be unique nonempty strings')
    channels = arrays.get('quartic_real_channels_ms')
    if channels is None:
        if names:
            raise ValueError('Quartic channel names supplied without component tensors')
        return {'channel_count': 0, 'status': 'unresolved_independent_invariant_decomposition'}
    a = np.asarray(channels)
    if a.ndim != 5 or a.shape[1:] != q.shape or len(a) != len(names):
        raise ValueError('Independent quartic-channel tensor shapes/names mismatch')
    if not len(names):
        raise ValueError('Quartic tensor channels require explicit names')
    for name, component in zip(names, a):
        if not np.isfinite(component).all():
            raise ValueError(f'Nonfinite quartic channel {name}')
        if not np.allclose(component, component.real, rtol=0, atol=1e-12):
            raise ValueError(f'Complex real-field quartic channel {name}')
        # Symmetry validation is a component-by-component invariant check.
        scale = max(_maxabs(component), 1e-40)
        for p in ((1,0,2,3), (0,2,1,3), (0,1,3,2)):
            if _maxabs(component-component.transpose(p)) > 1e-8*scale:
                raise ValueError(f'Quartic channel {name} not fully symmetric')
    relative = _maxabs(np.sum(a, axis=0)-q) / max(_maxabs(q), 1e-100)
    if relative > 1e-9:
        raise ValueError(f'Quartic channels omit/double-count tensors: relative={relative:g}')
    return {'channel_count': len(names), 'names': list(names),
            'sum_relative_residual': relative, 'status': 'numerically_consistent_supplied_components'}


def preflight_pair(wilson_manifest: Path, background_manifest: Path, *,
                   mode: str = 'rge_improved', mu_low: float = 173.,
                   allow_projection_residual: bool = False,
                   expected_model: str | None = None,
                   permit_synthetic: bool = False) -> dict[str, Any]:
    """Return checked, serializable readiness, with no file writes or RGE calls.

    Checks the precise tensor conventions, provenance, full Wilson and
    quartic inventory, the common eigenmass threshold, and Wilson projection.
    A/B lack of numerical endpoints is recorded as a blocker, never silently
    filled using the synthetic C fixtures or stale F-first results.
    """
    wp, bp = Path(wilson_manifest), Path(background_manifest)
    expected = normalize_model(expected_model) if expected_model is not None else None
    report: dict[str, Any] = {
        'format': PREFLIGHT_FORMAT,
        'model': expected,
        'wilson_manifest': str(wp),
        'background_manifest': str(bp),
        'requested_mode': mode,
        'mu_low_gev': float(mu_low),
        'status': 'blocked',
        'blockers': [], 'checks': {}, 'warnings': [],
        'no_synthetic_substitution': True,
        'real_physical_prediction_certified': False,
    }

    def stage(name: str, callback):
        try:
            result = callback()
            # Avoid serialising the full NPZ content into a diagnostic report.
            if name.endswith('input_manifest_and_checksum'):
                meta, arrays, json_sha, npz_sha = result
                shown = {'format': meta.get('format'),
                         'model': meta.get('model'),
                         'npz_keys': sorted(arrays),
                         'manifest_sha256': json_sha, 'npz_sha256': npz_sha}
            elif name == 'model_seed_convention_scale_contract':
                shown = {'model': result[0], 'mu_f_gev': result[1],
                         'mu_s_gev': result[2]}
            else:
                shown = result
            report['checks'][name] = {'status': 'passed', 'details': shown}
            return result
        except (ValueError, KeyError, TypeError, FileNotFoundError, OSError, RuntimeError) as error:
            msg = f'{type(error).__name__}: {error}'
            report['checks'][name] = {'status': 'blocked', 'reason': msg}
            report['blockers'].append(f'{name}: {msg}')
            return None

    wa_load = stage('A_input_manifest_and_checksum', lambda: _load_pair(wp, W_FORMAT))
    ba_load = stage('B_input_manifest_and_checksum', lambda: _load_pair(bp, B_FORMAT))
    if wa_load is None or ba_load is None:
        return report
    w, wa, w_sha, w_npz_sha = wa_load
    b, ba, b_sha, b_npz_sha = ba_load
    report['input_sha256'] = {'A_manifest': w_sha, 'A_npz': w_npz_sha,
                              'B_manifest': b_sha, 'B_npz': b_npz_sha}
    # Keep manifest content out of readiness JSON: source files may contain
    # large metadata and arbitrary private paths.
    info = stage('model_seed_convention_scale_contract', lambda: _contract(w, b))
    if info is None:
        return report
    model, mf, ms = info
    report['model'] = model
    report['mu_f_gev'], report['mu_s_gev'] = mf, ms
    if expected is not None and model != expected:
        report['blockers'].append(f'model: expected {expected}, received {model}')
        return report
    n = n_real(model)
    if (w.get('synthetic_fixture', False) or b.get('synthetic_fixture', False)) and not permit_synthetic:
        report['blockers'].append('input_kind: synthetic fixture forbidden for real integration')
        return report
    report['input_kind'] = ('synthetic_contract_probe' if w.get('synthetic_fixture', False)
                            else 'real_A_B_candidate')
    # An immutable synthetic model-source identifier can never certify a real endpoint.
    if report['input_kind'] == 'real_A_B_candidate' and any(
            'synthetic' in str(w.get(k,'')).lower() for k in
            ('lagrangian_source_id', 'matching_context_id', 'matched_seed_id')):
        report['blockers'].append('provenance: synthetic source ID on supposedly real data')
        return report
    if not (math.isfinite(mu_low) and 0 < float(mu_low) <= ms):
        report['blockers'].append(f'scales: require 0 < mu_low <= MS={ms}')
        return report

    def scalars():
        matrix = np.asarray(ba['mass_squared_gev2_ms'])
        if matrix.shape != (n,n): raise ValueError(f'B mass Hessian expected {(n,n)}')
        eigen, _ = mass_eigenbasis(matrix)
        R = check_rotation(ba['R_wilson_from_background'], n)
        labels_a = w.get('scalar_source_real_labels')
        labels_b = b.get('scalar_background_real_labels')
        if (not isinstance(labels_a, list) or len(labels_a) != n or len(set(labels_a)) != n or
            not isinstance(labels_b, list) or len(labels_b) != n or len(set(labels_b)) != n):
            raise ValueError('Complete unique A/B scalar component labels required')
        return {'n_real_heavy': n, 'positive_eigenvalues_gev2': eigen.tolist(),
                'mass_basis_orthogonality_relative': _maxabs(R.T@R-np.eye(n)),
                'scalar_labels_present': True}
    scalar_info = stage('all_heavy_scalar_mass_eigenbasis', scalars)

    def quartics():
        q = check_quartic(ba['quartic_real_full_ms'], n)
        return {'shape': list(q.shape), 'full_tensor_component_count': int(q.size),
                **_verify_channels(q, ba, b)}
    quartic_info = stage('full_scalar_quartic_and_independent_channels', quartics)

    def wilson():
        c = np.asarray(wa['C_psi2phi2_ms'])
        summary = _check_full_wilson(c, n+4, label='A full evolved Wilson')
        hh, _ = extract_lepton_sectors(c, w['lepton_indices'],
                                        w['higgs_source_indices'], w['heavy_source_indices'],
                                        number_of_real_scalars=n+4)
        c5, residual = project_master(hh, enforce_pure=not allow_projection_residual)
        if 'C5_EFT1_ms' in wa:
            separate = symmetric3(wa['C5_EFT1_ms'], 'A separately supplied C5')
            mismatch = _maxabs(separate - c5)/max(_maxabs(separate), _maxabs(c5), 1e-100)
            if mismatch > 1e-8:
                raise ValueError(f'Independent C5 projection mismatch: {mismatch:g}')
        else:
            mismatch = None
        tree = wa.get('C_psi2phi2_tree_mf')
        if tree is not None:
            _check_full_wilson(tree, n+4, label='A zero-loop Wilson at MF')
        elif mode == 'strict_one_loop':
            raise ValueError('Strict one-loop mode requires A zero-order full Wilson at MF')
        strict_endpoint=wa.get('C_psi2phi2_ms_strict_1loop')
        if mode=='strict_one_loop':
            if (strict_endpoint is None or w.get('strict_1loop_endpoint_at_ms') is not True
                    or not isinstance(w.get('strict_1loop_origin'),str)
                    or not w['strict_1loop_origin'].strip()):
                raise ValueError('Strict mode needs A one-loop-truncated FULL Wilson at MS and explicit origin/order metadata')
            _check_full_wilson(strict_endpoint,n+4,label='A strict one-loop Wilson at MS')
            strict_hh,_=extract_lepton_sectors(strict_endpoint,w['lepton_indices'],
                          w['higgs_source_indices'],w['heavy_source_indices'],
                          number_of_real_scalars=n+4)
            project_master(strict_hh,enforce_pure=not allow_projection_residual)
        if wa.get('C5_independent_finite_at_MS') is not None:
            symmetric3(wa['C5_independent_finite_at_MS'], 'independent finite C5')
            if w.get('finite_hard_ms_kind') != 'independent_finite_only':
                raise ValueError('Finite MS term is not independently certified as finite-only')
        return {**summary, 'weinberg_projection_relative_residual': residual,
                'C5_EFT1_norm_gev_inverse': float(np.linalg.norm(c5)),
                'C5_separate_projection_relative_mismatch': mismatch,
                'order_zero_full_wilson_available': tree is not None,
                'other_operator_classes_matching_certified': False}
    wilson_info = stage('full_evolved_wilson_and_C5_projection', wilson)

    def sm():
        constants, y = _load_sm({**ba, **b})
        return {'gauge_and_quartic_parameters': constants,
                'yukawa_shapes': {name: list(val.shape) for name, val in y.items()}}
    sm_info = stage('SM_couplings_for_existing_one_loop_runner', sm)

    def ward():
        g = ba.get('scalar_gauge_generators_full')
        if g is None:
            if b.get('gauge_ward_certified') is True:
                raise ValueError('B claims Ward certification without generators')
            return {'status': 'not_supplied_not_certified'}
        ans = scalar_gauge_ward_residuals(ba['quartic_real_full_ms'],
                                          ba['mass_squared_gev2_ms'], g)
        if not ans['passed']:raise ValueError(f'Gauge Ward residuals fail: {ans}')
        return ans
    if scalar_info and quartic_info:
        stage('optional_B_gauge_ward_test', ward)

    if not report['blockers']:
        def threshold():
            x = match_scalar_threshold(
                full_wilson_ms=wa['C_psi2phi2_ms'],
                full_wilson_tree_mf=wa.get('C_psi2phi2_tree_mf'),
                full_wilson_strict_ms=wa.get('C_psi2phi2_ms_strict_1loop'),
                lepton_indices=np.asarray(w['lepton_indices']),
                higgs_indices=np.asarray(w['higgs_source_indices']),
                heavy_indices=np.asarray(w['heavy_source_indices']),
                full_quartic_ms=ba['quartic_real_full_ms'],
                scalar_mass2_background=ba['mass_squared_gev2_ms'],
                R_wilson_from_background=ba['R_wilson_from_background'],
                mu_s=ms, mode=mode,
                separately_supplied_c5_ms=wa.get('C5_EFT1_ms'),
                independent_hard_c5=wa.get('C5_independent_finite_at_MS'),
                full_quartic_channels=ba.get('quartic_real_channels_ms'),
                channel_names=tuple(b.get('quartic_channel_names',())),
                enforce_pure_weinberg=not allow_projection_residual)
            return {
                'eigenstates_integrated_out_at_single_MS': x['scalar_components_removed'],
                'unordered_eigenstate_pairs': x['bubble']['pair_count'],
                'already_evolved_C5_kept_once': x['no_direct_leading_log_reinserted'],
                'bubble_source': x['bubble_Wilson_order_source'],
                'C5_EFT1_order_source':x['c5_eft1_power_counting_source'],
                'scalar_bubble_norm_gev_inverse': float(np.linalg.norm(x['c5_scalar_bubble'])),
                'C5_SMEFT_at_MS_norm_gev_inverse': float(np.linalg.norm(x['c5_smeft_at_ms'])),
                'scalar_bubble_weinberg_residual': x['scalar_bubble_projection_residual'],
                'complete_finite_matching_certified': False,
            }
        stage('single_MS_finite_bubble_match_candidate', threshold)

    if not report['blockers']:
        report['status'] = 'ready_conditional'
        for key, owner, reason in (
            ('wilson_adm_certified', 'A', 'full EFT1 dim-5 anomalous dimension'),
            ('wilson_dim5_closure_certified', 'A', 'operator closure'),
            ('signed_GammaCC_to_Weyl_certified', 'A', 'spinor normalisation'),
            ('scalar_operator_inventory_certified', 'B', 'full allowed quartic inventory'),
            ('native_matchete_rgbeta_normalization_certified', 'B', 'Matchete/RGBeta scalar tensor mapping'),
        ):
            value = (w if owner == 'A' else b).get(key, False)
            if value is not True:
                report['warnings'].append(f'{owner}: {reason} not certified')
        report['warnings'].append('C: independent additional MS one-loop diagrams, wavefunction/EOM matching uncomputed')
        report['warnings'].append('Even with certified A/B inputs, result is a conditional one-loop scalar-bubble candidate')
        if allow_projection_residual:
            report['warnings'].append('SU(2) Weinberg projection allowed nonzero residual: not a pure SMEFT dimension-five match')
    return report

