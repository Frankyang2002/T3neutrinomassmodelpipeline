"""EFT1 endpoint schema, validation and saved-manifest input/output adapters."""
from __future__ import annotations

# Canonical numerical pipeline
# Workstream C A/B -> simultaneous MS scalar threshold -> SMEFT low scale.
#
# A and B must provide explicit compatible input manifests. No attempt is made
# here to recompute/guess their F-threshold or EFT1 Wilson trajectories.
from hashlib import sha256
from pathlib import Path
from typing import Any
import json
import math
import numpy as np

from Numerical.matching.mass_basis.ScalarMassBasis import normalize_model

W_FORMAT='t3-parallel-c-wilson-input-v1'
B_FORMAT='t3-parallel-c-background-input-v1'
RESULT_FORMAT='t3-parallel-c-scalar-threshold-result-v1'
W_CONVENTION='C_ijab_full_sum_no_factorial_C5_1over2_H_R_interleaved_v1'
Q_CONVENTION='V4_lambda_real_symmetric_over_4factorial_v1'


def read_json(p: Path) -> dict:
    data=json.loads(Path(p).read_text(encoding='utf-8-sig'))
    if not isinstance(data,dict):raise ValueError('Manifest root must be a JSON object')
    return data


def digest(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


def array_dump(a: np.ndarray) -> dict:
    a=np.asarray(a)
    return {'real':a.real.tolist(),'imag':a.imag.tolist()}


def _load_pair(manifest: Path, expected: str) -> tuple[dict,dict,str,str]:
    m=read_json(manifest)
    if m.get('format')!=expected:
        raise ValueError(f'{manifest}: expected format {expected}')
    filename=m.get('tensor_npz')
    if (not isinstance(filename,str) or not filename.endswith('.npz') or
            filename in ('.','..') or Path(filename).name!=filename):
        raise ValueError('tensor_npz must be a sibling .npz basename')
    p=manifest.parent/filename
    if not p.is_file():raise FileNotFoundError(p)
    sha=digest(p)
    if 'tensor_npz_sha256' in m and sha!=m['tensor_npz_sha256']:
        raise ValueError(f'NPZ checksum mismatch: {p}')
    with np.load(p,allow_pickle=False) as data:
        content={name:np.asarray(data[name]).copy() for name in data.files}
    return m,content,digest(manifest),sha


def _scalar_float(x: Any, label: str) -> float:
    x=float(x)
    if not math.isfinite(x):raise ValueError(f'Nonfinite {label}')
    return x


def _contract(w: dict,b: dict) -> tuple[str,float,float]:
    """Fail closed on A/B stale or mixed benchmark states and scales."""
    wm=normalize_model(w.get('model',''))
    bm=normalize_model(b.get('model',''))
    if wm!=bm:raise ValueError('A/B model mismatch')
    required_same=('matching_context_id','matched_seed_id','lagrangian_source_id')
    for key in required_same:
        if not isinstance(w.get(key),str) or not w[key] or w[key]!=b.get(key):
            raise ValueError(f'A/B {key} absent or mismatch: cannot combine different F seeds')
    mf=_scalar_float(w.get('mu_f_gev'),'mu_f_gev')
    ms=_scalar_float(w.get('mu_s_gev'),'mu_s_gev')
    if not (0<ms<mf):raise ValueError('Required EFT sequence: MF > MS > 0')
    for key,val in (('mu_f_gev',mf),('mu_s_gev',ms)):
        if abs(_scalar_float(b.get(key),key)-val)>1e-10*val:
            raise ValueError(f'A/B {key} mismatch')
    if w.get('canonical_wilson_convention')!=W_CONVENTION:
        raise ValueError('A canonical spinor/master Wilson convention not explicitly supplied')
    if b.get('quartic_potential_convention')!=Q_CONVENTION:
        raise ValueError('B full quartic normalization unrecognized')
    if w.get('scheme')!='MSbar' or b.get('scheme')!='MSbar':
        raise ValueError('C implements MSbar only, no implicit scheme conversion')
    if w.get('wilson_evolved_to_ms') is not True or w.get('includes_eft1_weinberg') is not True:
        raise ValueError('A must supply fully evolved EFT1 Weinberg and LLSS at MS')
    if w.get('legacy_direct_llss_to_c5_log_added') is not False:
        raise ValueError('A must explicitly confirm no duplicate fixed-order LLSS->C5 log')
    if b.get('single_common_scalar_threshold') is not True:
        raise ValueError('B must request BOTH scalars integrated simultaneously at MS')
    if not isinstance(w.get('synthetic_fixture', False), bool) or not isinstance(b.get('synthetic_fixture', False), bool):
        raise ValueError('Synthetic provenance flags must be booleans')
    if not isinstance(w.get('scalar_basis_id'),str) or not w['scalar_basis_id'].strip():
        raise ValueError('Missing Wilson scalar basis identifier')
    if w.get('scalar_basis_id')!=b.get('wilson_scalar_basis_id'):
        raise ValueError('B rotation must refer exactly to A Wilson source scalar basis')
    if b.get('scalar_mass_origin') not in ('unbroken_electroweak','EWSB_resummed',
                                          'synthetic_algebra_only'):
        raise ValueError('Unknown scalar mass origin')
    if w.get('synthetic_fixture',False)!=b.get('synthetic_fixture',False):
        raise ValueError('Cannot mix synthetic and real inputs')
    if w.get('synthetic_fixture',False) is not True and any(
            'synthetic' in str(w.get(key,'')).lower()
            for key in ('matching_context_id','matched_seed_id','lagrangian_source_id')):
        raise ValueError('Real A/B input uses a synthetic provenance identifier')
    if b['scalar_mass_origin']=='synthetic_algebra_only' and not w.get('synthetic_fixture',False):
        raise ValueError('Synthetic scalar masses cannot be labelled real')
    if b.get('quartic_inventory_status')!='full_tensor':
        raise ValueError('B must provide the full scalar quartic (no reduced portal)')
    if w.get('units')!='GeV' or b.get('units')!='GeV':
        raise ValueError('A/B units must explicitly be GeV, GeV^-1 for Wilson and GeV^2 for mass')
    return wm,mf,ms


def _load_sm(background: dict) -> tuple[dict,dict]:
    needed=('gY','g2','g3','lambdaH','ye','yu','yd')
    sm=background.get('sm_couplings_at_ms')
    if not isinstance(sm,dict) or any(k not in sm for k in needed[:4]):
        raise ValueError('B must supply four SM couplings at MS')
    scalars={k:_scalar_float(sm[k],k) for k in needed[:4]}
    y={}
    for k in needed[4:]:
        value=background.get(k)
        if value is None:raise ValueError(f'Missing full SM Yukawa matrix {k} in B NPZ')
        a=np.asarray(value,complex)
        if a.shape!=(3,3) or not np.isfinite(a).all():
            raise ValueError(f'{k} must be full complex finite 3x3')
        y[k]=a
    return scalars,y


def run_case(*, wilson_manifest: Path, background_manifest: Path,
             output_dir: Path, mu_low: float=173., mode: str='rge_improved',
             vev: float=246.22, allow_projection_residual: bool=False,
             match_only: bool=False, overwrite: bool=False) -> dict:
    """Run one A/B pair. All outputs are contained in a new C-owned directory."""
    from Numerical.Pipeline import evaluate_endpoint
    wp,bp,output_dir=map(Path,(wilson_manifest,background_manifest,output_dir))
    w,wa,w_json_hash,w_npz_hash=_load_pair(wp,W_FORMAT)
    b,ba,b_json_hash,b_npz_hash=_load_pair(bp,B_FORMAT)
    manifest, arrays = evaluate_endpoint(w, wa, b, ba, mu_low=mu_low, mode=mode,
        vev=vev, allow_projection_residual=allow_projection_residual, match_only=match_only)
    if output_dir.exists() and any(output_dir.iterdir()) and not overwrite:
        raise FileExistsError(f'Output directory not empty: {output_dir}; use --overwrite')
    output_dir.mkdir(parents=True,exist_ok=True)
    for name, values in arrays.items():
        np.savez_compressed(output_dir/name, **values)
    manifest['input_sha256'] = {'A_manifest':w_json_hash,'A_npz':w_npz_hash,
                              'B_manifest':b_json_hash,'B_npz':b_npz_hash}
    manifest['output_npz_sha256'] = {name:digest(output_dir/name) for name in
                       ('scalar_mass_basis.npz','C5_smeft_at_MS.npz','C5_smeft_low.npz')}
    (output_dir/'manifest.json').write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return manifest


# Endpoint array serialization
def _write_npz(path:Path, meta:dict, arrays:dict)->Path:
    path.parent.mkdir(parents=True,exist_ok=True)
    npz=path.parent/meta['tensor_npz']
    np.savez_compressed(npz,**arrays)
    meta['tensor_npz_sha256']=digest(npz)
    path.write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8')
    return path


def prepare(config, directory):
    """Load one JSON point and persist the controller's EFT1 handoff."""
    from Numerical.Pipeline import prepare_cartesian_boundary
    config, directory = Path(config), Path(directory)
    cfg = json.loads(config.read_text(encoding="utf-8-sig"))
    w, wa, b, ba = prepare_cartesian_boundary(cfg, config, digest(config))
    return (_write_npz(directory / "wilson.json", w, wa),
            _write_npz(directory / "background.json", b, ba))
