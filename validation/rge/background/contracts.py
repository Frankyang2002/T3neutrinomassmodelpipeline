"""Fail-closed provenance and I/O contracts for Workstream B.

Only imports stdlib and numpy. The input symbolic results are never regenerated.
The GitHub baseline identifies public source for human comparison, whereas the
per-model local SHA256 fields are the actual reuse gate.
"""
from __future__ import annotations
import sys as _v59_sys

from dataclasses import dataclass

import hashlib
import json
import re
from pathlib import Path
from typing import Any, Mapping

import numpy as np

FAMILIES = {
    'A': ((1, 3, 2), (-4, -2, 0)),
    'B': ((2, 2, 1), (-3, -1, 1)),
    'C': ((2, 2, 3), (-3, -1, 1)),
    'D': ((3, 1, 2), (-2, 0, 2)),
    'E': ((3, 3, 2), (-4, -2, 0, 2)),
}
MODELS = tuple(f'{k}_{a:+d}' for k, (_, alphas) in FAMILIES.items() for a in alphas)
MIXED = frozenset(('B_-1', 'C_-1'))
SELF = frozenset(('A_-2', 'A_+0', 'D_-2', 'D_+0', 'E_-2', 'E_+0'))
HEAVY = frozenset(('MF', 'y1', 'y2', 'y1Conj', 'y2Conj'))
BASE = frozenset(('gY', 'g2', 'g3', 'yu', 'yd', 'ye', 'lambdaH',
                  'mS1Sq', 'mS2Sq', 'lambdaS1', 'lambdaS2',
                  'lambdaH1', 'lambdaH2', 'lambda12', 'lambdaT3'))
BETA_FORMAT = 'general-t3-quadratic-rgbeta-experimental-v1'
BETA_CONVENTION = '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g'
PUBLIC_HEAD_CHECKED = 'a944e0030b8ef24b23342d99e0d8f33cef3cffd5'
DEFAULT_BATCH1 = 'output/batch1_general_contract/batch1_native_v1'


class ContractError(ValueError):
    """Input is missing, stale or incompatible; never synthesize missing data."""


def tag(model: str) -> str:
    if model not in MODELS:
        raise ContractError(f'Unknown production T3 model {model!r}')
    return model.replace('-', 'm').replace('+', 'p')


def hash_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def read_json(path: Path) -> dict:
    data = Path(path).read_bytes()
    if data.startswith((b'\xff\xfe', b'\xfe\xff')):
        text = data.decode('utf-16')
    else:
        text = data.decode('utf-8-sig')
    obj = json.loads(text)
    if not isinstance(obj, dict):
        raise ContractError(f'Expected JSON object: {path}')
    return obj


def save_json(path: Path, obj: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.partial')
    temporary.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False)
                         + '\n', encoding='utf-8')
    temporary.replace(path)


def check_beta(model: str, stage: str, doc: Mapping[str, Any]) -> list[str]:
    if model not in MODELS or stage not in ('UV', 'EFT1'):
        raise ContractError(f'Invalid model/stage: {model}/{stage}')
    fam, alpha = model.split('_')
    meta = doc.get('metadata', {})
    needed = dict(zip(('dS1', 'dS2', 'dF'), FAMILIES[fam][0]))
    needed.update(alpha=int(alpha), GeneralScalarModel=model,
                  GeneralScalarStage=stage, SharedScalar=False,
                  ReportBetaConvention=BETA_CONVENTION)
    if doc.get('format') != BETA_FORMAT or doc.get('status') != 'SuccessCandidateMassBeta':
        raise ContractError(f'{model}/{stage}: not a successful full-general candidate export')
    if not isinstance(meta, dict) or any(meta.get(k) != v for k, v in needed.items()):
        raise ContractError(f'{model}/{stage}: representation/stage/beta convention mismatch')
    if meta.get('GeneralScalarBasisStatus') != 'CandidateNativeRGBetaUnmappedToMatchete':
        raise ContractError(f'{model}/{stage}: unexpected RGBeta basis status')
    betas = doc.get('report_betas')
    if not isinstance(betas, dict) or not betas or any(
            not isinstance(k, str) or not isinstance(v, str) or not v.strip()
            for k, v in betas.items()):
        raise ContractError(f'{model}/{stage}: absent or malformed beta expressions')
    keys = set(betas)
    if not BASE <= keys:
        raise ContractError(f'{model}/{stage}: missing required betas {sorted(BASE-keys)}')
    if stage == 'UV' and not {'MF', 'y1', 'y2'} <= keys:
        raise ContractError(f'{model}: incomplete UV heavy-fermion beta sector')
    if stage == 'EFT1' and keys & HEAVY:
        raise ContractError(f'{model}: fermion betas survive in EFT1: {sorted(keys & HEAVY)}')
    if set(doc.get('beta_symbols', [])) != keys:
        raise ContractError(f'{model}/{stage}: beta_symbols disagrees with report_betas')
    if not set(meta.get('GeneralScalarNewBetaKeys', [])) <= keys:
        raise ContractError(f'{model}/{stage}: missing extra general quartic betas')
    return list(betas)


def check_pair(model: str, uv: Mapping[str, Any], eft: Mapping[str, Any]) -> tuple[list[str], list[str]]:
    a, b = check_beta(model, 'UV', uv), check_beta(model, 'EFT1', eft)
    if set(a) - HEAVY != set(b):
        raise ContractError(f'{model}: nonfermion beta inventory changed across F threshold; '
                            f'UV-only={sorted(set(a)-set(b))}, EFT-only={sorted(set(b)-set(a))}')
    return a, b


def verify_batch1_provenance(root: Path, batch_root: Path, model: str,
                              record: Mapping[str, Any], uv_path: Path,
                              eft_path: Path, *, strict_sources: bool = True) -> dict:
    """Check actual local source SHA256 and cached symbolic output SHA256.

    This deliberately requires the source used for Batch 1, not just a Git
    commit. Never accept a mismatched cache because the public HEAD matches.
    """
    if record.get('model') != model:
        raise ContractError(f'{model}: Batch 1 model record identifies another model')
    expected = record.get('local_source_sha256')
    if not isinstance(expected, dict) or not expected:
        raise ContractError(f'{model}: Batch 1 has no source fingerprint')
    observed: dict[str, dict] = {}
    for relative, reference in expected.items():
        p = root / relative
        if relative.replace('\\','/') == 'RGE/general/generated/general_rgbeta_quartic_registry.json':
            p = root / 'RGE/running/rgbeta/QuarticRegistry.json'
        if not p.is_file():
            raise ContractError(f'{model}: missing or retired source file {relative}; cached betas/matching must be regenerated')
        actual = hash_file(p)
        is_b_input = (relative.startswith('Lagrangian/') or
                      relative.startswith('RGE/running/rgbeta/') or
                      relative.startswith('RGE/general/generated/'))
        observed[relative] = {'sha256': actual, 'batch1_sha256': reference,
                              'same_as_batch1': actual == reference,
                              'required_for_B_reuse': is_b_input}
        # Workstream A can legitimately edit Wilson-only source files in
        # parallel. Such changes do not invalidate renormalisable betas or
        # the original Matchete F-tree seed; record them but do not block B.
        if strict_sources and is_b_input and actual != reference:
            raise ContractError(f'{model}: local source changed from successful Batch 1: '
                                f'{relative}; cached betas/matching must be regenerated')
    for stage, p in (('uv', uv_path), ('eft1', eft_path)):
        reference = record.get('rgbeta', {}).get(stage, {})
        if reference.get('status') != 'SuccessCandidateMassBeta':
            raise ContractError(f'{model}: Batch 1 {stage} export not recorded successful')
        if hash_file(p) != reference.get('sha256'):
            raise ContractError(f'{model}: Batch 1 cached {stage} JSON has changed')
    if model == 'A_-4':
        pot = root / 'Lagrangian/interactions/ScalarPotential.wl'
        if 'T3HiggsPortalHermitianPhase' not in pot.read_text(encoding='utf-8-sig'):
            raise ContractError('A_-4: anti-Hermitian portal correction absent')
        portal = record.get('f_threshold', {}).get('a4_portal', {})
        if not (portal.get('inv1_survives') and portal.get('inv2_survives')):
            raise ContractError('A_-4: Batch 1 is not based on corrected Matchete portal')
    return {'model': model, 'batch1_root':str(batch_root.relative_to(root))
            if batch_root.is_relative_to(root) else str(batch_root),
            'local_sources': observed,
            'uv_export_sha256': hash_file(uv_path),
            'eft1_export_sha256': hash_file(eft_path),
            'model_record_sha256': hash_file(batch_root/'models'/f'{tag(model)}.json'),
            'required_B_source_fingerprints_equal_batch1': all(
                v['same_as_batch1'] for v in observed.values() if v['required_for_B_reuse']),
            'public_main_last_inspected': PUBLIC_HEAD_CHECKED}


def encode_complex(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        return encode_complex(value.tolist())
    if isinstance(value, (np.complexfloating, complex)):
        z = complex(value)
        return {'real': float(z.real), 'imag': float(z.imag)}
    if isinstance(value, np.generic):
        return encode_complex(value.item())
    if isinstance(value, (list, tuple)):
        return [encode_complex(v) for v in value]
    if isinstance(value, dict):
        return {str(k): encode_complex(v) for k, v in value.items()}
    return value


def check_finite(*arrays: np.ndarray) -> None:
    if any(not np.isfinite(np.asarray(a)).all() for a in arrays):
        raise ContractError('Nonfinite numerical state/tensor')


def safe_run_id(value: str) -> str:
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,79}', value):
        raise ContractError('run_id must be alphanumeric, underscore or dash')
    return value

# Validated background and formal-boundary consumers
# Read-only coordinate-aware consumers for Workstreams A and C.
# 
# A may interpolate native RGBeta EFT1 couplings in ln(mu). This is NOT an
# RGBeta->Matchete scalar tensor conversion. C may read scalar coordinates at
# MS, but B never supplies an invented component mass/quartic tensor.

@dataclass
class Background:
    manifest: dict
    arrays: dict[str, np.ndarray]

    @classmethod
    def load(cls, folder: Path) -> 'Background':
        folder = Path(folder)
        meta = read_json(folder/'background_manifest.json')
        path = folder/'background.npz'
        if meta.get('schema') != 't3-parallel-B-background-v1':
            raise ContractError('Wrong B background schema')
        if hash_file(path) != meta.get('background_npz_sha256'):
            raise ContractError('B background NPZ differs from manifest SHA256')
        with np.load(path, allow_pickle=False) as data:
            arrays = {n:np.asarray(data[n]) for n in data.files}
        uv_names = set(meta['beta_symbol_order_uv'])
        eft_names = set(meta['beta_symbol_order_eft1'])
        if HEAVY & eft_names or uv_names - HEAVY != eft_names:
            raise ContractError('B EFT1 inventory still contains heavy fermion coordinates')
        expected = ({'mu_uv_gev','mu_eft1_gev','t_uv','t_eft1'} |
                    {f'uv__{n}' for n in uv_names} |
                    {f'eft1__{n}' for n in eft_names})
        if set(arrays) != expected:
            raise ContractError('Unexpected/missing B NPZ arrays')
        for stage, names, scales in [('uv',uv_names,arrays['mu_uv_gev']),
                                      ('eft1',eft_names,arrays['mu_eft1_gev'])]:
            if scales.ndim != 1 or len(scales) < 3 or not np.all(np.diff(scales)<0):
                raise ContractError(f'{stage}: expected descending log-scale samples')
            for n in names:
                v = arrays[f'{stage}__{n}']
                if v.shape[0] != scales.size or v.dtype != np.complex128:
                    raise ContractError(f'{stage}/{n}: array shape or dtype incompatible')
                check_finite(v)
        for n in eft_names:
            if not np.allclose(arrays[f'uv__{n}'][-1],
                               arrays[f'eft1__{n}'][0], atol=1e-9, rtol=1e-11):
                raise ContractError('Mismatch across MF for '+n)
        return cls(meta, arrays)

    def native_eft1_at(self, mu_gev: float) -> dict[str, np.ndarray]:
        """Log-linear interpolation of saved trajectory, NOT re-integration.

        Use the original solver / more samples for higher precision. This
        provides A with a numerical background, not A's Wilson normalization.
        """
        mu = float(mu_gev)
        scales = self.arrays['mu_eft1_gev']
        if not np.isfinite(mu) or not scales[-1] <= mu <= scales[0]:
            raise ContractError('Interpolation scale outside [MS,MF]')
        t = np.log(scales[::-1])
        out = {}
        for n in self.manifest['beta_symbol_order_eft1']:
            v = self.arrays['eft1__'+n][::-1]
            # Interpolate arbitrary 3x3 / scalar complex coordinates.
            flat = v.reshape((v.shape[0], -1))
            x = np.log(mu)
            rv = np.array([np.interp(x,t,flat[:,j].real) for j in range(flat.shape[1])])
            iv = np.array([np.interp(x,t,flat[:,j].imag) for j in range(flat.shape[1])])
            out[n] = (rv+1j*iv).reshape(v.shape[1:])
        return out

    def native_scalar_ms(self) -> dict[str, np.ndarray]:
        keys = self.manifest['beta_symbol_order_eft1']
        return {n:self.arrays['eft1__'+n][-1].copy() for n in keys
                if n.startswith(('lambda','mS','muT3'))}


def load_formal_boundary(folder: Path) -> tuple[dict[str, np.ndarray], dict]:
    folder = Path(folder)
    meta = read_json(folder/'fermion_boundary_manifest.json')
    if meta.get('schema') != 't3-parallel-B-fermion-boundary-v1':
        raise ContractError('Wrong B F-threshold schema')
    if not meta.get('formal_LLsS_tree_available'):
        raise ContractError('This model has no evaluated formal F-tree LLSS boundary')
    path = folder/'fermion_boundary_formal.npz'
    if hash_file(path) != meta.get('fermion_boundary_npz_sha256'):
        raise ContractError('F-threshold NPZ fingerprint mismatch')
    with np.load(path, allow_pickle=False) as data:
        arrays = {n:np.asarray(data[n]) for n in data.files}
    c = arrays.get('C_LLSS_formal')
    if c is None or c.ndim != 6 or c.shape[:4] != (3,3,2,2):
        raise ContractError('Expected formal C_LLSS axes p,q,i,j,a,b')
    if c.shape[-1] != c.shape[-2] or c.dtype != np.complex128:
        raise ContractError('Formal scalar real axis dimensions/dtype wrong')
    check_finite(c)
    return arrays,meta

# Formal fermion boundary from same-run source
# Same-run source-resolved Matchete *formal* LLSS boundary at one common MF.
# 
# No signed GammaCC/Weyl conversion, no hard C5 invention, no scalar decoupling.
# Only the nonmixed source/CG backend is used. Mixed B_-1/C_-1 fail closed.

def source_directory(root: Path, batch: Path, model: str) -> Path:
    if model == 'A_-4':
        return root / 'output/general_observable/fermion_first_hermitian_portal_v1/A_m4'
    return batch / 'matchete' / tag(model)


def evaluate_formal_llss(model: str, uv_at_mf: Any, *, root: Path,
                         batch: Path, record: Mapping[str, Any], mf: float
                         ) -> tuple[dict[str, np.ndarray], dict]:
    """Use Matchete's ACTUAL F-tree term and CG factors with the evolved UV state.

    Returns (arrays, manifest), with arrays['C_LLSS_formal'] ordered
    (lepton flavour 3, lepton flavour 3, L SU2 2, L SU2 2,
     real heavy S component 2(dS1+dS2), real heavy S component).
    Tensor values are *formal*, NOT canonical signed Weyl coefficients.
    """
    if model in MIXED:
        raise ContractError(f'{model}: mixed scalar requires dedicated native X/Y '
                            'source and Workstream C mass eigenbasis at MF; '
                            'restricted/nonmixed source is forbidden')
    source = source_directory(root, batch, model)
    native_path = source / 'native_status.json'
    seed_path = source / 'data/eft1_after_F_wilson_seed.json'
    if not native_path.is_file() or not seed_path.is_file():
        raise ContractError(f'{model}: native Matchete F-tree seed absent at {source}')
    native = read_json(native_path)
    if native.get('status') != 'FThresholdTreeWilsonExported':
        raise ContractError(f'{model}: native Matchete matching not successful')
    seed = read_json(seed_path)
    if seed.get('IntegratedFields') != ['F'] or seed.get('ActiveHeavyFields') != ['S1', 'S2']:
        raise ContractError(f'{model}: Matchete seed is not ALL F out, both scalars active')
    evidence = record.get('f_threshold', {})
    saved_seed = evidence.get('data/eft1_after_F_wilson_seed.json', {})
    if not evidence.get('fermions_out_scalars_kept') or hash_file(seed_path) != saved_seed.get('sha256'):
        raise ContractError(f'{model}: Matchete source hash/inventory mismatches Batch 1')
    if model == 'A_-4':
        qseed = source / 'data/eft1_after_F_scalar_quartic_seed.json'
        qref = evidence.get('data/eft1_after_F_scalar_quartic_seed.json', {})
        if not qseed.is_file() or hash_file(qseed) != qref.get('sha256'):
            raise ContractError('A_-4: corrected 9-quartic portal seed hash mismatch')
        portal = evidence.get('a4_portal', {})
        if not portal.get('both_validated') or portal.get('matched_quartics_missing') != []:
            raise ContractError('A_-4: corrected two-portal matched inventory not established')

    # Import the already implemented source-exact factoriser, heavy SVD/Takagi,
    # Matchete SU2/real scalar CG expander and polynomial orbit projector.
    # Do NOT replace with a guessed y1 M^-1 y2^T tensor or scalar proxy.
    from validation.rge.wilson.RunT3GeneralWilsonBoundary import (
        _validate_seed, flavour_matrix, encode_matrix)
    from validation.matching.NativeCoefficients import prepare_heavy_flavour
    from Numerical.interfaces.OperatorBasis import project_ordered_term, scalar_basis
    from validation.rge.wilson.RunT3GeneralWilsonBoundary import _dense_operator

    terms = _validate_seed(seed, model)
    needed = {f['name'] for term in terms for f in term['factors']}
    masses, yukawas, heavy_diagnostics = prepare_heavy_flavour(
        uv_at_mf, needed | {'y1','y2'})
    if abs(float(uv_at_mf.mu_gev)-mf) > 1e-7 * mf:
        raise ContractError(f'{model}: Matchete boundary must use UV state at actual MF')
    operators = []
    for term in terms:
        term['flavour_matrix_axes_external_indices'] = [
            f['external_index'] for f in term['factors']]
        term['ordered_flavour_matrix_gev_inv'] = encode_matrix(
            flavour_matrix(term, masses, yukawas))
        operators.append(project_ordered_term(term, seed['CGRegistry'], model))
    by_source, indices, audit = _dense_operator(operators, terms, model)
    tensor = np.asarray(by_source.sum(axis=0), dtype=np.complex128)
    check_finite(tensor, by_source)
    n = 2*sum({'A': (1,3), 'B': (2,2), 'C': (2,2),
               'D': (3,1), 'E': (3,3)}[model[0]])
    if tensor.shape != (3, 3, 2, 2, n, n):
        raise ContractError(f'{model}: wrong formal LLSS tensor shape {tensor.shape}')
    if not np.allclose(tensor, tensor.transpose(1,0,3,2,4,5), atol=1e-28, rtol=1e-9):
        raise ContractError(f'{model}: failed lepton/spinor exchange symmetry')
    if not np.allclose(tensor, tensor.swapaxes(4,5), atol=1e-28, rtol=1e-9):
        raise ContractError(f'{model}: failed bosonic scalar exchange symmetry')
    scalar = scalar_basis(model)
    heavy_labels = list(getattr(scalar, 'labels', ()))[4:]
    # If the scalar basis API exposes no labels, keep an explicitly indexed
    # source convention; do not guess the relative complex-field order.
    axes = {
        'flavour_1': ['e','mu','tau'], 'flavour_2': ['e','mu','tau'],
        'lepton_su2_1': ['1','2'], 'lepton_su2_2': ['1','2'],
        'scalar_1': heavy_labels if len(heavy_labels) == n else
                    [f'Matchete_real_scalar_slot_{i+5}' for i in range(n)],
        'scalar_2': heavy_labels if len(heavy_labels) == n else
                    [f'Matchete_real_scalar_slot_{i+5}' for i in range(n)]}
    signature = hashlib.sha256(seed_path.read_bytes() + tensor.tobytes()).hexdigest()
    return {'C_LLSS_formal': tensor, 'C_LLSS_by_source_formal': by_source,
            'heavy_mass_eigenvalues_gev': np.asarray(masses, dtype=np.float64),
            'source_indices': np.asarray(indices, dtype=np.int64)}, {
        'status': 'FormalSourceExactFermionTreeLLSS', 'model':model, 'mu_F_gev': mf,
        'source_matchete_seed': str(seed_path.relative_to(root)),
        'source_matchete_seed_sha256': hash_file(seed_path),
        'source_matchete_native_status_sha256': hash_file(native_path),
        'source_signature_sha256': signature,
        'flavour_basis': 'three lepton flavours; heavy basis rotated by verified SVD/Takagi',
        'axes_C_LLSS_formal': axes,
        'source_operator_indices': [int(i) for i in indices],
        'source_operator_count': len(indices),
        'heavy_mass_basis_diagnostics': str(heavy_diagnostics),
        'required_yukawa_channels': sorted(needed),
        'heavy_fermions_integrated_out_together': 3,
        'active_BSM_fields_below_MF': ['S1', 'S2'],
        'gammaCC_to_weyl_signed_conversion_certified': False,
        'physical_normalization_certified': False,
        'other_dimension_five_hard_operators_computed': False,
        'hard_C5_status': 'hard_C5_unavailable',
        'complete_one_loop_matching': False,
        'audit': audit,
    }


def evaluate_mixed_native_candidate(model: str, uv_at_mf: Any, eft1_at_mf: Any,
                                    *, root: Path, mf: float
                                    ) -> tuple[dict[str, np.ndarray], dict]:
    """Dedicated B/C X/Y native CG interface, never restricted matching.

    Reuses the *existing* GeneralT3MixedExactFermionWilson source driver and
    its exact Majorana heavy-flavour/SU(2) factors. Provides the evolved
    same-run scalar mass matrix at MF to its native X/Y diagonaliser. Any
    X/Y-to-RGBeta coupling/basis dictionary remains a conditional assumption.
    The archived mixed native source itself is fixed at MF=1e5 GeV.
    """
    if model not in MIXED:
        raise ContractError('Dedicated mixed adapter accepts B_-1/C_-1 only')
    if abs(mf-1e5) > 1e-9:
        raise ContractError(f'{model}: archived mixed Matchete source hardcodes '
                            'MF=1e5 GeV; regenerate exact source for other MF')
    from validation.rge.mixed_wilson_tensors import mixed_exact_boundary
    from Numerical.running import (
        intermediate_scalar_state_environment)
    scalars = intermediate_scalar_state_environment(eft1_at_mf)
    required = ('mS1Sq','mS2Sq','muT3GeneralS1S2')
    missing = set(required)-set(scalars)
    if missing:
        raise ContractError(f'{model}: missing native mixed scalar mass coordinates {sorted(missing)}')
    source, audit = mixed_exact_boundary(model, uv_at_mf,
                                        {k:scalars[k] for k in required},
                                        repo_root=root, mu_f=mf)
    tensor = np.asarray(source.raw, dtype=np.complex128)
    by_source = np.asarray(source.by_source, dtype=np.complex128)
    check_finite(tensor, by_source)
    if tensor.shape != (3,3,2,2,8,8):
        raise ContractError(f'{model}: wrong native X/Y tensor shape')
    if not np.allclose(tensor, tensor.transpose(1,0,3,2,4,5), rtol=1e-9, atol=1e-28):
        raise ContractError(f'{model}: mixed source exchange symmetry fails')
    if not np.allclose(tensor, tensor.swapaxes(4,5), rtol=1e-9, atol=1e-28):
        raise ContractError(f'{model}: mixed bosonic exchange symmetry fails')
    n = 8
    labels = list(source.labels)
    if len(labels) != n:
        labels = [f'Matchete_mixed_real_scalar_slot_{i+5}' for i in range(n)]
    return {'C_LLSS_formal': tensor, 'C_LLSS_by_source_formal': by_source,
            'source_indices': np.asarray(source.source_indices, dtype=np.int64),
            'heavy_mass_eigenvalues_gev': np.asarray(audit['heavy_mass_eigenvalues_gev'])}, {
        'status': 'FormalNativeMixedXYFermionTreeCandidate',
        'model':model, 'mu_F_gev':mf,
        'source_matchete_seed':str(source.path.relative_to(root)),
        'source_matchete_seed_sha256':hash_file(source.path),
        'source_signature_sha256':source.hash,
        'source_operator_indices':list(source.source_indices),
        'source_operator_count':len(source.source_indices),
        'axes_C_LLSS_formal': {
            'flavour_1':['e','mu','tau'],'flavour_2':['e','mu','tau'],
            'lepton_su2_1':['1','2'],'lepton_su2_2':['1','2'],
            'scalar_1':labels, 'scalar_2':labels},
        'heavy_fermions_integrated_out_together':3,
        'active_BSM_fields_below_MF':['S1','S2'],
        'mixed_scalar_mass_matrix_scale':'MF',
        'mixed_scalar_mass_matrix_input_coordinates':required,
        'mixed_scalar_eigenbasis_status':'native_XY_diagonaliser_at_MF; '
              'source_to_RGBeta_basis_identification_candidate_not_certified',
        'physical_normalization_certified':False,
        'gammaCC_to_weyl_signed_conversion_certified':False,
        'other_dimension_five_hard_operators_computed':False,
        'hard_C5_status':'hard_C5_unavailable',
        'complete_one_loop_matching':False,
        'mixed_native_diagnostics':audit}


def check_external_hard_matching(path: Path, manifest_path: Path, *, model: str,
                                 mf: float, uv_state_sha: str) -> tuple[np.ndarray, dict]:
    """Accept ONLY a documented independent calculation in the matching basis.

    An absent hard matching is NOT a zero coefficient; it is absent from output.
    External artifacts must carry current same-run UV state hash and exact MF.
    """
    if not path.is_file() or not manifest_path.is_file():
        raise ContractError('Optional hard matching requested but files are missing')
    meta = read_json(manifest_path)
    if (meta.get('model') != model or meta.get('mu_F_gev') != mf or
        meta.get('same_run_uv_state_sha256') != uv_state_sha or
        meta.get('method') != 'independent_one_loop_fermion_threshold_calculation' or
        meta.get('hard_c5_file_sha256') != hash_file(path)):
        raise ContractError('Hard matching is not independently documented for this UV state')
    if not isinstance(meta.get('basis'), str) or not meta['basis']:
        raise ContractError('Hard matching must state its operator/basis normalization')
    with np.load(path, allow_pickle=False) as f:
        if 'C5_hard' not in f:
            raise ContractError('Hard matching file lacks C5_hard')
        c5 = np.asarray(f['C5_hard'], dtype=np.complex128)
    if c5.shape != (3,3) or not np.allclose(c5, c5.T, rtol=1e-10, atol=1e-25):
        raise ContractError('Hard C5 must be 3x3 symmetric in flavour')
    check_finite(c5)
    return c5, meta


# general_batch1_api independent reference
generalbatch1api__doc = 'Read-only native-RGBeta trajectory and threshold-state interface for T3 Batch 2.\n\nThis is a coordinate interface, not a Matchete <-> RGBeta basis conversion.\nEvery represented running parameter can be retrieved at the exact endpoints or\ninterpolated in log(mu); no Wilson coefficient is generated or interpreted here.\n'

from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
from typing import Any

import numpy as np

FORMAT = 't3-thesis-full-general-batch1-rg-v1'


def _sha(path: Path) -> str:
    h = sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def generalbatch1api__read_json(path: Path) -> dict[str, Any]:
    obj = json.loads(Path(path).read_text(encoding='utf-8-sig'))
    if not isinstance(obj, dict):
        raise ValueError('JSON root must be an object: ' + str(path))
    return obj


def encode_native(value: Any) -> Any:
    """JSON representation retaining all complex phases and matrix ordering."""
    if isinstance(value, np.ndarray):
        return encode_native(value.tolist())
    if isinstance(value, (complex, np.complexfloating)):
        z = complex(value)
        if not np.isfinite([z.real, z.imag]).all():
            raise ValueError('Nonfinite complex coupling')
        return {'real': float(z.real), 'imag': float(z.imag)}
    if isinstance(value, (float, int, np.integer, np.floating)):
        v = float(value)
        if not np.isfinite(v):
            raise ValueError('Nonfinite scalar')
        return v
    if isinstance(value, (list, tuple)):
        return [encode_native(x) for x in value]
    if isinstance(value, dict):
        return {str(k): encode_native(v) for k, v in value.items()}
    raise TypeError('Cannot encode native coupling of type ' + type(value).__name__)


def decode_native(value: Any) -> np.ndarray:
    """Decode a scalar or nested matrix from the documented native JSON form."""
    if isinstance(value, dict) and set(value) == {'real', 'imag'}:
        return np.asarray(complex(float(value['real']), float(value['imag'])))
    if isinstance(value, (int, float)):
        return np.asarray(value, dtype=np.complex128)
    if isinstance(value, list):
        # np.array of decoded scalar values; only rank-2 matrices are expected
        return np.asarray([decode_native(v) for v in value], dtype=np.complex128)
    raise ValueError('Invalid native coupling representation')


@dataclass
class NativeBatch1Trajectory:
    folder: Path
    manifest: dict[str, Any]
    arrays: dict[str, np.ndarray]

    @classmethod
    def load(cls, folder: str | Path) -> 'NativeBatch1Trajectory':
        folder = Path(folder)
        meta = generalbatch1api__read_json(folder / 'manifest.json')
        if meta.get('format') != FORMAT or meta.get('status') != 'CandidateGeneralRenormalisableRGIntegrated':
            raise ValueError('Not a completed T3 Batch 1 renormalisable trajectory')
        npz = folder / 'trajectories.npz'
        if _sha(npz) != meta.get('trajectory_sha256'):
            raise ValueError('Trajectory checksum mismatch')
        with np.load(npz, allow_pickle=False) as src:
            arrays = {key: np.array(src[key], copy=True) for key in src.files}
        expected = {'uv__mu_gev', 'eft1__mu_gev'}
        for stage in ('uv', 'eft1'):
            names = meta['coupling_order'][stage]
            if len(names) != len(set(names)):
                raise ValueError('Duplicate coupling names')
            expected.update(f'{stage}__{n}' for n in names)
            scales = arrays.get(f'{stage}__mu_gev')
            if scales is None or scales.ndim != 1 or scales.size < 3:
                raise ValueError('Missing scale trajectory: ' + stage)
            if not np.all(np.isfinite(scales)) or not np.all(np.diff(scales) < 0):
                raise ValueError('Scales must be finite and strictly decreasing')
            for name in names:
                arr = arrays.get(f'{stage}__{name}')
                shape = tuple(meta['coupling_shapes'][stage][name])
                if arr is None or arr.dtype != np.complex128 or arr.shape != (len(scales), *shape):
                    raise ValueError('Missing or wrongly shaped coupling: ' + stage + '/' + name)
                if not np.isfinite(arr).all():
                    raise ValueError('Nonfinite coupling: ' + stage + '/' + name)
        if set(arrays) != expected:
            raise ValueError('Extra or missing native trajectory arrays')
        m = meta['scales_gev']
        if not (np.isclose(arrays['uv__mu_gev'][0], m['UV'], atol=1e-6)
                and np.isclose(arrays['uv__mu_gev'][-1], m['F'], atol=1e-6)
                and np.isclose(arrays['eft1__mu_gev'][0], m['F'], atol=1e-6)
                and np.isclose(arrays['eft1__mu_gev'][-1], m['S'], atol=1e-6)):
            raise ValueError('Trajectory scale endpoints inconsistent with manifest')
        uv_names = set(meta['coupling_order']['uv'])
        eft_names = set(meta['coupling_order']['eft1'])
        forbidden = {'MF', 'y1', 'y2', 'y1Conj', 'y2Conj'}
        if forbidden & eft_names or not eft_names <= uv_names:
            raise ValueError('Heavy fermion not decoupled or lost EFT1 running coordinates')
        shifts = meta.get('eft1_boundary_deltas', {})
        if not isinstance(shifts, dict) or not set(shifts) <= eft_names:
            raise ValueError('Unknown EFT1 boundary shifts in the manifest')
        for name in eft_names:
            lhs = arrays[f'uv__{name}'][-1] + (decode_native(shifts[name]) if name in shifts else 0)
            rhs = arrays[f'eft1__{name}'][0]
            if not np.allclose(lhs, rhs, rtol=1e-10, atol=1e-9):
                raise ValueError('Discontinuous fermion boundary after declared shift: ' + name)
        return cls(folder, meta, arrays)

    @property
    def model(self) -> str:
        return str(self.manifest['model'])

    def at(self, stage: str, mu_gev: float) -> dict[str, np.ndarray]:
        """Logarithmic interpolation over a *saved* RG segment.

        For exact matching use the saved threshold inputs, not interpolation.
        Interpolating complex coordinates is a numerical convenience, and is
        not equivalent to re-solving the RGEs at the requested scale.
        """
        if stage not in ('uv', 'eft1'):
            raise ValueError('stage must be uv or eft1')
        scale = float(mu_gev)
        s = self.arrays[f'{stage}__mu_gev']
        if not np.isfinite(scale) or not s[-1] <= scale <= s[0]:
            raise ValueError('Requested scale is outside the saved trajectory')
        x = np.log(s[::-1])
        out: dict[str, np.ndarray] = {}
        for name in self.manifest['coupling_order'][stage]:
            data = self.arrays[f'{stage}__{name}'][::-1]
            shape = data.shape[1:]
            flat = data.reshape((len(s), -1))
            interp = np.array([np.interp(np.log(scale), x, flat[:, i].real)
                               + 1j * np.interp(np.log(scale), x, flat[:, i].imag)
                               for i in range(flat.shape[1])], dtype=np.complex128)
            out[name] = interp.reshape(shape)
        return out

    def at_fermion_threshold(self) -> dict[str, np.ndarray]:
        return {n: self.arrays['uv__' + n][-1].copy()
                for n in self.manifest['coupling_order']['uv']}

    def at_scalar_threshold(self) -> dict[str, np.ndarray]:
        return {n: self.arrays['eft1__' + n][-1].copy()
                for n in self.manifest['coupling_order']['eft1']}

    def fermion_matching_input(self) -> dict[str, Any]:
        if _sha(self.folder / 'fermion_matching_input.json') != self.manifest['fermion_matching_input_sha256']:
            raise ValueError('Fermion matching input checksum mismatch')
        return generalbatch1api__read_json(self.folder / 'fermion_matching_input.json')

    def scalar_matching_input(self) -> dict[str, Any]:
        if _sha(self.folder / 'scalar_matching_input.json') != self.manifest['scalar_matching_input_sha256']:
            raise ValueError('Scalar matching input checksum mismatch')
        return generalbatch1api__read_json(self.folder / 'scalar_matching_input.json')


# Alias with a short, stable name for the Batch 2 integration code.
load_batch1 = NativeBatch1Trajectory.load


_PILOT_MODELS = ('A_-4', 'D_-2')

def _pilot_require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError('Batch1 full-general RG: ' + message)

def read_benchmark(path: Path) -> dict:
    cfg = generalbatch1api__read_json(path)
    _pilot_require(cfg.get('schema') == 't3-thesis-benchmark-two-model-pilot-v1',
            'expected source thesis benchmark JSON schema')
    _pilot_require(cfg.get('scales_GeV') == {'UV': 1e7, 'F': 1e5, 'S': 1e3, 'low': 100.},
            'expected thesis 1e7 -> 1e5 -> 1e3 -> 100 GeV scales')
    _pilot_require(cfg.get('lambdaT3_UV') == 0.1 and cfg.get('lambda_other_UV') == 0.01,
            'thesis scalar coupling inputs unexpectedly changed')
    _pilot_require(cfg.get('class_E_extra_half_factor') is False,
            'historical class E half factor cannot enter this benchmark')
    _pilot_require(set(_PILOT_MODELS) <= set(cfg.get('models', {})), 'missing model thesis Yukawa inputs')
    _pilot_require(len(cfg.get('heavy_fermion_masses_UV_GeV', [])) == 3,
            'need three heavy Dirac masses')
    return cfg

def real_yukawas(cfg: dict, model: str) -> tuple[np.ndarray, np.ndarray]:
    scale = float(cfg['fitting']['input_Yukawa_scale'])
    _pilot_require(scale == 1e-4, 'unexpected original Yukawa input scaling')
    mats = []
    for key in ('y1_UV_times_1e4', 'y2_UV_times_1e4'):
        raw = np.asarray(cfg['models'][model][key], dtype=float)
        _pilot_require(raw.shape == (3, 3) and np.isfinite(raw).all(),
                model + ': invalid real Yukawa input ' + key)
        mats.append(raw * scale)
    return mats[0], mats[1]

def encode_matrix(array: np.ndarray) -> list:
    a = np.asarray(array, dtype=np.complex128)
    _pilot_require(a.shape == (3, 3) and np.isfinite(a).all(), 'expected finite 3x3 matrix')
    return encode_native(a)

def thesis_overrides(cfg: dict, model: str, names: list[str], options: Any) -> dict:
    """Reuse Workstream-B SM flavour conventions; replace all thesis BSM inputs."""
    from validation.rge.background.runner import _bench_overrides
    base = _bench_overrides(model, names, options)
    _pilot_require(set(base) <= set(names), 'development initializer added unknown beta variables')
    values = dict(base)
    y1, y2 = real_yukawas(cfg, model)
    values.update({
        'MF': encode_matrix(np.diag(np.asarray(cfg['heavy_fermion_masses_UV_GeV'], dtype=float))),
        'y1': encode_matrix(y1), 'y2': encode_matrix(y2),
        'lambdaH': float(cfg['lambdaH_UV']),
        'lambdaT3': float(cfg['lambdaT3_UV']),
    })
    values.update({n: float(v) for n, v in cfg['gauge_UV'].items()})
    values.update({n: float(v) for n, v in cfg['scalar_masses_squared_UV_GeV2'].items()})
    for name in names:
        if name.startswith('lambda') and name not in ('lambdaH', 'lambdaT3'):
            values[name] = float(cfg['lambda_other_UV'])
        elif name.startswith('muT3General'):
            values[name] = {'real': 0.0, 'imag': 0.0}
        elif name in ('y1Conj', 'y2Conj'):
            values[name] = encode_matrix(np.zeros((3, 3), dtype=complex))
    _pilot_require(set(values) <= set(names), 'UV overrides contain unknown couplings')
    return values

