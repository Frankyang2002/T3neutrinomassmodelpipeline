"""Independent validation calculations: native quartic action.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import sympy as sp
import numpy as np
from Numerical.State import spec_for
from Numerical.running import state_environment
from validation.rge.background.ContinuousScalarReference import beta
from validation.rge.background.ContinuousScalarReference import gauge_tensors
from validation.rge.background.ContinuousScalarReference import symmetric_slots
from validation.rge.background.ContinuousScalarReference import three_pairings
from validation.matching.fixed_order_references import TOL
from validation.matching.fixed_order_references import insist
from validation.matching.fixed_order_references import relative
from validation.matching.scalar.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_trace_gram as trace_gram
ROOT = Path(__file__).resolve().parents[2]
from validation.matching.fermion.FiniteCorrections import MAJORANA
from validation.matching.fermion.FiniteCorrections import cubic_blocks
from copy import deepcopy

# QuarticPrefactorAudit reference
quartic_prefactor_audit_FOLDER = Path('output/general_t3_stage22')
INPUTS = ('matchete_tensors.json', 'rgbeta_native_declarations.json',
          'rgbeta_native_invariants.json', 'stage22_aligned_geometry_diagnostics.json')
EXPECTED_CLASSES = {
    'DirectGeometryCandidate': 32,
    'PseudorealReindexCandidate': 8,
    'CalibratedTripletCGCandidate': 6,
    'CorrectedReusedInvariantCandidate': 4,
}
POST_STAGE24_CLASSES = {
    'DirectGeometryCandidate': 32,
    'CorrectedBCReusedInvariantCandidate': 8,
    'CalibratedTripletCGCandidate': 6,
    'CorrectedReusedInvariantCandidate': 4,
}
VALID_CLASS_PROFILES = (EXPECTED_CLASSES, POST_STAGE24_CLASSES)
CORRECTED = 'del[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4]'
CORRECTED_FUNCTION = 'del[SU2L[fund],#1,#3]*eps[SU2L[fund],#2,#4]&'
PREFIX = '6*Matrix[{}][##1]&'


def quartic_prefactor_audit_fail(msg):
    raise ValueError('Stage23 fail-closed: ' + msg)


def quartic_prefactor_audit_compact(s):
    return re.sub(r'\s+', '', s)


def quartic_prefactor_audit_parse_permutations(s):
    if not isinstance(s, str) or not re.fullmatch(r'[\s{},1-4]+', s):
        quartic_prefactor_audit_fail('Malformed native UniqueArrangements')
    arr = re.findall(r'\{\s*([1-4]\s*,\s*[1-4]\s*,\s*[1-4]\s*,\s*[1-4])\s*\}', s)
    reconstructed = '{' + ','.join('{' + quartic_prefactor_audit_compact(x) + '}' for x in arr) + '}'
    if quartic_prefactor_audit_compact(reconstructed) != quartic_prefactor_audit_compact(s):
        quartic_prefactor_audit_fail('Unexpected UniqueArrangements serialization')
    vals = [tuple(int(y) for y in x.split(',')) for x in arr]
    if not vals or len(vals) != len(set(vals)) or any(sorted(v) != [1, 2, 3, 4] for v in vals):
        quartic_prefactor_audit_fail('Non-unique or non-permutation native arrangements')
    return vals


def scalar_component_prefactor(native_factor, nperms):
    """Coefficient per term after 1/4! real-tensor contraction and averaging.

    This proves 6/24=1/4 as a real-field *component* coefficient for one
    unsymmetrised contraction. It is not a full physical tensor comparison.
    """
    if native_factor != 6 or not isinstance(nperms, int) or not 1 <= nperms <= 24:
        quartic_prefactor_audit_fail('Nonstandard RGBeta quartic coupling normalisation')
    return sp.Rational(native_factor, nperms) * nperms / sp.factorial(4)


def exact_matrix(raw):
    if not isinstance(raw, list) or not raw or any(not isinstance(r, list) or
                                                       len(r) != len(raw) for r in raw):
        quartic_prefactor_audit_fail('Geometry matrix must be square')
    if len(raw) > 2:
        quartic_prefactor_audit_fail('Unexpected dimension beyond the certified Stage22 geometric inventory')
    vals = []
    for row in raw:
        v = []
        for elem in row:
            if not isinstance(elem, str) or not re.fullmatch(r'[0-9 +\-*/()sqrtI]+', elem):
                quartic_prefactor_audit_fail('Invalid exact algebraic matrix entry')
            expr = sp.sympify(elem, locals={'sqrt': sp.sqrt, 'I': sp.I})
            if expr.free_symbols or sp.simplify(sp.im(expr)) != 0:
                quartic_prefactor_audit_fail('Unsupported or complex geometry matrix entry')
            v.append(expr)
        vals.append(v)
    mat = sp.Matrix(vals)
    if sp.simplify(mat.det()) == 0:
        quartic_prefactor_audit_fail('Singular block: cannot recover coupling coefficients')
    return mat


def plain(expr):
    return str(sp.simplify(expr))


def required_inputs(base):
    data = {}
    for name in INPUTS:
        path = base / name
        if not path.is_file():
            quartic_prefactor_audit_fail(f'Missing {path}; regenerate native Stage22 exports and aligned geometry')
        data[name] = json.loads(path.read_text(encoding='utf-8-sig'))
    return data


def calculate(data):
    mat = data[INPUTS[0]]
    dec = data[INPUTS[1]]
    inv = data[INPUTS[2]]
    geo = data[INPUTS[3]]
    if mat.get('quartic_slot_count') != 50 or inv.get('total_slots') != 50:
        quartic_prefactor_audit_fail('Incomplete Matchete/RGBeta quartic inventories')
    models = mat.get('models', {})
    if set(models) != set(dec.get('models', {})) or set(models) != set(inv.get('models', {})) or set(models) != set(geo.get('models', {})) or len(models) != 16:
        quartic_prefactor_audit_fail('Missing or inconsistent model keys')
    profile = next((p for p in VALID_CLASS_PROFILES
                    if geo.get('totals') == {'slots': 50, 'blocks': 46, **p}), None)
    if profile is None:
        quartic_prefactor_audit_fail('Aligned geometry is not a reviewed pre/post Stage24 whole-model class profile')
    if geo.get('physical_coupling_map_certified') is not False or geo.get('physical_prefactors_verified') is not False:
        quartic_prefactor_audit_fail('Geometry certification fields inconsistent with conditional pipeline')
    status_counts = Counter()
    rows = []
    coupled_symbols = []
    for model in sorted(models):
        mt = models[model]['tensors']
        dd = dec['models'][model]['declarations']
        ii = inv['models'][model]['invariants']
        gg = geo['models'][model]
        mby = {x['symbol']: x for x in mt}
        dby = {x['symbol']: x for x in dd}
        iby = {x['symbol']: x for x in ii}
        if len(mby) != len(mt) or len(dby) != len(dd) or len(iby) != len(ii):
            quartic_prefactor_audit_fail('Duplicate slot symbol in ' + model)
        for slot in dd:
            symbol = slot['symbol']
            if symbol not in iby or slot.get('self_conjugate') is not False or iby[symbol].get('self_conjugate') is not False:
                quartic_prefactor_audit_fail('Inconsistent native quartic metadata: ' + model + '/' + symbol)
            if quartic_prefactor_audit_compact(slot['coupling_factor_inputform']) != PREFIX.format(symbol) or quartic_prefactor_audit_compact(iby[symbol]['native_coupling_function_inputform']) != PREFIX.format(symbol):
                quartic_prefactor_audit_fail('Native normalisation is not exactly 6*Matrix: ' + model + '/' + symbol)
            if quartic_prefactor_audit_compact(slot['unique_arrangements_inputform']) != quartic_prefactor_audit_compact(iby[symbol]['native_unique_arrangements_inputform']):
                quartic_prefactor_audit_fail('Native UniqueArrangements disagree: ' + model + '/' + symbol)
            if quartic_prefactor_audit_compact(slot['invariant_inputform']) != quartic_prefactor_audit_compact(iby[symbol]['native_invariant_function_inputform']):
                quartic_prefactor_audit_fail('Native invariant functions disagree: ' + model + '/' + symbol)
            if model in ('B_-1','C_-1') and symbol == 'lambdaHHdagS1barS2barCross':
                if (quartic_prefactor_audit_compact(iby[symbol]['native_invariant_expression_inputform']) != CORRECTED or
                        quartic_prefactor_audit_compact(slot['invariant_inputform']) != CORRECTED_FUNCTION):
                    quartic_prefactor_audit_fail('B/C reused invariant still pre-fix or stale: ' + model)
            perms = quartic_prefactor_audit_parse_permutations(slot['unique_arrangements_inputform'])
            if scalar_component_prefactor(6, len(perms)) != sp.Rational(1, 4):
                quartic_prefactor_audit_fail('RGBeta real-component quartic prefactor inconsistency')
            coupled_symbols.append((model, symbol, len(perms)))
        if set(dby) != set(iby):
            quartic_prefactor_audit_fail('Native declaration and invariant symbol sets differ')
        used_m, used_r = set(), set()
        for block in gg:
            cls = block['status']
            if cls not in profile:
                quartic_prefactor_audit_fail('Unrecognised provisional geometry class')
            status_counts[cls] += len(block['rgbeta_symbols'])
            msyms = block['matchete_symbols']
            rsyms = block['rgbeta_symbols']
            if len(msyms) != len(rsyms) or len(set(msyms)) != len(msyms) or len(set(rsyms)) != len(rsyms):
                quartic_prefactor_audit_fail('Invalid block symbol count')
            if any(s not in mby or mby[s]['potential_prefactor'] != '1' for s in msyms):
                quartic_prefactor_audit_fail('Missing Matchete scalar potential coefficient 1')
            if any(s not in dby for s in rsyms):
                quartic_prefactor_audit_fail('Missing native RGBeta block symbols')
            if used_m.intersection(msyms) or used_r.intersection(rsyms):
                quartic_prefactor_audit_fail('Coupling symbol used in multiple geometry blocks')
            used_m.update(msyms); used_r.update(rsyms)
            geom = block['geometric']
            if (geom['matchete_symbols'] != msyms or geom['rgbeta_symbols'] != rsyms or
                geom['counts'] != block['counts'] or geom.get('maximum_exact_component_residual') != '0' or
                not geom.get('tensor_equality') or not geom.get('zero_coupling_recovery')):
                quartic_prefactor_audit_fail('Inexact or incoherent basis geometry')
            A = exact_matrix(geom['r_in_m'])
            inverse = A.inv()
            candidate = -inverse  # Matchete Lagrangian = - RGBeta quartic potential
            if any(sp.simplify(x) != 0 for x in A*candidate + sp.eye(A.rows)):
                quartic_prefactor_audit_fail('Failed signed map recovery')
            rows.append({
                'model': model, 'block': block['block'], 'geometry_class': cls,
                'matchete_couplings': msyms, 'rgbeta_couplings': rsyms,
                'r_in_m': [[plain(A[i,j]) for j in range(A.cols)] for i in range(A.rows)],
                'lambda_rgbeta_from_lambda_matchete_if_assumptions_hold':
                    [[plain(candidate[i,j]) for j in range(candidate.cols)] for i in range(candidate.rows)],
                'native_rgbeta_permutation_counts': {s:len(quartic_prefactor_audit_parse_permutations(dby[s]['unique_arrangements_inputform'])) for s in rsyms},
                'component_prefactor_one_ordered_orientation': '1/4',
                'assumed_relative_potential_sign': '-1',
                'physical_mapping_certified': False,
            })
        if used_m != set(mby) or used_r != set(dby):
            quartic_prefactor_audit_fail('Geometric blocks do not exhaust native coupling slots in ' + model)
    if status_counts != Counter(profile) or len(coupled_symbols) != 50 or len(rows) != 46:
        quartic_prefactor_audit_fail('Unexpected 16-model slot/block total')
    return {
        'format': 'stage23-exact-source-prefactors-conditional-signed-maps-v1',
        'status': 'SourceQuarticNormalisationVerifiedConditionalSignedMapsNotPhysicalCertification',
        'source_verified': {
            'rgbeta_addquartic_complex_slot_count': 4,
            'rgbeta_quartic_real_tensor_factor': '24*(1/sqrt(2))**4=6',
            'rgbeta_permutation_averaging': 'CouplingTensorMap/AvgPermutations uses 1/N unique arrangements',
            'rgbeta_real_component_coefficient_per_orientation': '6/N*N/24=1/4',
            'matchete_export_potential_prefactors_all': '1',
            'matchete_export_records': 50,
            'native_rgbeta_coupling_functions_checked': 50,
            'native_rgbeta_unique_arrangements_checked': 50,
            'upstream_rgbeta_source': 'aethomsen/RGBeta Package/FieldsAndCouplings.m lines 751-787, 931-941, 1035-1046',
            'matchete_source': 'validation/native/matchete/ExportGeneralT3ScalarTensorMatchete.wl and Lagrangian/interactions/ScalarPotential.wl',
        },
        'conditional_assumptions': [
            'The physical Matchete interaction uses +lambda_M multiplied by the exported invariant in the Lagrangian',
            'RGBeta defines quartic interactions in the Lagrangian with the conventional -V sign and V=Lam real-scalar quartic/24',
            'A single global conjugate-doublet component transformation must be justified if the historical Stage22 B/C J reindexing profile is used',
            'The symmetric-doublet triplet CG has the same physical normalisation as RGBeta native delS2 for all six cases',
            'The corrected native B/C 110101 invariant is used in live RGBeta (source exports must be fresh)',
            'Stage24 remaining four reused invariants use their reviewed exact component tensors when the Stage24 corrected profile is active',
        ],
        'source_prefactors_verified': True,
        'global_su2_component_basis_verified': False,
        'live_real_scalar_quartic_action_verified': False,
        'signed_physical_coupling_map_certified': False,
        'production_modified': False,
        'totals': {'models': 16, 'slots': 50, 'blocks': 46, **dict(status_counts)},
        'blocks': rows,
    }


def quartic_prefactor_audit_run(base=quartic_prefactor_audit_FOLDER, output=None):
    data = required_inputs(base)
    for filename, value in zip(INPUTS[:3], [data[x] for x in INPUTS[:3]]):
        expected = data[INPUTS[3]].get('input_sha256', {}).get(filename)
        if not expected or hashlib.sha256((base / filename).read_bytes()).hexdigest() != expected:
            quartic_prefactor_audit_fail('Aligned geometry input hashes stale: ' + filename)
    report = calculate(data)
    if output is not None:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    return report


def quartic_prefactor_audit_main():
    ap = argparse.ArgumentParser(description='Stage 23: read-only, exact quartic prefactor audit and CONDITIONAL coupling maps.\n\nThe native RGBeta quartic tensor is normalised as 24*(1/sqrt(2))**4=6\nfor four complex scalar slots (RGBeta v1.2 FieldsAndCouplings.m AddQuartic).\nCouplingTensorMap averages over native UniqueArrangements.  This check DOES NOT\nestablish a global Matchete/RGBeta field-component identification or certify\npotential signs. No running/production files are modified.\n\npython -m validation.rge.native_quartic_action QuarticPrefactorAudit\n')
    ap.add_argument('--input-dir', type=Path, default=quartic_prefactor_audit_FOLDER)
    ap.add_argument('--output', type=Path,
                    default=quartic_prefactor_audit_FOLDER / 'stage23_quartic_prefactor_candidates.json')
    args = ap.parse_args()
    try:
        result = quartic_prefactor_audit_run(args.input_dir, args.output)
    except (KeyError, ValueError, TypeError, OSError) as exc:
        ap.exit(2, str(exc) + '\n')
    print('Stage 23 exact native quartic prefactors: 50/50; 46/46 blocks')
    print('Conditional signed coupling-map matrices:', len(result['blocks']))
    print('Physical Matchete/RGBeta coupling mapping: UNCERTIFIED')
    print('Report:', args.output)

# T3UVComponentQuartics reference
def heavy_quartic_numerator(block, ye, q):
    """Return the extra scalar anomalous-dimension and Weyl-box terms."""
    from validation.matching.fermion.FiniteCorrections import quartic_leg_shift
    from validation.matching.fermion.FiniteCorrections import charged_lepton_vertex
    dimension = len(q)
    gamma = np.zeros((dimension, dimension))
    gamma[4:, 4:] = trace_gram(block, np.ones(3))

    # B maps light leptons to right-hand Weyl partners. The Higgs and
    # heavy scalar vertices act on disjoint partner columns, but both
    # share the same six light rows. This keeps the mixed Ye–heavy box.
    gram = np.zeros((dimension, dimension, 6, 6), complex)
    for start, vertex in ((0, charged_lepton_vertex(ye)), (4, block)):
        matrices = vertex.transpose(2, 0, 1)
        region = slice(start, start+len(matrices))
        gram[region, region] = matrices[:, None] @ matrices[None, :].conj().swapaxes(-1, -2)
    gram = (gram+gram.swapaxes(0, 1))/2
    # The quartic pole is -Tr[(Y†Y)^2] for symmetric Weyl Y. The trace
    # on [0,B; B^T,0] gives twice Tr[(BB†)^2]. Four derivatives give
    # eight permutations per pairing; the SM-only Higgs box is in beta().
    contraction = (gram.reshape(dimension**2, 36) @ gram.swapaxes(-1, -2).reshape(dimension**2, 36).T)
    box = -16*three_pairings(contraction.real.reshape(q.shape))
    box[:4, :4, :4, :4] = 0.
    return quartic_leg_shift(q, gamma), box


class UVQuarticFlow:
    def __init__(self, model, potential):
        _, self.quartic, names, self.factors, _, _ = potential
        self.majorana = model in MAJORANA
        self.gauge = gauge_tensors(model)
        dimension = self.gauge[0].shape[-1]
        self.zero_mass = np.zeros((dimension, dimension))
        _, self.indices, _, _ = symmetric_slots(dimension)
        self.slots = [(name, phase) for name in sorted(names)
                      for phase in ((1., 1j) if spec_for(name).kind == "complex" else (1.,))]
        zero = dict.fromkeys(names, 0.)
        self.columns = np.column_stack([self.quartic({**zero, name: phase})[self.indices] for name, phase in self.slots])
        insist(np.linalg.matrix_rank(self.columns) == len(self.slots), f"{model}: component quartic basis is singular")
        self.projector = np.linalg.pinv(self.columns)

        self.vertices = {}
        zero_yukawas = {name: np.zeros((3, 3), complex) for name in self.factors}
        for name, normalization in self.factors.items():
            blocks, _ = cubic_blocks(ROOT, model, {**zero_yukawas, name: np.eye(3)})
            leg = 0 if name.startswith("y1") else 1
            # Identity flavour probe isolates the numerical weak/real-scalar CG.
            self.vertices[name] = (leg, blocks[leg][:2, 0]/normalization)

    def heavy_vertex(self, values):
        weak, scalar = next(iter(self.vertices.values()))[1].shape[1:]
        blocks = np.zeros((2, 6, 3, weak, scalar), complex)
        for name, (leg, coefficient) in self.vertices.items():
            blocks[leg] += np.einsum("pr,ifa->pirfa", values[name].conj(), coefficient).reshape(blocks[leg].shape)
        joint = blocks.sum(axis=0) if self.majorana else np.concatenate((blocks[0], blocks[1]), axis=2)
        return joint.reshape(6, -1, scalar)

    def project(self, tensor):
        sampled = tensor[self.indices]
        coefficients = self.projector @ sampled
        error = relative(self.columns @ coefficients, sampled)
        insist(error < TOL, f"Component quartic beta left the invariant basis: {error:.3e}")
        derivatives = dict.fromkeys((name for name, _ in self.slots), 0.)
        for (name, phase), value in zip(self.slots, coefficients, strict=True):
            derivatives[name] += phase*value
        return derivatives, error

    def __call__(self, state):
        from validation.rge.background.runner import SM_NAMES
        values = state_environment(state)
        sm = {name: values[name] for name in SM_NAMES}
        q = self.quartic(values)
        _, _, scalar = beta(sm, self.zero_mass, q, self.gauge)
        legs, box = heavy_quartic_numerator(self.heavy_vertex(values), sm["ye"], q)
        return self.project(scalar+legs+box)[0]

# NativeQuarticActionAudit reference
native_quartic_action_audit_parse_permutations = quartic_prefactor_audit_parse_permutations
stage23_run = quartic_prefactor_audit_run

native_quartic_action_audit_FOLDER = Path('output/general_t3_stage22')
LIVE = 'stage25_live_native_quartic_assembly.json'
DECL = 'rgbeta_native_declarations.json'
FORMAT = 'stage25-live-rgbeta-quartic-assembly-v1'
EXPECTED_STATUS = 'NativeComplexQuarticAssemblyCheckedNotPhysicalPotentialSignCertificate'
NEVER_CERTIFIED = (
    'native_complex_species_to_cartesian_real_intertwiner_verified',
    'matchete_relative_potential_sign_verified',
    'physical_coupling_mapping_certified',
    'production_modified',
)

# The saved Stage23 candidate JSON was produced before the source-file rename.
# This *one* string is descriptive provenance, not a physics input or checksum.
# All other fields and Stage22 input SHA-256 checks must still agree exactly.
HISTORICAL_EXPORT_PROVENANCE = (
    'scripts/ExportGeneralT3Stage22Matchete.wl and '
    'Lagrangian/interactions/ScalarPotential.wl'
)
RENAMED_EXPORT_PROVENANCE = (
    'validation/native/matchete/ExportGeneralT3ScalarTensorMatchete.wl and '
    'Lagrangian/interactions/ScalarPotential.wl'
)


def native_quartic_action_audit_fail(message: str):
    raise ValueError('Stage25 fail-closed: ' + message)


native_quartic_action_audit_compact = quartic_prefactor_audit_compact


def verify_stored_stage23(stored: dict, freshly_computed: dict) -> None:
    """Allow only the verified filename-only change in stored provenance.

    The Stage23 generator independently validates the Stage22 byte hashes
    before returning ``freshly_computed``. No scientific result, model record,
    tensor block, certification flag, or other metadata is waived here.
    """
    if stored == freshly_computed:
        return
    if not isinstance(stored, dict) or not isinstance(freshly_computed, dict):
        native_quartic_action_audit_fail('Stage23 stored report is stale against current Stage22 inputs')
    saved_sources = stored.get('source_verified')
    current_sources = freshly_computed.get('source_verified')
    if not isinstance(saved_sources, dict) or not isinstance(current_sources, dict):
        native_quartic_action_audit_fail('Stage23 stored report is stale against current Stage22 inputs')
    if (saved_sources.get('matchete_source') not in (HISTORICAL_EXPORT_PROVENANCE,
            'RGE/general/wolfram/ExportGeneralT3ScalarTensorMatchete.wl and Lagrangian/interactions/ScalarPotential.wl') or
            current_sources.get('matchete_source') != RENAMED_EXPORT_PROVENANCE):
        native_quartic_action_audit_fail('Stage23 stored report is stale against current Stage22 inputs')
    historical_projection = deepcopy(freshly_computed)
    historical_projection['source_verified']['matchete_source'] = saved_sources['matchete_source']
    if stored != historical_projection:
        native_quartic_action_audit_fail('Stage23 stored report is stale against current Stage22 inputs')


def verify(live: dict, declarations: dict, stage23: dict) -> dict:
    if live.get('format') != FORMAT or live.get('status') != EXPECTED_STATUS:
        native_quartic_action_audit_fail('unexpected live Wolfram source or output format')
    if live.get('models_checked') != 16 or live.get('slots_checked') != 50:
        native_quartic_action_audit_fail('incomplete live model/slot coverage')
    if any(live.get(k) is not False for k in NEVER_CERTIFIED):
        native_quartic_action_audit_fail('native assembly evidence must not assert physical certification or production changes')
    if live.get('all_native_permutation_reconstructions_exact') is not True or \
            live.get('all_complex_conjugate_metric_two_verified') is not True:
        native_quartic_action_audit_fail('runtime native assembly or complex scalar metric was not verified')
    dm = declarations.get('models', {})
    lm = live.get('models', {})
    if not isinstance(dm, dict) or set(dm) != set(lm) or len(dm) != 16:
        native_quartic_action_audit_fail('live and native declaration model sets differ')
    if stage23.get('source_prefactors_verified') is not True or \
            stage23.get('signed_physical_coupling_map_certified') is not False:
        native_quartic_action_audit_fail('Stage23 is not the conditional verified source report')
    if stage23.get('totals', {}).get('slots') != 50 or stage23.get('totals', {}).get('blocks') != 46:
        native_quartic_action_audit_fail('Stage23 whole-model totals changed')
    if not isinstance(stage23.get('blocks'), list) or len(stage23['blocks']) != 46:
        native_quartic_action_audit_fail('expected exactly 46 Stage23 conditional transformation blocks')
    stage23_perms = {}
    for block in stage23['blocks']:
        model = block['model']
        counts = block['native_rgbeta_permutation_counts']
        if not isinstance(counts, dict) or set(counts) != set(block['rgbeta_couplings']):
            native_quartic_action_audit_fail('Stage23 block permutation metadata malformed')
        for symbol, count in counts.items():
            key = (model, symbol)
            if key in stage23_perms:
                native_quartic_action_audit_fail('duplicate Stage23 RGBeta quartic')
            stage23_perms[key] = count
    validated = 0
    permutation_arrangements = 0
    across = {}
    for model in sorted(dm):
        rows = lm[model]
        native = dm[model].get('declarations', [])
        if not isinstance(rows, list) or not isinstance(native, list) or len(rows) != len(native):
            native_quartic_action_audit_fail('live row count differs from Stage22 declarations in ' + model)
        known = {row['symbol']: row for row in native}
        if len(known) != len(native):
            native_quartic_action_audit_fail('duplicate Stage22 declaration symbol in ' + model)
        seen = set()
        for row in rows:
            symbol = row.get('symbol')
            if symbol not in known or symbol in seen:
                native_quartic_action_audit_fail('missing or duplicate live RGBeta symbol in ' + model)
            seen.add(symbol)
            d = known[symbol]
            n = len(native_quartic_action_audit_parse_permutations(d['unique_arrangements_inputform']))
            if row.get('native_permutations') != n or row.get('native_assembly_rules_checked') != n:
                native_quartic_action_audit_fail('live permutation count differs for ' + model + '/' + symbol)
            if row.get('assembly_equals_independent_permutation_reconstruction') is not True or \
                    row.get('complex_conjugate_metric_two_verified') is not True:
                native_quartic_action_audit_fail('unverified native quartic assembly for ' + model + '/' + symbol)
            idx = row.get('field_species_positions')
            if not isinstance(idx, list) or len(idx) != 4 or any(type(x) is not int or x <= 0 for x in idx):
                native_quartic_action_audit_fail('bad native complex species index map for ' + model + '/' + symbol)
            if native_quartic_action_audit_compact(row.get('native_coupling_value_inputform', '')) != f'6*{symbol}':
                native_quartic_action_audit_fail('unexpected live quartic coupling factor in ' + model + '/' + symbol)
            if stage23_perms.get((model, symbol)) != n:
                native_quartic_action_audit_fail('Stage23/native permutation count mismatch: ' + model + '/' + symbol)
            permutation_arrangements += n
            validated += 1
        if seen != set(known):
            native_quartic_action_audit_fail('live data missed slots in ' + model)
        across[model] = len(seen)
    if validated != 50 or len(stage23_perms) != 50:
        native_quartic_action_audit_fail('50-slot coverage failed')
    return {
        'format': 'stage25-native-complex-quartic-assembly-verified-v1',
        'status': 'NativeAssemblyVerifiedPhysicalCouplingMapUncertified',
        'models_checked': 16,
        'slots_checked': validated,
        'blocks_covered': 46,
        'native_permutation_rules_checked': permutation_arrangements,
        'live_rgbeta_coupling_tensor_map_checked': True,
        'live_complex_field_metric_two_checked': True,
        'stage23_permutation_alignment_checked': True,
        'models': across,
        'physical_coupling_mapping_certified': False,
        'remaining_requirements': [
            'Independently establish the global Matchete/RGBeta SU2 and Cartesian-real component intertwiner, including triplets',
            'Independently establish the overall relative Lagrangian-to-potential sign in the native RGBeta action',
            'Compare the complete native quartic action, including Hermitian conjugates and identical-field factors, rather than treating CouplingTensorMap alone as physical certification',
        ],
        'production_modified': False,
    }


def native_quartic_action_audit_run(folder=native_quartic_action_audit_FOLDER, output=None):
    def load(name):
        p = folder / name
        if not p.is_file():
            native_quartic_action_audit_fail(f'missing {p}; run the live Stage25 Wolfram export and regenerate Stage22 evidence')
        return json.loads(p.read_text(encoding='utf-8-sig'))
    # Recompute Stage23 and recheck its Stage22 input hashes. The only
    # historical compatibility exception is the documented source-path label.
    stage23 = stage23_run(folder, None)
    verify_stored_stage23(load('stage23_quartic_prefactor_candidates.json'), stage23)
    result = verify(load(LIVE), load(DECL), stage23)
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    return result


def native_quartic_action_audit_main():
    parser = argparse.ArgumentParser(description="Read-only check of live RGBeta complex-quartic assembly (historical Stage 25).\n\nThe Wolfram companion calls RGBeta's genuine CouplingTensorMap, scalar index\nmap and complex scalar contraction. This verifies the *native assembly* used\ninside Lam, not the sign relating a Lagrangian to a potential, and not a global\nMatchete-to-RGBeta Cartesian real-field intertwiner. Fail closed.\n\npython -m validation.rge.native_quartic_action NativeQuarticActionAudit\n")
    parser.add_argument('--input-dir', type=Path, default=native_quartic_action_audit_FOLDER)
    parser.add_argument('--output', type=Path,
                        default=native_quartic_action_audit_FOLDER/'stage25_native_quartic_assembly_diagnostics.json')
    args = parser.parse_args()
    try:
        status = native_quartic_action_audit_run(args.input_dir, args.output)
    except (ValueError, OSError, KeyError, TypeError) as e:
        parser.exit(2, str(e) + '\n')
    print('Stage25 live RGBeta assembly:', status['slots_checked'], '/ 50 slots;',
          status['blocks_covered'], '/ 46 blocks')
    print('Native permutation rules checked:', status['native_permutation_rules_checked'])
    print('Global Cartesian basis and relative action sign: UNCERTIFIED')
    print('Physical coupling mapping: UNCERTIFIED')
    print('Report:', args.output)


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('QuarticPrefactorAudit', 'NativeQuarticActionAudit')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.native_quartic_action <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'QuarticPrefactorAudit':
        quartic_prefactor_audit_main()
    elif check == 'NativeQuarticActionAudit':
        native_quartic_action_audit_main()
    return 0




# bc_quartic_invariants independent reference
bcquarticinvariants__doc = 'Independent validation calculations: bc quartic invariants.\n\nOriginal source-specific checks and their acceptance gates remain distinct.\n'

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
from itertools import product
from pathlib import Path
import sympy as sp
from validation.conventions.group_theory.quartic_basis_algebra import solve_basis
from validation.conventions.group_theory.quartic_basis_algebra import exact

# VerifyGeneralT3BCQuarticCovarianceCorrection reference
bcquarticinvariants__ROOT = Path('output/general_t3_stage22')
bcquarticinvariants__FORMAT = 'stage24-live-rgbeta-bc-postfix-covariance-v1'


def verify_generalt3bc_quartic_covariance_correction_verify(wl: dict, matchete: dict) -> dict:
    from validation.conventions.group_theory.bc_quartic_covariance import bc_quartic_remainder_covariance_FIELDS as FIELDS, MODELS, bc_quartic_remainder_covariance_PROPOSED as verify_generalt3bc_quartic_covariance_correction_PROPOSED, bc_quartic_remainder_covariance_components as verify_generalt3bc_quartic_covariance_correction_components
    if wl.get('format') != bcquarticinvariants__FORMAT or wl.get('physical_coupling_mapping_certified') is not False:
        raise ValueError('Wrong Stage24 post-fix Wolfram source phase or certification status')
    if wl.get('native_non_covariant_slots') != 0 or wl.get('native_covariant_slots') != 8:
        raise ValueError('Native Stage24 covariance inventory incomplete')
    if set(wl.get('models', {})) != set(MODELS):
        raise ValueError('Expected B_-1 and C_-1 post-fix native models')
    if not isinstance(matchete, dict) or any(m not in matchete.get('models',{}) for m in MODELS):
        raise ValueError('Matchete models missing')
    n = 0
    for model in MODELS:
        records = wl['models'][model]
        if set(records) != set(verify_generalt3bc_quartic_covariance_correction_PROPOSED):
            raise ValueError(model+': incomplete native quartic symbol inventory')
        mt = matchete['models'][model]['tensors']
        bycount = {}
        for row in mt:
            k = ''.join(str(v) for v in row['counts'])
            bycount.setdefault(k, []).append(row)
        for symbol, entry in records.items():
            ref = [verify_generalt3bc_quartic_covariance_correction_components(verify_generalt3bc_quartic_covariance_correction_PROPOSED[symbol])[idx]
                   for idx in product(range(2), repeat=4)]
            for tag in ('native', 'proposed'):
                audit = entry.get(tag, {})
                if audit.get('su2_covariant') is not True or audit.get('nonzero_residual_components_by_generator') != [0,0,0]:
                    raise ValueError(model+'/'+symbol+': noncovariant registered '+tag)
                actual = audit.get('component_tensor_flat_inputform')
                if not isinstance(actual,list) or len(actual) != len(ref):
                    raise ValueError(model+'/'+symbol+': incomplete '+tag+' components')
                if any(sp.simplify(exact(v) - wanted) != 0 for v,wanted in zip(actual,ref)):
                    raise ValueError(model+'/'+symbol+': incorrect native '+tag+' tensor')
            key = ''.join(str(FIELDS[symbol].count(f)) for f in ('H','Hdag','S1','S1dag','S2','S2dag'))
            mats = bycount.get(key,[])
            if len(mats)!=1 or mats[0]['species'] != FIELDS[symbol]:
                raise ValueError(model+'/'+symbol+': Matchete reference field order or rank changed')
            candidate = {
                'counts': mats[0]['counts'], 'dimensions': mats[0]['dimensions'],
                'species': mats[0]['species'], 'symbol': symbol,
                'components': entry['native']['component_tensor_flat_inputform']
            }
            geom = solve_basis(mats,[candidate])
            if geom.get('r_in_m') != [['1']] or geom.get('maximum_exact_component_residual') != '0':
                raise ValueError(model+'/'+symbol+': exact native Matchete geometry changed')
            n += 1
    if n!=8:
        raise ValueError('Wrong post-fix slot count')
    return {'models_verified':2,'native_su2_pass':8,
            'native_exact_matchete_tensor_matches':8,
            'global_field_component_basis_certified':False,
            'physical_coupling_mapping_certified':False}


def verify_generalt3bc_quartic_covariance_correction_main():
    p=argparse.ArgumentParser(description='Fail-closed Stage24 local post-fix live RGBeta SU(2) comparison.\n\nThis verifies 8 registered native quartic contractions against independently\nspecified component tensors and the original Matchete quartic tensor basis.\nIt is NOT a physical coupling-normalisation certificate.\n\npython -m validation.rge.native_quartic_action VerifyGeneralT3BCQuarticCovarianceCorrection\n')
    p.add_argument('--input-dir',type=Path,default=bcquarticinvariants__ROOT)
    p.add_argument('--wolfram-export',type=Path,
                   default=bcquarticinvariants__ROOT/'stage24_bc_postfix_wolfram_native_covariance.json')
    a=p.parse_args()
    try:
        wl=json.loads(a.wolfram_export.read_text(encoding='utf-8-sig'))
        m=json.loads((a.input_dir/'matchete_tensors.json').read_text(encoding='utf-8-sig'))
        status=verify_generalt3bc_quartic_covariance_correction_verify(wl,m)
    except (ValueError,KeyError,TypeError,IndexError,OSError) as exc:
        p.exit(2,'Stage24 post-fix verification FAILED: '+str(exc)+'\n')
    print('Stage24 post-fix live registered RGBeta verification:',status)
    print('Physical coupling normalisation: UNCERTIFIED')

# VerifyGeneralT3BCQuarticNativeInvariants reference
DEFAULT=Path('output/general_t3_stage22')


def verify_generalt3bc_quartic_native_invariants_verify(py, wl):
    from validation.conventions.group_theory.bc_quartic_covariance import MODELS, OLD, bc_quartic_remainder_covariance_PROPOSED as verify_generalt3bc_quartic_native_invariants_PROPOSED, bc_quartic_remainder_covariance_components as verify_generalt3bc_quartic_native_invariants_components
    if py.get('totals',{}).get('old_non_covariant_slots')!=8 or py.get('physical_coupling_mapping_certified') is not False:
        raise ValueError('Invalid Stage24 Python evidence')
    if wl.get('format')!='stage24-live-rgbeta-bc-other-quartic-covariance-v1' or wl.get('physical_coupling_mapping_certified') is not False:
        raise ValueError('Invalid Wolfram Stage24 export')
    if set(wl.get('models',{})) != set(MODELS):raise ValueError('B/C live model count mismatch')
    n=0
    for model in MODELS:
        w=wl['models'][model]
        if set(w)!=set(verify_generalt3bc_quartic_native_invariants_PROPOSED):raise ValueError('Unexpected B/C live quartic name inventory')
        for sym,item in w.items():
            expected_new=[verify_generalt3bc_quartic_native_invariants_components(verify_generalt3bc_quartic_native_invariants_PROPOSED[sym])[i] for i in product(range(2),repeat=4)]
            expected_old=[verify_generalt3bc_quartic_native_invariants_components(OLD[sym])[i] for i in product(range(2),repeat=4)]
            for key,values,flag in [('native',expected_old,False),('proposed',expected_new,True)]:
                audit=item[key]
                if audit.get('su2_covariant') is not flag or len(audit.get('nonzero_residual_components_by_generator',[]))!=3:
                    raise ValueError(model+'/'+sym+': unexpected live generator result')
                residuals=audit['nonzero_residual_components_by_generator']
                if (residuals==[0,0,0]) is not flag:
                    raise ValueError(model+'/'+sym+': live residual counts incoherent')
                actual=audit.get('component_tensor_flat_inputform')
                if not isinstance(actual,list) or len(actual)!=16 or any(sp.simplify(exact(v)-e)!=0 for v,e in zip(actual,values)):
                    raise ValueError(model+'/'+sym+': Wolfram/Python component tensor mismatch: '+key)
            n+=1
    return {'models_verified':2,'native_failed_expected':n,'proposed_su2_pass':n,
            'exact_python_wolfram_components_agree':True,
            'physical_coupling_mapping_certified':False}


def verify_generalt3bc_quartic_native_invariants_main():
    from validation.conventions.group_theory.bc_quartic_covariance import run as run_python
    p=argparse.ArgumentParser(description='Fail-closed comparison of independent Stage24 Wolfram and Python B/C audits.\n\npython -m validation.rge.native_quartic_action VerifyGeneralT3BCQuarticNativeInvariants\n')
    p.add_argument('--input-dir',type=Path,default=DEFAULT)
    p.add_argument('--wolfram-export',type=Path,default=DEFAULT/'stage24_bc_wolfram_native_covariance.json')
    args=p.parse_args()
    try:
        if not args.wolfram_export.is_file():raise ValueError('Missing live Wolfram Stage24 export')
        py=run_python(args.input_dir)
        wl=json.loads(args.wolfram_export.read_text(encoding='utf-8-sig'))
        result=verify_generalt3bc_quartic_native_invariants_verify(py,wl)
    except (ValueError,KeyError,TypeError,IndexError,OSError) as exc:
        p.exit(2,'Stage24 live check FAILED: '+str(exc)+'\n')
    print('Stage24 live B/C proposed invariant check:',result)
    print('Physical coupling mapping: UNCERTIFIED; production unchanged')

# VerifyGeneralT3SU2Tensor110101Correction reference
def check(data: dict) -> dict:
    from validation.conventions.group_theory.bc_quartic_covariance import EXPECTED, INDEX_GRID, ORIGINAL_FIRST, ORIGINAL_REUSED, rg_beta110101_covariance_PROPOSED as verify_generalt3su2_tensor110101_correction_PROPOSED, rg_beta110101_covariance_components as verify_generalt3su2_tensor110101_correction_components
    if data.get('format') != 'stage22-live-rgbeta-su2-covariance-v1':
        raise ValueError('Unrecognised live Wolfram covariance evidence format')
    if data.get('physical_coupling_mapping_certified') is not False or data.get('potential_prefactors_verified') is not False:
        raise ValueError('Unexpected physical certification in live diagnostic')
    if set(data.get('models',{})) != {'B_-1','C_-1'}:
        raise ValueError('Expected exactly B_-1/C_-1')
    for label in ('B_-1','C_-1'):
        m=data['models'][label]
        if m.get('native_registered_symbols') != [ORIGINAL_FIRST,ORIGINAL_REUSED]:
            raise ValueError(f'{label}: unexpected registered coupling inventory')
        expr=m.get('native_expression_inputform')
        if not isinstance(expr,list) or len(expr)!=2:
            raise ValueError(f'{label}: missing two native invariant expressions')
        e=[''.join(s.split()) for s in expr]
        if e != [EXPECTED[ORIGINAL_FIRST],verify_generalt3su2_tensor110101_correction_PROPOSED]:
            raise ValueError(f'{label}: corrected native expressions not registered')
        audits=m.get('native_covariance_audits')
        if not isinstance(audits,list) or len(audits)!=2:
            raise ValueError(f'{label}: missing native covariance tests')
        for i,expression in enumerate(expr):
            audit=audits[i]
            if audit.get('su2_covariant') is not True or audit.get('nonzero_residual_components_by_generator') != [0,0,0]:
                raise ValueError(f'{label}: native invariant {i} is not SU(2)-covariant')
            expected=[str(verify_generalt3su2_tensor110101_correction_components(expression)[idx]) for idx in INDEX_GRID]
            if audit.get('component_tensor_flat_inputform') != expected:
                raise ValueError(f'{label}: live component tensor differs from the exact Python tensor')
    return {'models_verified':2,'registered_symbols_verified':4,
            'all_native_generator_residuals_zero':True,
            'physical_coupling_mapping_certified':False}


def verify_generalt3su2_tensor110101_correction_main():
    parser=argparse.ArgumentParser(description='Verify the new live Wolfram registered 110101 quartic invariants in B_-1/C_-1.\n\nRun NativeQuarticGeometry.wl covariance after installing\nT3RGBetaModel.wl. This checker accepts ONLY post-fix live source evidence.\nGeometry is not a physical coupling-normalisation certificate.\n')
    parser.add_argument('--input',type=Path,default=Path('output/general_t3_stage22/stage22_110101_wolfram_native_covariance.json'))
    args=parser.parse_args()
    result=check(json.loads(args.input.read_text(encoding='utf-8-sig')))
    print('Stage22 live B/C corrected SU(2) invariant check:',result)
    print('Physical coupling normalisation: UNCERTIFIED')


def bcquarticinvariants__main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('VerifyGeneralT3BCQuarticCovarianceCorrection', 'VerifyGeneralT3BCQuarticNativeInvariants', 'VerifyGeneralT3SU2Tensor110101Correction')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.native_quartic_action <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'VerifyGeneralT3BCQuarticCovarianceCorrection':
        verify_generalt3bc_quartic_covariance_correction_main()
    elif check == 'VerifyGeneralT3BCQuarticNativeInvariants':
        verify_generalt3bc_quartic_native_invariants_main()
    elif check == 'VerifyGeneralT3SU2Tensor110101Correction':
        verify_generalt3su2_tensor110101_correction_main()
    return 0



def _v59_entry_bc_quartic_invariants():
    raise SystemExit(bcquarticinvariants__main())


if __name__ == "__main__":
    raise SystemExit(main())

