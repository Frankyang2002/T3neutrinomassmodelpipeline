"""Independent validation calculations: one loop reference.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

from itertools import permutations
from typing import Mapping
import numpy as np
from collections import Counter
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations
from typing import Iterable

# GeneralEFT1IndependentOneLoopReference reference
REFERENCES = (
    'Fonseca-Olgoso-Santiago JHEP07(2026)094 Eq.(3.10), arXiv:2512.15866v1 Eq.(22)',
    'Aebischer-Bresciani-Selimovic JHEP09(2026)159 Eq.(4.85)',
)
CHANNELS = (
    'scalar_anomalous_dimension', 'yukawa_wavefunction',
    'fermion_anomalous_dimension', 'mixed_yukawa_gauge',
    'scalar_pair', 'conjugate_coefficient_yukawa',
)


def symmetrize_permutation_sum(raw: np.ndarray) -> np.ndarray:
    """Sum four independent external permutations, with repetitions on diagonals."""
    return (raw + raw.swapaxes(0,1) + raw.swapaxes(2,3)
            + raw.swapaxes(0,1).swapaxes(2,3))


def equation22_gaugeless(c: np.ndarray, yukawa: np.ndarray,
                          quartic: np.ndarray) -> dict[str,np.ndarray]:
    """Eight terms of the 2026 independent published formula, grouped as six.

    Inputs: full complex separately pair-symmetric C[i,j,a,b], symmetric
    complex y[i,j,a], fully S4-symmetric real lambda[a,b,c,d].
    Returns 16*pi^2 dC/d(ln mu), independently for each source channel.
    The output only covers the g=0, other-dim5=0 limit.
    """
    c=np.asarray(c,dtype=np.complex128)
    y=np.asarray(yukawa,dtype=np.complex128)
    lam=np.asarray(quartic,dtype=np.float64)
    if c.ndim!=4 or c.shape[0]!=c.shape[1] or c.shape[2]!=c.shape[3]:
        raise ValueError('Expected C[i,j,a,b] with equal pair dimensions')
    nf, _, ns, _=c.shape
    if y.shape!=(nf,nf,ns) or lam.shape!=(ns,)*4:
        raise ValueError('Yukawa or quartic tensor dimension mismatch')
    if not np.isfinite(c).all() or not np.isfinite(y).all() or not np.isfinite(lam).all():
        raise ValueError('Nonfinite reference input')
    if not np.allclose(c,c.swapaxes(0,1),atol=1e-13,rtol=1e-12) or not np.allclose(c,c.swapaxes(2,3),atol=1e-13,rtol=1e-12):
        raise ValueError('Wilson must have separate fermion/scalar exchange symmetries')
    if not np.allclose(y,y.swapaxes(0,1),atol=1e-13,rtol=1e-12):
        raise ValueError('Yukawa must be fermion symmetric')
    if any(not np.allclose(lam,lam.transpose(p),atol=1e-13,rtol=1e-12)
           for p in permutations(range(4))):
        raise ValueError('Scalar quartic must be fully S4 symmetric')

    raw={label:np.zeros_like(c) for label in CHANNELS}
    for a in range(ns):
        Ya=y[:,:,a]
        for b in range(ns):
            Yb=y[:,:,b]
            Cab=c[:,:,a,b]
            Cab_dag=Cab.conj().T
            # lambda term appears ONCE under the sum over the pair permutations,
            # with no sum over the dummy Yukawa scalar index d.
            raw['scalar_pair'][:,:,a,b] = .25 * np.einsum(
                'de,ijde->ij',lam[a,b],c,optimize=True)
            for d in range(ns):
                Yd=y[:,:,d]
                Yd_dag=Yd.conj().T
                Cad=c[:,:,a,d]
                Cbd=c[:,:,b,d]
                raw['scalar_anomalous_dimension'][:,:,a,b] += (
                    .25*Cbd*np.trace(Ya@Yd_dag+Yd@Ya.conj().T))
                raw['yukawa_wavefunction'][:,:,a,b] += (
                    .25*np.trace(Cab@Yd_dag)*Yd)
                raw['fermion_anomalous_dimension'][:,:,a,b] += (
                    .25*Cab@Yd_dag@Yd)
                raw['mixed_yukawa_gauge'][:,:,a,b] += (
                    Cad@Yd_dag@Yb + 2*Cad@Yb.conj().T@Yd)
                raw['conjugate_coefficient_yukawa'][:,:,a,b] += (
                    .25*np.trace(Cab_dag@Yd)*Yd
                    +.5*Yd@Cab_dag@Yd)
    return {name:symmetrize_permutation_sum(value)
            for name,value in raw.items()}


def sum_reference(channels: Mapping[str,np.ndarray]) -> np.ndarray:
    if set(channels)!=set(CHANNELS):
        raise ValueError('Expected exactly the six non-crossed reference channels')
    return sum((channels[key] for key in CHANNELS), np.zeros_like(channels[CHANNELS[0]]))


def equation22_gauge(c: np.ndarray, gauge: tuple) -> np.ndarray:
    """Five gauge self-mixing terms with all four external permutations.

    The tensor has the same axis conventions as equation22_gaugeless.
    Each gauge factor supplies (g, ((t_A, theta_A), ...)), with Hermitian
    generators and theta_A antisymmetric in the real scalar basis.
    """
    c = np.asarray(c, dtype=np.complex128)
    if c.ndim != 4 or c.shape[0] != c.shape[1] or c.shape[2] != c.shape[3]:
        raise ValueError('Expected C[i,j,a,b] with equal pair dimensions')
    nf, _, ns, _ = c.shape
    raw = np.zeros_like(c)
    for g, generators in gauge:
        for fermion, scalar in generators:
            t, theta = np.asarray(fermion), np.asarray(scalar)
            if t.shape != (nf, nf) or theta.shape != (ns, ns):
                raise ValueError('Generator dimensions disagree with Wilson tensor')
            contract = np.einsum
            raw += g*g*(
                0.5*contract('ac,bd,ijcd->ijab', theta, theta, c, optimize=True)
                - contract('bd,ijad->ijab', theta @ theta, c, optimize=True)
                - 2*contract('bc,ilac,lj->ijab', theta, c, t, optimize=True)
                + 0.5*contract('ikab,kj->ijab', c, t @ t, optimize=True)
                + 2*contract('ki,klab,lj->ijab', t, c, t, optimize=True)
            )
    return symmetrize_permutation_sum(raw)

# GeneralEFT1OneLoopTopologyAudit reference
VERTICES = {
    'C': ('psi', 'psi', 'phi', 'phi'),
    'Cstar': ('psidag', 'psidag', 'phi', 'phi'),
    'y': ('psi', 'psi', 'phi'),
    'ystar': ('psidag', 'psidag', 'phi'),
}
TARGET_EXTERNAL = Counter({'psi': 2, 'phi': 2})


@dataclass(frozen=True)
class Diagram:
    """One representative contraction; field-identical permutations count separately."""
    species: tuple[str, str, str]
    edges: tuple[tuple[int, int, str], ...]
    external: tuple[tuple[str, ...], ...]
    one_particle_irreducible: bool

    @property
    def external_pattern(self) -> str:
        return '|'.join(f'{self.species[i]}:{",".join(self.external[i]) or "none"}'
                        for i in range(3))

    @property
    def edge_pattern(self) -> str:
        return ','.join(f'{self.species[a]}-{self.species[b]}:{kind}'
                        for a, b, kind in self.edges)


def _connected(edges: Iterable[tuple[int, int, str]]) -> bool:
    visited = {0}
    edges = tuple(edges)
    active = True
    while active:
        active = False
        for u, v, _ in edges:
            if u in visited and v not in visited:
                visited.add(v)
                active = True
            if v in visited and u not in visited:
                visited.add(u)
                active = True
    return len(visited) == 3


def enumerate_three_vertex_diagrams(species: tuple[str, str, str]) -> tuple[Diagram, ...]:
    """Enumerate all chirality-compatible, 1-loop 4-point contractions.

    The three vertices are labelled: a Wilson insertion and two Yukawas.
    No self-contractions are allowed (massless tadpole graphs excluded).
    Distinct identical-field slots are counted, so multiplicities are not
    physical symmetry factors; use topology/external signatures only.
    """
    if len(species) != 3 or species[0] not in ('C', 'Cstar') or any(
            name not in ('y','ystar') for name in species[1:]):
        raise ValueError('Expected (C or Cstar, y or ystar, y or ystar)')
    slots = tuple((i, field, k) for i, name in enumerate(species)
                  for k, field in enumerate(VERTICES[name]))
    by_kind = {field: [slot for slot in slots if slot[1] == field]
               for field in ('psi','psidag','phi')}
    total = Counter(field for _, field, _ in slots)
    nferm = total['psi']-TARGET_EXTERNAL['psi']
    nscal = total['phi']-TARGET_EXTERNAL['phi']
    if nferm < 0 or nferm != total['psidag'] or nscal < 0 or nscal % 2:
        return ()
    nscal //= 2
    if nferm + nscal != 3:  # exactly one loop: E=3, V=3
        return ()

    results = []
    for left in combinations(by_kind['psi'], nferm):
        for right in permutations(by_kind['psidag'], nferm):
            ferm_pairs = tuple(zip(left,right))
            if any(a[0] == b[0] for a,b in ferm_pairs):
                continue
            for scalar_set in combinations(by_kind['phi'], 2*nscal):
                for scalar_pairs in _perfect_scalar_matchings(scalar_set):
                    if any(a[0] == b[0] for a,b in scalar_pairs):
                        continue
                    all_pairs = ferm_pairs + scalar_pairs
                    used = set(h for pair in all_pairs for h in pair)
                    external = tuple(tuple(sorted(slot[1] for slot in slots
                                                  if slot[0] == idx and slot not in used))
                                     for idx in range(3))
                    out = Counter(field for group in external for field in group)
                    if out != TARGET_EXTERNAL:
                        continue
                    edges = tuple(sorted((min(a[0],b[0]), max(a[0],b[0]),
                                          'fermion' if a[1]!='phi' else 'scalar')
                                         for a,b in all_pairs))
                    if not _connected(edges):
                        continue
                    one_pi = all(_connected(edges[:k]+edges[k+1:])
                                 for k in range(len(edges)))
                    results.append(Diagram(species,edges,external,one_pi))
    # Keep only genuinely distinct labelled Wick contractions, not repeated
    # scalar-pair orderings; output topology counts need not be weighted.
    return tuple(results)


def _perfect_scalar_matchings(slots):
    slots = tuple(slots)
    if not slots:
        yield ()
        return
    first, *tail = slots
    for i, second in enumerate(tail):
        remainder = tail[:i]+tail[i+1:]
        for rest in _perfect_scalar_matchings(remainder):
            yield ((first, second),) + rest


def classify() -> dict:
    """Classify distinct external/edge patterns, not symmetry factors."""
    sectors = {}
    for species in (('C','y','y'), ('Cstar','y','y'), ('C','y','ystar')):
        diagrams = enumerate_three_vertex_diagrams(species)
        tag = '_'.join(species)
        patterns = defaultdict(lambda: {'wick_contractions':0, '1PI':None})
        for diagram in diagrams:
            key = (diagram.external_pattern,diagram.edge_pattern)
            patterns[key]['wick_contractions'] += 1
            patterns[key]['1PI'] = diagram.one_particle_irreducible
        sectors[tag] = {
            'species': species,
            'number_of_wick_contractions': len(diagrams),
            'number_1pi_wick_contractions': sum(d.one_particle_irreducible for d in diagrams),
            'patterns': [
                {'external':key[0],'edges':key[1],
                 'is_1PI':value['1PI'], 'wick_contractions':value['wick_contractions']}
                for key,value in sorted(patterns.items())
            ],
        }
    cross = sectors['Cstar_y_y']
    crossed = [p for p in cross['patterns'] if 'Cstar:phi|' in p['external']]
    noncrossed = [p for p in cross['patterns'] if 'Cstar:phi,phi|' in p['external']]
    if not crossed or any(p['is_1PI'] for p in crossed):
        raise RuntimeError('1PR crossed-topology assertion failed')
    if not noncrossed or not any(p['is_1PI'] for p in noncrossed):
        raise RuntimeError('1PI non-crossed-topology assertion failed')
    if sectors['C_y_y']['number_of_wick_contractions']:
        raise RuntimeError('Chiral <psi psi> obstruction failed')
    if not sectors['C_y_ystar']['number_1pi_wick_contractions']:
        raise RuntimeError('Expected mixed-Yukawa 1PI control')
    return {
        'format': 't3-batch34-one-loop-weyl-graph-audit-v1',
        'status': '1PI_TOPOLOGY_FAVOURS_SIX_TERM_REFERENCE_UNVERIFIED_FULL_RGE',
        'assumptions': ['massless Weyl/real scalar propagators',
                        'exactly one C/Cstar insertion and two Yukawa vertices',
                        'external psi psi phi phi',
                        'one loop, connected; self-tadpoles excluded'],
        'sectors': sectors,
        'crossed_external_scalar_attachment_only_1PR': True,
        'noncrossed_Cstar_y_y_has_1PI_triangle': True,
        'unstarred_C_y_y_chirality_forbids_diagram': True,
        'is_complete_counterterm_derivation': False,
        'is_physical_Aminus4_certification': False,
        'caveat': ('Topology alone cannot exclude on-shell/EOM-induced mixing or ' 
                   'settle the September 2026 version-of-record equation.'),
    }

# Independent one-loop equation and operator-closure projections
import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from collections import Counter
from dataclasses import replace
import json
from pathlib import Path
import sys
import time
from typing import Callable
from typing import Mapping
import sympy as sp
import re

# T3BOperatorClosure reference
Key = tuple[int, int, int, int]

def canonical(key: Key) -> Key:
    i, j, a, b = key
    return (min(i,j), max(i,j), min(a,b), max(a,b))


def reduced(expr: sp.Expr) -> sp.Expr:
    """Zero testing uses the same exact SymPy simplification as master RGE."""
    return sp.simplify(expr)


def canonical_values(tensor: Mapping[Key, sp.Expr]) -> dict[Key, sp.Expr]:
    """Require tensor consistency under independent fermion/scalar swaps."""
    unique: dict[Key, sp.Expr] = {}
    for raw_key, value in tensor.items():
        key = canonical(tuple(map(int, raw_key)))
        value = reduced(sp.sympify(value))
        if key in unique and reduced(unique[key] - value) != 0:
            raise ValueError(f"Inconsistent tensor symmetry at {key}")
        unique[key] = value
    return {key: value for key, value in unique.items() if value != 0}


def project_onto_two_templates(
    beta: Mapping[Key, sp.Expr],
    templates: Mapping[str, Mapping[Key, sp.Expr]],
    components: list[Key],
) -> tuple[dict[str, sp.Expr], dict[Key, sp.Expr]]:
    """Project by disjoint LLSS/LLHH pivot entries; retain *all* residuals.

    This is an algebraic-coordinate projection: nonzero residual => not closed.
    A nonzero coefficient alone is not a physical projection when residuals
    remain; the full operator basis must then be determined.
    """
    keys = [canonical(k) for k in components]
    if len(set(keys)) != len(keys):
        raise ValueError("components must have unique canonical entries")
    clean = {name: canonical_values(t) for name, t in templates.items()}
    if set(clean) != {"C12", "C5"}:
        raise ValueError("Expected exactly C12 and C5 template tensors")
    if set(clean["C12"]) & set(clean["C5"]):
        raise ValueError("LLSS and LLHH templates must have disjoint supports")
    for name, t in clean.items():
        if not t:
            raise ValueError(f"Empty {name} template")
        if not set(t).issubset(keys):
            raise ValueError(f"{name} support is not in the scanned component set")
    normalized_beta = canonical_values(beta)
    if not set(normalized_beta).issubset(keys):
        raise ValueError("Beta contains entries outside scanned components")

    factors = {}
    for name in ("C12", "C5"):
        pivot = next(key for key in keys if key in clean[name])
        factors[name] = reduced(normalized_beta.get(pivot, 0) / clean[name][pivot])

    residual = {}
    for key in keys:
        value = reduced(
            normalized_beta.get(key, 0)
            - factors["C12"] * clean["C12"].get(key, 0)
            - factors["C5"] * clean["C5"].get(key, 0)
        )
        if value != 0:
            residual[key] = value
    return factors, residual


def classify_operator(key: Key, context) -> str:
    """Classify the external fields; no invariant-operator claim is implied."""
    i, j, a, b = key
    fb = context.fermion_basis
    lepton = {fb.global_index("L", 1), fb.global_index("L", 2)}
    if i not in lepton or j not in lepton:
        return "has_eC_external"
    h = set(context.model.block("H").indices)
    if a in h and b in h:
        return "LL_HH"
    if a not in h and b not in h:
        return "LL_SS"
    return "LL_HS"


def evaluated_betas(context, coefficient: Mapping[Key, sp.Expr],
                    components: list[Key], *, report_every: int = 30,
                    label: str = "") -> dict[Key, sp.Expr]:
    """Evaluate the full existing production tensor beta (not a surrogate)."""
    from validation.rge.wilson.SourceResponse import complete_symmetric_entries
    from RGE.running.intermediate.tensors.SMTensorBasis import SparseWilsonLookup
    from RGE.running.intermediate.tensors.WilsonTensorRGE import calculate_complete_wilson_tensor_rge
    source = SparseWilsonLookup(complete_symmetric_entries(coefficient))
    scoped = replace(context, coefficient=source)
    betas: dict[Key, sp.Expr] = {}
    t0 = time.monotonic()
    for index, output in enumerate(components, start=1):
        result = calculate_complete_wilson_tensor_rge(
            model=scoped.model, inputs=scoped.inputs,
            output_component=output, coefficient=scoped.coefficient,
            simplify_each=False,
        )
        value = reduced(result["total"])
        if value != 0:
            betas[canonical(output)] = value
        if report_every and (index % report_every == 0 or index == len(components)):
            print(f"[{label}] {index}/{len(components)} components, "
                  f"{time.monotonic()-t0:.1f}s", file=sys.stderr, flush=True)
    return betas


def _text(expr, max_chars=1600):
    s = sp.sstr(sp.factor(expr))
    return s if len(s) <= max_chars else s[:max_chars] + "...[truncated]"


def _key(key: Key) -> str:
    return ",".join(map(str, key))


def residual_report(residual: Mapping[Key, sp.Expr], context, max_examples=16) -> dict:
    by_class = Counter(classify_operator(k, context) for k in residual)
    examples = []
    for k in sorted(residual)[:max_examples]:
        examples.append({"component": list(k),
                         "class": classify_operator(k, context),
                         "expression": _text(residual[k])})
    return {"component_count": len(residual),
            "component_counts_by_class": dict(sorted(by_class.items())),
            "examples": examples,
            "examples_truncated": len(residual) > max_examples}


def run_closure(context, *, scope: str = "llec", feedback: bool = False,
                max_examples: int = 16, report_every: int = 30) -> dict:
    """Check full psi2phi2 two-template closure, optionally 2nd-order return.

    ``ll`` is a faster explicitly PARTIAL scan; ``llec`` tests all one-gen
    external fermion pairs used by the repo's scalar-only closure framework.
    Feedback evaluates beta(residual) on LLSS and LLHH candidate components;
    its output is a second-order diagnostic, not a complete resummation.
    """
    if scope not in {"ll", "llec"}:
        raise ValueError("scope must be 'll' or 'llec'")
    from validation.rge.wilson.SourceResponse import make_seeds
    from RGE.running.intermediate.WilsonRGEConstruction import closure_output_components
    c12, c5 = make_seeds(context)
    templates = {"C12": c12, "C5": c5}
    components = closure_output_components(context)
    if scope == "ll":
        components = [k for k in components
                      if classify_operator(k, context) != "has_eC_external"]
    keys = [canonical(k) for k in components]
    retained = [k for k in keys if classify_operator(k, context) in {"LL_HH", "LL_SS"}]

    results = {}
    for name, tensor in templates.items():
        betas = evaluated_betas(context, tensor, components,
                               label=f"beta({name})", report_every=report_every)
        factors, residual = project_onto_two_templates(betas, templates, components)
        entry = {
            "nonzero_beta_components": len(betas),
            "pivot_coefficients": {k: _text(v) for k, v in factors.items()},
            "residual": residual_report(residual, context, max_examples),
            "closed_in_scanned_sector": len(residual) == 0,
        }
        if feedback:
            # Only residuals outside the putative two-template span are used;
            # the retained pieces are deliberately NOT inserted again.
            if residual:
                second_betas = evaluated_betas(
                    context, residual, retained,
                    label=f"beta(residual({name}))",
                    report_every=report_every,
                )
                pivot, second_residual = project_onto_two_templates(
                    second_betas, templates, retained
                )
                entry["second_step_return"] = {
                    "description": "One further master-RGE action on unretained tensor; "
                                   "pivot is not a physical mixing coefficient unless its own residual vanishes",
                    "projected_pivot_coefficients": {k: _text(v) for k, v in pivot.items()},
                    "residual": residual_report(second_residual, context, max_examples),
                    "nonzero_beta_components_in_LLSS_LLHH": len(second_betas),
                    "nonzero_return_to_retained_support": any(
                        reduced(second_betas.get(k, 0)) != 0
                        for k in set(templates["C12"]) | set(templates["C5"])
                    ),
                }
            else:
                entry["second_step_return"] = {
                    "description": "First-step residual zero; no outside-sector feedback at second step",
                    "nonzero_return_to_retained_support": False,
                }
        results[name] = entry

    closed = all(x["closed_in_scanned_sector"] for x in results.values())
    status = "TwoTemplateClosedInScannedSector" if closed else "AdditionalTensorComponentsGenerated"
    return {
        "status": status,
        "scope": scope,
        "scope_complete_one_generation_L_eC_psi2phi2": scope == "llec",
        "full_three_generation_closure_verified": False,
        "other_EFT_operator_classes_checked": False,
        "one_loop_tensor_subspace_closed": closed if scope == "llec" else None,
        "scan_component_count": len(components),
        "templates": {name: len(canonical_values(t)) for name,t in templates.items()},
        "feedback_requested": feedback,
        "results": results,
        "interpretation": (
            "The retained two-template span fails under the tested one-loop tensor map; "
            "a two-operator-only evolution needs an extended basis or justified truncation."
            if not closed else
            "No extra components in the scanned psi2phi2 tensor sector at one loop. "
            "This is NOT proof of complete EFT or 3-generation closure."
        ),
    }


def t3b_operator_closure_main() -> None:
    parser = argparse.ArgumentParser(description='T3-B one-generation operator-subspace closure via the production master RGE.\n\nThis is an exact symbolic test **within** the psi^2 phi^2 real-tensor sector\nimplemented by RGE.running.intermediate.tensors.WilsonTensorRGE, not a proof of all EFT operators\nor of 3-generation closure.\n\nStart from independently matched LLSS and embedded LLHH Weinberg tensors,\nevolve their one-loop beta tensors, and test whether either result belongs to\nthe two-template span. Optional --feedback computes a further beta application\nto the *unretained* residual and tests return to LLSS/LLHH support.\n\nNo production code or numerical benchmarks are changed.\n')
    parser.add_argument("--data-dir", type=Path, required=True,
                        help="Directory containing eft1_after_F_*_seed.json and eft1_rgbeta_rge.json")
    parser.add_argument("--scope", choices=("ll", "llec"), default="llec")
    parser.add_argument("--feedback", action="store_true",
                        help="Also apply the master beta to generated residuals in LLSS/LLHH (slower)")
    parser.add_argument("--output", type=Path, default=Path("output/t3b_operator_closure.json"))
    parser.add_argument("--max-examples", type=int, default=16)
    parser.add_argument("--report-every", type=int, default=30)
    args = parser.parse_args()
    if args.max_examples < 0 or args.report_every < 0:
        parser.error("--max-examples and --report-every must be nonnegative")
    d = args.data_dir
    from RGE.running.intermediate.WilsonRGEConstruction import build_scalar_only_rge_context
    context = build_scalar_only_rge_context(
        d / "eft1_after_F_wilson_seed.json",
        d / "eft1_after_F_scalar_quartic_seed.json",
        d / "eft1_rgbeta_rge.json",
    )
    result = run_closure(
        context, scope=args.scope, feedback=args.feedback,
        max_examples=args.max_examples, report_every=args.report_every,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    summary = {
        "status": result["status"],
        "scope": result["scope"],
        "scanned_components": result["scan_component_count"],
        "operator_closure_verified": result["one_loop_tensor_subspace_closed"],
        "feedback_requested": args.feedback,
        "sources": {
            name: {"additional_components": entry["residual"]["component_count"],
                   "classes": entry["residual"]["component_counts_by_class"],
                   "second_step_return": entry.get("second_step_return", {}).get(
                       "nonzero_return_to_retained_support")}
            for name, entry in result["results"].items()
        },
        "full_output": str(args.output),
    }
    print(json.dumps(summary, indent=2))

# ValidateIntermediateWilsonCouplings reference
NUMERIC_SYMBOLS = {
    'gY','g2','g3','yu','yd','ye','lambdaH',
    'lambdaS1','lambdaS2','lambdaH1','lambdaH2','lambda12','lambdaT3',
    'lambdaH1Adj','lambdaH2Adj','lambdaS1Adj','lambdaS2Adj',
    'lambda12Adj','lambda12Cross',
    'lambdaHHdagS2S2','lambdaHHdagS1barS1bar',
    'lambdaS1bar2S2bar2','lambdaS1barS2S2bar2',
    'lambdaS1S1bar2S2bar','lambdaHHdagS1barS2barCross',
}

def symbols_in_matrix(validation):
    names=set()
    for expr in validation['anomalous_dimension_matrix'].values():
        names.update(s.name for s in sp.sympify(expr,locals={'conjugate':sp.conjugate}).free_symbols)
    return sorted(names)

def collect_quartic_coupling_terms(seed):
    result={}
    for term in seed.get('ScalarQuarticTerms', []):
        raw=term.get('TermInputForm','')
        for name in re.findall(r'Coupling\[([^,\]]+),',raw):
            result.setdefault(name,[]).append({'name':term.get('Name'), 'term':raw})
    return result

def validate(validation,quartic_seed,rgbeta):
    symbolic=symbols_in_matrix(validation)
    couplings=collect_quartic_coupling_terms(quartic_seed)
    available=set(rgbeta.get('report_betas',{}))
    if not available:
        raise ValueError('RGBeta payload has no report_betas')
    # This alias is intentionally checked for evidence rather than asserted.
    lambda_terms=couplings.get('λ',[])
    lambda_h_report='lambdaH' in available
    verified_higgs_alias=bool(lambda_terms and lambda_h_report and all(
        ('Field[H,' in t['term'] or 'Field[h,' in t['term'] or
         'Field[Phi,' in t['term']) for t in lambda_terms))
    # The raw seed may use other Higgs field names: fail closed rather than guess.
    mapping={'λ':'lambdaH'} if verified_higgs_alias else {}
    unknown=[x for x in symbolic if x not in NUMERIC_SYMBOLS and x not in mapping]
    possible_missing=[x for x in symbolic if x in NUMERIC_SYMBOLS and x not in available and x not in {'gY','g2','g3','yu','yd','ye'}]
    return {
        'status': ('CandidateMappingNeedsNormalizationCheck' if mapping and not unknown and not possible_missing else ('ReadyForNumericalEvaluator' if not unknown and not possible_missing else 'NeedsMappingReview')),
        'symbolic_symbols':symbolic,
        'quartic_seed_names':sorted(couplings),
        'rgbeta_report_beta_names':sorted(available),
        'candidate_mapping':mapping,
        'lambda_source_term_count':len(lambda_terms),
        'lambda_source_terms':lambda_terms[:4],
        'unknown_symbol_names':unknown,
        'missing_scalar_running_keys':possible_missing,
        'notes':[
            'The lambda alias requires confirmation of identical potential normalization, not merely field labels.',
            'Other quartic invariant names require an explicit mapping to RGBeta state variables.',
            'Three-generation Yukawa traces must be used when integrating full-flavor Wilson tensors.',
        ]
    }

def validate_intermediate_wilson_couplings_main():
    p=argparse.ArgumentParser(description='Audit symbolic Wilson-beta couplings against numerical intermediate-EFT names.\n\nRequires the actual exported Matchete quartic seed and RGBeta payload.\nDoes not change the physics pipeline. ``λ -> lambdaH`` is allowed only after\nchecking the exported scalar-quartic term and the numerical state convention.\n')
    p.add_argument('--validation',type=Path,required=True)
    p.add_argument('--quartic-seed',type=Path,required=True)
    p.add_argument('--rgbeta',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    j=validate(*[json.loads(path.read_text(encoding='utf8')) for path in (a.validation,a.quartic_seed,a.rgbeta)])
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(j,indent=2,ensure_ascii=False),encoding='utf8')
    print(json.dumps({k:v for k,v in j.items() if k not in ('lambda_source_terms','rgbeta_report_beta_names','quartic_seed_names')},indent=2,ensure_ascii=False))
    return 0 if j['status']=='ReadyForNumericalEvaluator' else 2


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('T3BOperatorClosure', 'ValidateIntermediateWilsonCouplings')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.one_loop_reference <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'T3BOperatorClosure':
        t3b_operator_closure_main()
    elif check == 'ValidateIntermediateWilsonCouplings':
        raise SystemExit(validate_intermediate_wilson_couplings_main())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
