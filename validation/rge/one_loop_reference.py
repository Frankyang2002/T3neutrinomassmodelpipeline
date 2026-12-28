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
