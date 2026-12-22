"""One-loop real-field quartic numerators for the T3 benchmarks."""

from __future__ import annotations

import numpy as np

from Numerical.State import spec_for
from Numerical.running import state_environment
from research.running.BCScalarEFTBackground import beta, gauge_tensors, symmetric_slots, three_pairings
from validation.matching.CheckT3All16SignedBaselinePortal import TOL, insist, relative
from validation.matching.CheckT3BCMajoranaScalarKineticBasis import trace_gram
from research.running.workflows.RunT3All16CoupledLLSS import SM_NAMES
from research.orchestration.benchmarks.RunT3All16GeneralUV import ROOT
from research.matching.mixed.RunT3BCMajoranaRenormalisableFermionMatch import charged_lepton_vertex, quartic_leg_shift
from research.matching.T3FermionScalarThreshold import MAJORANA, cubic_blocks


def heavy_quartic_numerator(block, ye, q):
    """Return the extra scalar anomalous-dimension and Weyl-box terms."""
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
        values = state_environment(state)
        sm = {name: values[name] for name in SM_NAMES}
        q = self.quartic(values)
        _, _, scalar = beta(sm, self.zero_mass, q, self.gauge)
        legs, box = heavy_quartic_numerator(self.heavy_vertex(values), sm["ye"], q)
        return self.project(scalar+legs+box)[0]
