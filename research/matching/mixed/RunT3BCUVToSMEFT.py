"""Run the joined UV-to-SMEFT benchmark for the six B and C models."""

from __future__ import annotations


from dataclasses import replace
from pathlib import Path

import numpy as np

from Numerical.running import evaluate_inputform_expression, state_environment
from Numerical.matching.mass_basis.ScalarMassBasis import analytic_mass_squared
from research.parallel_t3.background.general_batch1_api import decode_native, encode_native
from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
from research.parallel_t3.wilson.source_audited_all16 import source_invariant_units
from research.running.BCScalarEFTBackground import beta
from validation.matching.CheckT3All16SignedBaselinePortal import TOL, archived_data_dir, insist, quartic_tensor, read_json, relative, sha
from validation.matching.CheckT3BCMajoranaScalarKineticBasis import trace_gram
from research.matching.aminus4.RunT3A4UVToSMEFT import SOURCE_TOL, checked_beta_pair, parse_args, solve_uv_probe
from research.orchestration.benchmarks.RunT3ADNeutralUVToSMEFT import complex_quartic_direction, run_batch
from research.running.workflows.RunT3All16CoupledLLSS import SM_NAMES
from research.orchestration.benchmarks.RunT3All16GeneralEndToEnd import (
    BC_REUSE_DIR, GENERAL_DIR, NATIVE_BASIS, assemble_native_endpoint, evolve_matched,
    four_yukawa_boundary, source_for_model,
)
from research.orchestration.benchmarks.RunT3All16GeneralFixedOrder import TENSORS, action_tensor, field_maps
from research.orchestration.benchmarks.RunT3All16GeneralUV import MANIFEST, ROOT, endpoint_mass_basis, probe_state
from research.matching.T3FermionScalarThreshold import MAJORANA, NATIVE_BC, cubic_blocks, mass_basis
from research.rge.T3UVComponentQuartics import UVQuarticFlow, heavy_quartic_numerator

MODELS = ("B_-3", "B_-1", "B_+1", "C_-3", "C_-1", "C_+1")
BETA_ROOT = Path("output/parallel_t3/bc_rgbeta_component_refresh")
BILINEAR = "muT3GeneralS1S2"
EPSILON = np.array([[0., 1.], [-1., 0.]])


def native_quartic_map(model, fields, units, extra):
    path = archived_data_dir(model)/"eft1_after_F_scalar_quartic_seed.json"
    seed = read_json(path)
    rows = [row for row in seed["ScalarQuarticTerms"] if "Coupling[lambdaT3," in row["TermInputForm"]]
    insist(len(rows) == 2, f"{model}: expected both signed portal orientations")
    groups = {
        "lambdaT3": (["lambdaT3"], ["lambdaT3"],
                     [quartic_tensor(seed, rows, 2, 2, "lambdaT3", value) for value in (1., 1j)])
    }
    records = read_json(TENSORS)["models"][model]["tensors"]
    for code in dict.fromkeys(extra.values()):
        names = [name for name, sector in extra.items() if sector == code]
        native = [r for r in records if r["symbol"].rsplit("I", 1)[0] == "lambdaT3ExtraQ"+code]
        insist(len(native) == len(names), f"{model}: native quartic count changed in {code}")
        groups[code] = (names, [row["symbol"] for row in native],
                        [action_tensor(row, fields, value)[0] for row in native for value in (1., 1j)])
    maps = {}
    for code, (names, symbols, native) in groups.items():
        target = np.column_stack([part.ravel() for name in names for part in (units[name].real, -units[name].imag)])
        basis = np.column_stack([part.ravel() for part in native])
        conversion, _, rank, _ = np.linalg.lstsq(basis, target, rcond=None)
        error = relative(basis@conversion, target)
        insist(rank == len(native) and error < TOL, f"{model}: signed scalar map failed in {code}: {error:.3e}")
        maps[code] = {"native_symbols": symbols, "RGBeta_symbols": names,
                      "RGBeta_to_Matchete": conversion.tolist(), "residual": error}
    maps["lambdaT3"]["native_seed_sha256"] = sha(path)
    return maps


def component_potential(model):
    fields = field_maps(model)
    h, s1, s2 = (fields[name] for name in ("H", "S1", "S2"))
    h1, h2 = h.conj().T@s1, h.conj().T@s2
    b1, b2 = h.conj().T@EPSILON@s1.conj(), h.conj().T@EPSILON@s2.conj()
    mix = s1.conj().T@EPSILON@s2.conj()
    units = source_invariant_units(model)
    units["lambdaT3"] = 2*units["lambdaT3"]
    if model in MAJORANA:
        pairs = {
            "lambdaHHdagS2S2": ("020020", h2, h2),
            "lambdaHHdagS1barS1bar": ("020200", b1, b1),
            "lambdaS1bar2S2bar2": ("000202", mix, mix),
            "lambdaS1barS2S2bar2": ("000112", mix, s2.conj().T@s2),
            "lambdaS1S1bar2S2bar": ("001201", mix, s1.conj().T@s1),
            "lambdaHHdagS1barS2barCross": ("110101", h1.conj(), b2),
            "lambdaT3GeneralQ110101I1": ("110101", h2.conj(), b1),
        }
    elif model.endswith("_-3"):
        pairs = {"lambdaT3GeneralQ020002I1": ("020002", b2, b2)}
    else:
        pairs = {"lambdaT3GeneralQ022000I1": ("022000", h1, h1)}
    units.update({name: complex_quartic_direction(a, b) for name, (_, a, b) in pairs.items()})

    def mass(values, mh2):
        diagonal = np.diag([mh2]*4 + [np.real(values["mS1Sq"])]*4 + [np.real(values["mS2Sq"])]*4)
        return diagonal + 2*(values.get(BILINEAR, 0.)*(mix+mix.T)).real

    def quartic(values):
        return sum((values[name]*column).real for name, column in units.items())

    # The RGBeta weak Yukawa tensor has norm sqrt(2) for the singlet
    # and sqrt(3) for the triplet. The real/imaginary scalar map is isometric.
    raw, _ = cubic_blocks(ROOT, model, dict.fromkeys(("y1", "y2"), np.eye(3)))
    group_norm = np.sqrt(2 if model.startswith("B") else 3)
    factors = {name: np.linalg.norm(block[:2, 0])/group_norm
               for name, block in zip(("y1", "y2"), raw, strict=True)}
    maps = native_quartic_map(model, fields, units, {name: group[0] for name, group in pairs.items()})
    return mass, quartic, set(units), factors, None, maps


class UVScalarFlow:
    def __init__(self, model, potential):
        self.model = model
        self.mass, self.quartic, self.names, self.factors, _, _ = potential
        self.qflow = UVQuarticFlow(model, potential)
        self.fermion_mass_factor = 2. if model in MAJORANA else 1.
        self.mass_names = ("mS1Sq", "mS2Sq") + ((BILINEAR,) if model in MAJORANA else ())
        self.mass_directions = [(name, phase) for name in self.mass_names
                                for phase in ((1., 1j) if name == BILINEAR else (1.,))]
        zero = dict.fromkeys(self.mass_names, 0.)
        self.mass_columns = np.column_stack([self.mass({**zero, name: phase}, 0.)[4:, 4:].ravel()
                                            for name, phase in self.mass_directions])
        self.mass_projector = np.linalg.pinv(self.mass_columns)

    def heavy_basis(self, state):
        frame = endpoint_mass_basis(state, None)
        y = {name: decode_native(value) for name, value in
             frame["RGBeta_Yukawas_rotated_to_heavy_mass_basis"].items()}
        return frame, y, self.fermion_mass_factor*np.asarray(frame["masses_GeV"])

    def numerators(self, values, mh2, y, masses):
        sm = {name: values[name] for name in SM_NAMES}
        m, q = self.mass(values, mh2), self.quartic(values)
        _, dm, dq = beta(sm, m, q, self.qflow.gauge)
        block = self.qflow.heavy_vertex(y)
        z = trace_gram(block, np.ones_like(masses))
        zm = trace_gram(block, masses*masses)
        uv_mass = dm.copy()
        light = m[4:, 4:]
        uv_mass[4:, 4:] += z @ light + light @ z - 4*zm
        legs, box = heavy_quartic_numerator(block, sm["ye"], q)
        return m, q, dm, dq, uv_mass, dq+legs+box

    def project_mass(self, matrix):
        coefficients = self.mass_projector @ matrix[4:, 4:].ravel()
        result = dict.fromkeys(self.mass_names, 0.)
        for (name, phase), value in zip(self.mass_directions, coefficients, strict=True):
            result[name] += phase*value
        error = relative(matrix, self.mass(result, matrix[0, 0]))
        insist(error < TOL, f"{self.model}: mass beta left the invariant basis: {error:.3e}")
        return result, error

    def __call__(self, state, mh2):
        _, y, masses = self.heavy_basis(state)
        *_, dm, dq = self.numerators(state_environment(state), mh2, y, masses)
        return dm[0, 0], {**self.project_mass(dm)[0], **self.qflow.project(dq)[0]}


def mass_pole_check(original_block, original_mass, positive_block, masses):
    """Compare the massive pole to the quadratic term of Tr[(W†W)^2]."""
    nl, nh, dim = original_block.shape
    scale = max(masses)
    bare = np.zeros((nl+nh, nl+nh), complex)
    bare[nl:, nl:] = original_mass/scale
    mass_squared = bare.conj().T @ bare
    weighted_gram = trace_gram(positive_block, (masses/scale)**2)
    analytic, from_trace = [], []
    # Include mixed real rays to probe the Majorana off-diagonal sector.
    axes = np.eye(dim)
    directions = [*axes, axes[0]+axes[4], axes[0]+axes[5]]
    for ray in directions:
        vertex = original_block @ ray
        spurion = np.zeros_like(bare)
        spurion[:nl, nl:] = vertex
        spurion[nl:, :nl] = vertex.T
        linear = bare.conj().T @ spurion + spurion.conj().T @ bare
        quadratic = spurion.conj().T @ spurion
        coefficient = np.trace(linear@linear + 2*mass_squared@quadratic).real
        from_trace.append(-2*coefficient)
        analytic.append(-4*ray @ weighted_gram @ ray)
    return relative(np.asarray(analytic), np.asarray(from_trace))


def endpoint(flow, state, mh2, uv, eft1):
    model = flow.model
    values = state_environment(state)
    sm = {name: values[name] for name in SM_NAMES}
    insist(set(eft1) == flow.names | set(SM_NAMES) | set(flow.mass_names), f"{model}: EFT1 beta inventory changed")
    frame, y, masses = flow.heavy_basis(state)
    m, q, _, dq, um, uq = flow.numerators(values, mh2, y, masses)
    uv_mass, mass_projection = flow.project_mass(um)
    _, _, zero_h, _, zero_h_uv, _ = flow.numerators(values, 0., y, masses)

    def exported(source, names, at=values):
        return {name: evaluate_inputform_expression(source[name], at) for name in names}

    manifest = read_json(MANIFEST)
    light = m[4:, 4:]
    spectrum = analytic_mass_squared(manifest, model, state.mS1Sq, state.mS2Sq, values.get(BILINEAR, 0.))
    ward = scalar_gauge_ward_residuals(q, light, flow.qflow.gauge[0])
    vertices, _ = cubic_blocks(ROOT, model, {name: value/flow.factors[name] for name, value in y.items()})
    block, original_block, original_mass = mass_basis(model, vertices, masses)
    template = flow.qflow.heavy_vertex(y)
    mass_export = flow.mass(exported(uv, flow.mass_names), zero_h_uv[0, 0])
    # With no scalar mixing, the diagonal UV mass poles directly test
    # the physical Majorana-mass convention and CG normalization.
    no_mixing = {**values, BILINEAR: 0.} if model in MAJORANA else values
    *_, um_unmixed, _ = flow.numerators(no_mixing, 0., y, masses)
    mass_unmixed = flow.mass(exported(uv, flow.mass_names, no_mixing), um_unmixed[0, 0])
    checks = {
        "scalar_mass_spectrum": relative(np.linalg.eigvalsh(light), spectrum),
        "scalar_mass_Ward_identity": ward["mass_commutator_relative"],
        "scalar_quartic_Ward_identity": ward["quartic_invariance_relative"],
        "EFT1_mass_numerators": relative(zero_h, flow.mass(exported(eft1, flow.mass_names), zero_h[0, 0])),
        "UV_unmixed_diagonal_mass_numerators": relative(np.diag(um_unmixed), np.diag(mass_unmixed)),
        "UV_mass_component_span": mass_projection,
        "UV_quartic_component_span": flow.qflow.project(uq)[1],
        "EFT1_quartic_component_span": flow.qflow.project(dq)[1],
        "heavy_mass_diagonalisation": frame["check_mass_diagonalisation"],
        "tree_flavour_contractions": frame["check_tree_flavour_contractions"],
        "massive_Yukawa_pole_vs_Weyl_trace": mass_pole_check(original_block, original_mass, block, masses),
        "heavy_Yukawa_component_Gram": relative(trace_gram(template, np.ones_like(masses)),
                                                 trace_gram(block, np.ones_like(masses))),
    }
    if model not in MAJORANA:
        checks["UV_mass_numerators"] = relative(zero_h_uv, mass_export)
    else:
        # Differentiating V twice wrt the scalar bilinear gives the two
        # crossed Higgs portals with opposite epsilon orderings.
        delta_mu = 2*mh2*(values["lambdaHHdagS1barS2barCross"]-values["lambdaT3GeneralQ110101I1"])
        feedback = mh2*np.einsum("abii->ab", q[:, :, :4, :4])
        coefficients = flow.mass_projector @ feedback[4:, 4:].ravel()
        projected_feedback = complex(coefficients[-2], coefficients[-1])
        checks["Higgs_mass_feedback_into_mixed_bilinear"] = float(
            abs(projected_feedback-delta_mu)/max(1., abs(delta_mu)))
    insist(max(checks.values()) < SOURCE_TOL, f"{model}: scalar component checks failed: {checks}")
    diagnostics = {
        "EFT1_quartics_vs_RGBeta": relative(dq, flow.quartic(exported(eft1, flow.names))),
        "UV_quartics_vs_RGBeta": relative(uq, flow.quartic(exported(uv, flow.names))),
        "UV_mass_vs_RGBeta_without_Higgs_mass": relative(zero_h_uv, mass_export),
    }
    if model in MAJORANA:
        diagnostics["component_mixed_mass_numerator_GeV2"] = encode_native(uv_mass[BILINEAR])
        diagnostics["mixed_mass_numerator_RGBeta_at_zero_bilinear_GeV2"] = encode_native(
            exported(uv, (BILINEAR,), no_mixing)[BILINEAR])
        diagnostics["mixed_mass_numerator_components_at_zero_bilinear_GeV2"] = encode_native(
            flow.project_mass(um_unmixed)[0][BILINEAR])
    return {
        "scalar_basis": NATIVE_BASIS, "fermion_basis": "PositiveDiagonal", "mu_F_GeV": state.mu_gev,
        "fermion_masses_GeV": masses.tolist(),
        "yukawas": encode_native({name: value/flow.factors[name] for name, value in y.items()}),
        "sm": encode_native(sm), "heavy_scalar_mass_squared_GeV2": light.tolist(),
        "higgs_mass_squared_GeV2": mh2, "quartic_tensor_symmetric_entries": q[flow.qflow.indices].tolist(),
    }, checks, diagnostics


def benchmark(model, args, potential):
    uv, eft1, source, path = checked_beta_pair(model, args.beta_root)
    flow = UVScalarFlow(model, potential)
    seed = probe_state(model, uv, source, args.uv_scale)
    # RGBeta registers {F,F} without the 1/2 of a physical Majorana mass.
    # Keep the starting physical mass equal to the Dirac benchmark masses.
    seed = replace(seed, MF=seed.MF/flow.fermion_mass_factor)
    initial, final, mh2, evolution = solve_uv_probe(seed, uv, args, scalar_rhs=flow)
    _, initial_checks, initial_diagnostics = endpoint(flow, initial, args.higgs_mass_squared_uv, uv["report_betas"], eft1)
    point, final_checks, final_diagnostics = endpoint(flow, final, mh2, uv["report_betas"], eft1)
    evolution["UV_checks"].update(UV_component_checks=initial_checks, muF_component_checks=final_checks)
    boundary, matching = assemble_native_endpoint(model, point)
    indexed = source_for_model(model, args.baseline_indexed_dir, GENERAL_DIR, (BC_REUSE_DIR,))
    four, native = four_yukawa_boundary(model, indexed, boundary)
    return {
        "status": "Passed", "input_endpoint": point, **evolve_matched(model, boundary, four, args.low_scale), **evolution,
        "fermion_mass_RGBeta_to_physical": flow.fermion_mass_factor,
        "Yukawa_RGBeta_to_Matchete_divisors": flow.factors,
        "UV_scalar_beta_source": "RealFieldComponents",
        "UV_beta_source": source, "EFT1_RGBeta_sha256": sha(path),
        "RGBeta_comparison": {"muUV": initial_diagnostics, "muF": final_diagnostics},
        "signed_native_quartic_maps": potential[-1], "quartic_and_gauge_matching": matching, "indexed_LLSS": native,
    }


def main():
    args = parse_args(__doc__, beta_root=BETA_ROOT, models=MODELS)
    sources = {"native_extra_quartics": sha(TENSORS), "scalar_mass_manifest": sha(MANIFEST)}
    sources.update({family+"_native_action": sha(ROOT/NATIVE_BC/f"{family}_-3_native_action.json")
                    for family in ("B", "C")})
    return run_batch(
        args, MODELS, component_potential, {}, sources,
        "B/C UV gauge, SM Yukawa and heavy-fermion/Yukawa running from RGBeta; component scalar UV and EFT1 running. "
        "Physical Majorana masses for B(-1) and C(-1). The strict C5 check uses the same-point leading-power UV result.",
        benchmark=benchmark,
    )


if __name__ == "__main__":
    raise SystemExit(main())
