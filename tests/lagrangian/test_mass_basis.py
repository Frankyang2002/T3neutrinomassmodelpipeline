"""Mass basis regression checks."""
from __future__ import annotations

import pytest
from tests.fixtures.artifacts import require_saved_artifacts

# T3 self bilinear mass basis

"""Self-bilinear exact mass basis and topology-normal propagator tests."""
import numpy as np
import pytest

from Numerical.matching.mass_basis.ScalarMassBasis import SelfBilinearMassBasis, invariant_metric, real_intertwiner, rotate_component_tensor, evaluate_tensor


@pytest.mark.parametrize('dim',[1,3])
def test_integer_isospin_real_intertwiner(dim):
    C=invariant_metric(dim);W=real_intertwiner(dim)
    assert np.allclose(W.conj().T@W,np.eye(dim))
    assert np.allclose(W.T@C@W,np.eye(dim))
    assert np.allclose(C@W.conjugate(),W)


@pytest.mark.parametrize('dim',[1,3])
@pytest.mark.parametrize('mu',[500+600j,-700+20j,0j])
def test_potential_and_hessian_spectra(dim,mu):
    basis=SelfBilinearMassBasis.build('S1',dim,2.3e6,mu)
    rng=np.random.default_rng(199+dim)
    for _ in range(3):
        real=rng.normal(size=dim)
        imag=rng.normal(size=dim)
        assert np.isclose(basis.potential_old(basis.fields(real,imag)),
                          basis.potential_mass_basis(real,imag),rtol=2e-13)
    assert np.allclose(np.sort(basis.eigen_masses_squared),
                       [2.3e6-2*abs(mu),2.3e6+2*abs(mu)])


@pytest.mark.parametrize('dim',[1,3])
@pytest.mark.parametrize('mu',[complex(70,18),complex(-60,200),0j])
def test_full_propagator_against_real_hessian_inverse(dim,mu):
    basis=SelfBilinearMassBasis.build('S2',dim,500,mu)
    C=invariant_metric(dim)
    B=2*mu.conjugate()*C
    H=np.block([[500*np.eye(dim)+B.real,-B.imag],
                [-B.imag,500*np.eye(dim)-B.real]])
    p2=31
    G=np.linalg.inv(p2*np.eye(2*dim)+H)
    xx=G[:dim,:dim];yy=G[dim:,dim:]
    xy=G[:dim,dim:];yx=G[dim:,:dim]
    normal_exact=.5*(xx+yy+1j*(yx-xy))
    abnormal_exact=.5*(xx-yy+1j*(yx+xy))
    gn,ga=basis.propagators(p2)
    assert np.allclose(gn,normal_exact,rtol=2e-13,atol=2e-17)
    assert np.allclose(ga,abnormal_exact,rtol=2e-13,atol=2e-17)
    assert np.allclose(gn,np.eye(dim)*np.trace(gn)/dim)
    assert (np.linalg.norm(ga)>0)==(mu!=0)


@pytest.mark.parametrize('dim',[1,3])
def test_tensor_transport_for_supplied_arbitrary_vertex(dim):
    rng=np.random.default_rng(dim+17)
    basis=SelfBilinearMassBasis.build('S1',dim,2000,150+32j)
    fields=('S1','S1dag','H','S1')
    t=rng.normal(size=(dim,dim,2,dim))+1j*rng.normal(size=(dim,dim,2,dim))
    rotated=rotate_component_tensor(t,fields,basis)
    assert len(rotated)==8
    for _ in range(5):
        R=rng.normal(size=dim);I=rng.normal(size=dim)
        H=rng.normal(size=2)+1j*rng.normal(size=2)
        S=basis.fields(R,I)
        original=evaluate_tensor(t,(S,S.conjugate(),H,S))
        vals={'S1_R':R,'S1_I':I,'H':H}
        moved=sum(evaluate_tensor(v,[vals[name] for name in names])
                  for names,v in rotated.items())
        assert np.allclose(original,moved,rtol=3e-12,atol=1e-10)


def test_excludes_tachyonic_mass_and_unsupported_dimensions():
    assert SelfBilinearMassBasis.build('S1',1,10,6).tachyonic
    with pytest.raises(ValueError):real_intertwiner(2)
    with pytest.raises(ValueError):SelfBilinearMassBasis.build('S1',2,12,1)
    with pytest.raises(ValueError):SelfBilinearMassBasis.build('H',1,12,1)
    with pytest.raises(ValueError):SelfBilinearMassBasis.build('S1',1,12,complex(float('nan'),0))


def test_zero_self_bilinear_propagator_is_unsplit():
    basis=SelfBilinearMassBasis.build('S2',3,1200,0)
    g,a=basis.propagators(4)
    assert np.allclose(g,np.eye(3)/1204)
    assert np.allclose(a,0)


def test_vertex_transport_rejects_missing_selected_fields():
    basis=SelfBilinearMassBasis.build('S1',3,100,4)
    with pytest.raises(ValueError):rotate_component_tensor(np.ones((2,2)),('H','H'),basis)
    with pytest.raises(ValueError):rotate_component_tensor(np.ones((2,2)),('S1','H'),basis)


@pytest.mark.parametrize('text,expected',[
    ('Sqrt[3/11]',np.sqrt(3/11)),
    ('2*Sqrt[3/11]',2*np.sqrt(3/11)),
    ('3^(-1/4)',3**(-.25)),
    ('(-I)/3^(1/4)',-1j/3**.25),
    ('(-I)/Sqrt[2]',-1j/np.sqrt(2)),
    ('-(1/Sqrt[2])',-1/np.sqrt(2)),
])
def test_saved_stage22_matchete_numeric_inputform(text,expected):
    from Numerical.matching.mass_basis.ScalarMassBasis import parse_matchete_constant
    assert np.isclose(parse_matchete_constant(text),expected,rtol=3e-14)


def test_native_extra_tensor_catalogue_transport(tmp_path):
    import json
    from Numerical.matching.mass_basis.ScalarMassBasis import native_tensors_for_model
    # Synthetic A(+0) catalogue with the same field dimensions and number
    # of independent quartic slots as the saved Stage22 source.
    tensor={'symbol':'lambdaT3ExtraQ021010I1',
            'species':['Hdag','Hdag','S1','S2'],
            'dimensions':[2,2,1,3],
            'components':['1']*12,'potential_prefactor':'1'}
    rows=[dict(tensor,symbol=f'lambdaT3ExtraQ021010I{i}') for i in range(1,6)]
    obj={'format':'stage22-exact-tensors-v1',
         'source':'MatcheteInvariantTensors','model_count':16,
         'quartic_slot_count':50,'models':{'A_+0':{'tensors':rows}}}
    path=tmp_path/'stage22.json'
    path.write_text(json.dumps(obj),encoding='utf-8')
    basis=SelfBilinearMassBasis.build('S1',1,2500,40+25j)
    results=native_tensors_for_model(path,'A_+0',basis)
    assert len(results)==5
    assert set(results[0]['rotated'])=={
        ('Hdag','Hdag','S1_R','S2'),('Hdag','Hdag','S1_I','S2')}
    for item in results:
        for value in item['rotated'].values():
            assert value.shape==(2,2,1,3)
    obj['models']['A_+0']['tensors'][0]['components'][0]='unsafe_symbol'
    path.write_text(json.dumps(obj),encoding='utf-8')
    with pytest.raises(ValueError,match='Unsupported'):
        native_tensors_for_model(path,'A_+0',basis)

# Thesis self mass basis

"""Offline interface and algebra checks; actual Matchete test is on Windows."""
from common.MatchingSource import matching_source

from pathlib import Path
import json
import math
import re
from types import SimpleNamespace

import numpy as np
import pytest

from validation.matching.fermion import reference_kernels as matching

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / 'Lagrangian' / 'matching' / 'Thresholds.wl'
SELF = {'A_-2', 'A_+0', 'D_-2', 'D_+0', 'E_-2', 'E_+0'}


def test_dispatch_six_self_and_eight_other_plus_two_mixed():
    assert len(matching.ALL) == 16
    assert matching.runt3generalmatchetematching__SELF == SELF
    assert set(matching.ALL) - matching.runt3generalmatchetematching__SELF - matching.MIXED == {
        'A_-4', 'B_-3', 'B_+1', 'C_-3', 'C_+1', 'D_+2', 'E_-4', 'E_+2'
    }
    for model in SELF:
        runner, name = matching.source_spec(model)
        assert runner.name == 'Thresholds.wl'
        assert 'SelfBilinear' in name
    for model in matching.MIXED:
        with pytest.raises(ValueError, match='mixed-scalar'):
            matching.source_spec(model)


def test_real_bilinear_diagonalization_and_nonzero_splitting():
    # Source Lagrangian convention: Lmass = -m^2 |S|^2 + mu*S*^2 + mu*S^2.
    # With S=(R+iI)/sqrt(2), the Hessian is diag(m^2-2mu, m^2+2mu).
    msq, mu = 2.25e6, 10000.
    hessian = np.diag([msq-2*mu, msq+2*mu])
    eig = np.linalg.eigvalsh(hessian)
    np.testing.assert_allclose(eig, [2230000., 2270000.])
    assert eig[1] - eig[0] == pytest.approx(4*mu)
    # Complex-to-real field map is unitary: S=(R+iI)/sqrt(2).
    U = np.array([[1, 1j], [1, -1j]]) / math.sqrt(2)
    np.testing.assert_allclose(U.conj().T@U, np.eye(2), atol=1e-14)


def test_wolfram_source_retains_yukawas_and_quartics_and_checks_matching():
    s = matching_source(SCRIPT)
    assert 'BuildT3Lagrangian[model]' in s
    assert 'AdditionalYukawasIncluded' in s
    assert 'AdditionalQuarticsIncluded' in s
    basis = SCRIPT.with_name('MassBasis.wl').read_text(encoding='utf-8')
    assert 'RemoveField[NewScalar2]' in basis
    assert 'RemoveField[NewScalar1]' in basis
    assert 'SelfConjugate->True' in basis
    assert 'Mass->{kind,mass}' in basis
    assert 'T3RegisterSelfBasis[selfSpec,Heavy]' in s
    assert 'T3RegisterSelfBasis[selfSpec,Light]' in s
    assert 'T3SelfBasisRotationRules[species,True]' in s
    assert 'T3SelfBasisRotationRules[selfSpecies]' in s
    assert 'FreeLag[NewFermion, rest, a, b]' in s
    assert 'CheckLagrangian[newUV]' in s
    assert 'RunT3Matching[newUV,5,1]' in s
    assert 'ExtractWeinbergCoefficient[matched]' in s
    assert 'self_bilinear_nonzero_by_mass_splitting' in s
    assert 'complex_bilinear_phase_supported' in s
    assert 'c5_coefficient.txt' in s
    assert 'BEGIN_BODY_direct-self' in s


def test_matching_process_uses_new_wolfram_runner_with_all_flags(tmp_path, monkeypatch):
    monkeypatch.setattr(matching, 'ROOT', tmp_path)
    dest = tmp_path/'matching'
    def fake_run(command, **kwargs):
        assert 'Thresholds.wl' in command[2]
        assert command[3:] == ['direct-self', str(dest/'A_m2'), 'A', 'm2']
        assert all(kwargs['env'][name] == '1' for name in (
            'T3_EXPERIMENTAL_GENERAL_FERMIONS',
            'T3_EXPERIMENTAL_GENERAL_QUARTICS',
            'T3_EXPERIMENTAL_GENERAL_QUADRATICS'))
        folder = dest/'A_m2'
        (folder/'c5_coefficient.txt').write_text('Coupling[y1] Coupling[y2] Coupling[y2Conj] T32PlusMass T32MinusMass')
        (folder/'self_mass_basis_metadata.json').write_text(json.dumps({
            'model':'A_-2', 'self_bilinear_nonzero_by_mass_splitting': True,
            'complex_bilinear_phase_supported': False}))
        return SimpleNamespace(returncode=0,
            stdout='GENERAL SELF-BILINEAR MASS-BASIS C5: SUCCESS', stderr='')
    monkeypatch.setattr(matching.subprocess, 'run', fake_run)
    status = matching.run_model('A_-2', dest, 'wolframscript', reuse=False)
    assert status['status'] == 'Matched'
    assert status['self_bilinear_in_mass_eigenvalues'] is True
    assert status['matching_scheme'] == matching.SCHEME_SELF


def test_mixed_is_explicitly_blocked(tmp_path):
    result = matching.run_model('B_-1', tmp_path, 'wolframscript', reuse=False)
    assert result['status'] == 'BlockedMixedScalarMassBasis'
    assert not (tmp_path/'B_m1'/'c5_coefficient.txt').exists()

# T3 bc native quartic mass basis

"""Source-tensor rotation checks; no live Matchete installation needed.

Requires the repository's saved Stage22 native quartics and B/C mass-basis
reports. Missing upstream reports are a failed preflight, not a skipped test.
"""
from copy import deepcopy

import numpy as np
import pytest

from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis
from validation.rge.VerifyT3BCSU2Basis import EXPECTED
from validation.rge.VerifyT3BCSU2Basis import MASS_BASIS
from validation.rge.VerifyT3BCSU2Basis import NATIVE
from validation.rge.VerifyT3BCSU2Basis import load_basis
from validation.rge.VerifyT3BCSU2Basis import native_tensors
from validation.rge.VerifyT3BCSU2Basis import read_json
from validation.rge.VerifyT3BCSU2Basis import rotate_tensor
from validation.rge.VerifyT3BCSU2Basis import shared_independent_block
from validation.rge.VerifyT3BCSU2Basis import verify_polynomial


@pytest.mark.artifact
@pytest.mark.parametrize('model', ('B_-1', 'C_-1'))
def test_saved_native_quartics_rotate_and_preserve_independent_contractions(model):
    require_saved_artifacts(NATIVE, MASS_BASIS / f'{model.replace("-", "m")}_final_mass_basis.json')
    source = native_tensors(read_json(NATIVE), model)
    assert set(source) == set(EXPECTED)
    basis = load_basis(MASS_BASIS / f'{model.replace("-", "m")}_final_mass_basis.json', model)
    rotated = {}
    for name, (fields, tensor) in source.items():
        rotated[name] = rotate_tensor(tensor, fields, basis.U)
        assert len(rotated[name]) >= 1
        assert verify_polynomial(fields, tensor, rotated[name], basis, trials=5) < 3e-12
    evidence = shared_independent_block(rotated['lambdaT3ExtraQ110101I1'],
                                        rotated['lambdaT3ExtraQ110101I2'])
    assert evidence['rank'] == 2
    assert evidence['small_to_large_singular_value_ratio'] > 1e-9


@pytest.mark.artifact
def test_complex_bilinear_phase_native_quartic_rotation():
    require_saved_artifacts(NATIVE)
    source = native_tensors(read_json(NATIVE), 'B_-1')
    basis = MixedDoubletMassBasis.build('B_-1', 1.21e6, 1.43e6, 22000+15000j)
    assert not basis.tachyonic
    for name in ('lambdaT3ExtraQ110101I1', 'lambdaT3ExtraQ110101I2',
                 'lambdaT3ExtraQ020020I1'):
        fields, tensor = source[name]
        rotated = rotate_tensor(tensor, fields, basis.U)
        assert verify_polynomial(fields, tensor, rotated, basis, trials=8, seed=1001) < 3e-12


@pytest.mark.artifact
def test_native_inventory_fails_closed_when_one_tensor_is_missing():
    require_saved_artifacts(NATIVE)
    bad = deepcopy(read_json(NATIVE))
    bad['models']['B_-1']['tensors'].pop()
    with pytest.raises(ValueError, match='exactly seven'):
        native_tensors(bad, 'B_-1')


@pytest.mark.artifact
def test_independent_contraction_rank_test_detects_duplicate():
    require_saved_artifacts(NATIVE)
    basis = MixedDoubletMassBasis.build('C_-1', 1.2e6, 1.5e6, 5000+9000j)
    fields, tensor = native_tensors(read_json(NATIVE), 'C_-1')[
        'lambdaT3ExtraQ110101I1']
    a = rotate_tensor(tensor, fields, basis.U)
    with pytest.raises(ValueError, match='collapsed'):
        shared_independent_block(a, a)

# T3 bc su2 basis

"""Independent unit tests for Workstream B SU2 generator and phase audit."""

import copy

import numpy as np
import pytest

from validation.rge import VerifyT3BCSU2Basis as s


def rotated():
    theta=0.37
    p=np.array([[np.cos(theta),-np.sin(theta),0],
                [np.sin(theta), np.cos(theta),0],
                [0,0,1.]])
    return np.einsum("ab,bij->aij",p,s.PAULI)


def test_canonical_generators_are_normalized_su2():
    r=s.generators_check(s.PAULI)
    assert r["max_su2_commutator_residual"] < 1e-13
    assert r["max_generator_reconstruction_residual"] < 1e-13
    assert np.allclose(r["adjoint_rotation_matchete_to_canonical"],np.eye(3))


def test_nontrivial_native_adjoint_rotation():
    r=s.generators_check(rotated())
    assert not np.allclose(r["adjoint_rotation_matchete_to_canonical"],np.eye(3))
    assert r["max_adjoint_orthogonality_residual"] < 1e-12
    assert r["adjoint_rotation_determinant"] == pytest.approx(1)


def test_native_generator_bad_trace_rejected():
    g=s.PAULI.copy()
    g[0]+=0.1*s.IDENTITY
    with pytest.raises(ValueError,match="non-traceless|Non-Hermitian"):
        s.generators_check(g)


def test_native_generator_wrong_factor_two_rejected():
    with pytest.raises(ValueError,match="normalized"):
        s.generators_check(2*s.PAULI)


def test_native_generator_wrong_phase_hermiticity_rejected():
    with pytest.raises(ValueError,match="Non-Hermitian"):
        s.generators_check(1j*s.PAULI)


def test_component_arrays_dimension_guard():
    with pytest.raises(ValueError,match="dimensions"):
        s.matrix_payload(np.ones((2,2,2)),np.zeros((2,2,2)))


def test_component_arrays_nonfinite_guard():
    a=np.zeros((3,2,2))
    a[1,1,1]=float("nan")
    with pytest.raises(ValueError,match="Nonfinite"):
        s.matrix_payload(a,np.zeros((3,2,2)))


def test_registered_cg_invariance_and_random_su2_transformations():
    r=s.invariant_check(rotated(),s.EPS)
    assert r["max_finite_su2_covariance_residual"] < 1e-12
    assert r["max_gauge_rotated_bilinear_residual"] < 1e-12
    assert r["max_rephased_cross_tool_action_residual"] < 1e-12
    assert r["unrephased_coupling_negative_control"] > 0.01
    assert not r["independent_scalar_u1_phase_fixed_by_generators"]


def test_native_cg_epsilon_wrong_normalization_detected():
    c=s.EPS.copy()
    c[1,0]*=2
    with pytest.raises(ValueError,match="epsilon"):
        s.invariant_check(s.PAULI,c)


def test_native_cg_wrong_phase_is_conditional_not_physical():
    c=1j*s.EPS
    r=s.invariant_check(s.PAULI,c)
    assert r["canonical_ratio_if_same_component_phase"] == pytest.approx([0,-1])
    assert not r["independent_scalar_u1_phase_fixed_by_generators"]


def test_negative_control_fails_under_independent_rephase():
    r=s.invariant_check(s.PAULI,s.EPS)
    assert r["unrephased_coupling_negative_control"] > 0.01


def test_reversed_generator_order_detected_as_adjoint_orientation():
    g=s.PAULI.copy()
    g[[0,1]]=g[[1,0]]
    r=s.generators_check(g)
    assert r["adjoint_rotation_determinant"] == pytest.approx(-1)
    assert r["max_su2_commutator_residual"] < 1e-12


def test_native_report_success_and_uncertified_flags_required():
    row={"model":"B_-1","status":"LiveMatcheteSU2GeneratorsCaptured"}
    report={"format":s.FORMAT,"physical_mapping_certified":False,
        "relative_field_phase_certified":False,
        "rgbeta_numeric_generators_extracted":False,
        "models":{"B_-1":row,"C_-1":{"model":"C_-1"}}}
    assert set(s.check_generator_document(report)) == set(s.MODELS)
    bad=copy.deepcopy(report)
    bad["relative_field_phase_certified"]=True
    with pytest.raises(ValueError,match="format or flags"):
        s.check_generator_document(bad)


def test_malformed_generator_report_rejected():
    with pytest.raises(ValueError,match="Missing native B/C"):
        s.check_generator_document({"format":s.FORMAT,
            "relative_field_phase_certified":False,
            "physical_mapping_certified":False,
            "rgbeta_numeric_generators_extracted":False,
            "models":{"B_-1":{}}})


def test_full_synthetic_audit_requires_prior_certificate_and_preserves_phase_flag(monkeypatch):
    from validation.matching.scalar import bc_mass_checks as prior
    monkeypatch.setattr(prior, "check_source", lambda _: {
        "Lagrangian/interactions/ScalarPotential.wl": "sha_m",
        "RGE/running/rgbeta/RunBetaFunctions.wl": "sha_r",
        "RGE/running/rgbeta/T3RGBetaModel.wl": "sha_g",
    })
    mock_mat = {"format":prior.MAT_FORMAT, "physical_mapping_certified":False,
        "source_sha256":{"Lagrangian/interactions/ScalarPotential.wl":"sha_m"},"models":{}}
    mock_rgb = {"format":prior.RGB_FORMAT,"physical_mapping_certified":False,
        "source_sha256":{
            "RGE/running/rgbeta/RunBetaFunctions.wl":"sha_r",
            "RGE/running/rgbeta/T3RGBetaModel.wl":"sha_g"},"models":{}}
    for model in s.MODELS:
        mock_mat["models"][model] = {
            "model":model,"status":"LiveMatcheteMixedBilinearCGCaptured",
            "counts":[0,0,0,1,0,1],"matchete_coupling":prior.COUPLING_M,
            "matchete_cg":"T3ExtraCGM000101I1",
            "tensor_accessor":"Matchete`GetCGTensor",
            "cg_present_in_actual_plus_hc_expression":True,
            "cg_components_inputform":[["0","1"],["-1","0"]],
            "physical_mapping_certified":False}
        mock_rgb["models"][model] = {
            "model":model,"status":"LiveRGBetaMixedBilinearRegisteredAndLamDetected",
            "rgbeta_mass_symbol":prior.COUPLING_R,
            "rgbeta_fields":["Bar[S1]","Bar[S2]"],
            "rgbeta_self_conjugate":False,
            "rgbeta_unique_permutations":12,
            "native_lam_symbol":"RGBeta`PackageScope`Lam",
            "native_massive_lam_evaluated":True,
            "native_lam_mass_sparse_array_rules_count":24,
            "native_rgbeta_epsilon_component_phase_verified":False,
            "rgbeta_mass_coupling_function_inputform":"12*muT3GeneralS1S2",
            "rgbeta_invariant_inputform":"eps[SU2L[fund],i,j]",
            "rgbeta_potential_convention":"+muR * eps * Bar[S1] Bar[S2] + h.c.; - sign in Lagrangian",
            "physical_mapping_certified":False}
    old=prior.audit_bilinear(mock_mat,mock_rgb)
    generator={"format":s.FORMAT,"relative_field_phase_certified":False,
        "physical_mapping_certified":False,"rgbeta_numeric_generators_extracted":False,
        "models":{}}
    for model in s.MODELS:
        generator["models"][model]={
            "model":model,"status":"LiveMatcheteSU2GeneratorsCaptured",
            "accessor":"Matchete`Generators[SU[2], {1}]",
            "generator_dimensions":[3,2,2],
            "generator_real":s.PAULI.real.tolist(),
            "generator_imag":s.PAULI.imag.tolist(),
            "relative_field_phase_certified":False,
            "physical_mapping_certified":False}
    report=s.audit(generator,mock_mat,mock_rgb,old)
    assert report["physical_mapping_certified"] is False
    assert len(report["models"]) == 2
    assert all(row["conditional_mu_rgbeta_over_mu_matchete"] == "-1"
               for row in report["models"])
    bad=copy.deepcopy(generator)
    bad["models"]["C_-1"]["status"]="Blocked"
    with pytest.raises(ValueError,match="not successful"):
        s.audit(bad,mock_mat,mock_rgb,old)
