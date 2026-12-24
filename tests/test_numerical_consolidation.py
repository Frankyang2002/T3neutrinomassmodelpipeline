"""Regression of the reorganised numerical interfaces; no native kernel required."""
from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np

from Numerical.optimisation.FullStudy import _load_models
from Numerical.optimisation.ScanConfig import build_uv_state_from_config
from Numerical.State import pack_uv_state, pack_intermediate_scalar_state
from Numerical.running import run_uv_segment, run_intermediate_scalar_segment
from Numerical.Pipeline import build_intermediate_scalar_boundary, run_renormalisable_t3_trajectory
from dataclasses import replace
from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis, SelfBilinearMassBasis, quadratic_kind, quadratic_mass_hessian
from Numerical.running.Wilson import (
    evolve_explicit_gamma, evolve_real_linear, encode_sparse_matrix, REAL_LINEAR_FORMAT, EQUATION, BASIS,
)

ROOT = Path(__file__).resolve().parents[1]

from tests.test_workflow_layout import assert_current_destination

CONVENTION = '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g'


def make_payload(state, stage, model):
    pack = pack_uv_state if stage == 'UV' else pack_intermediate_scalar_state
    _, layout = pack(state)
    rep = state.representation
    # Synthetic, non-zero beta for every packed coupling. This is an
    # analytic ODE/layout regression, NOT a physical RGBeta beta function.
    metadata = {'SharedScalar': False, 'dS1': rep.d_s1, 'dS2': rep.d_s2,
                'dF': rep.d_f, 'alpha': rep.alpha, 'ReportBetaConvention': CONVENTION,
                'GeneralScalarStage': stage, 'GeneralScalarModel': model}
    if stage == 'EFT1':
        metadata.update(IntegratedField='F', ActiveBSMFields=['S1','S2'])
    return dict(format='general-t3-quadratic-rgbeta-experimental-v1',
                status='SuccessCandidateMassBeta', metadata=metadata,
                report_betas={k:'0.125*'+k for k in layout.names})


def run_all16():
    result = {}
    manifest = json.loads((ROOT/'docs/general_scalar_trial_operator_manifest.json').read_text())
    families = {(1,3,2):'A',(2,2,1):'B',(2,2,3):'C',(3,1,2):'D',(3,3,2):'E'}
    for name, dims, path in _load_models():
        raw = json.loads(path.read_text())
        raw.setdefault('scan',{'bindings':{}})
        state = build_uv_state_from_config(SimpleNamespace(raw=raw),{}).validated()
        family=families[dims[:3]]
        model=f'{family}_{dims[3]:+d}'
        start=state.mu_gev
        eft0=build_intermediate_scalar_boundary(replace(state,mu_gev=start/10))
        trajectory=run_renormalisable_t3_trajectory(
            state, make_payload(state,'UV',model), make_payload(eft0,'EFT1',model),
            mu_fermion_threshold_gev=start/10, mu_scalar_threshold_gev=start/100,
            uv_save_scales_gev=np.geomspace(start,start/10,5),
            eft1_save_scales_gev=np.geomspace(start/10,start/100,5))
        uv,eft=trajectory.uv,trajectory.eft1
        factor=np.exp(.125*np.log(.1)/(16*np.pi**2))
        np.testing.assert_allclose(uv.final_vector,uv.initial_vector*factor,rtol=1e-8,atol=1e-10)
        np.testing.assert_allclose(eft.final_vector,eft.initial_vector*factor,rtol=1e-8,atol=1e-10)
        assert not {'MF','y1','y2'}.intersection(eft.layout.names)
        kind=quadratic_kind(manifest,model)
        spectrum=quadratic_mass_hessian(manifest,model,3.e6,4.e6,0j if kind=='none' else 2e4+7e3j)
        result[model]={'uv_names':list(uv.layout.names),'eft_names':list(eft.layout.names),
                       'uv_scales':uv.mu_gev.tolist(),'eft_scales':eft.mu_gev.tolist(),
                       'uv_trajectory':uv.y.tolist(),'eft_trajectory':eft.y.tolist(),
                       'uv_nfev':uv.nfev,'eft_nfev':eft.nfev}
    return result


class NumericalConsolidationTests(unittest.TestCase):
    def test_all16_uv_to_scalar_eft(self):
        self.assertEqual(len(run_all16()),16)

    def test_single_mass_basis_module(self):
        for dim in (1,3):
            for mu in (0j,500+600j,-700+20j):
                basis=SelfBilinearMassBasis.build('S1',dim,2.3e6,mu)
                rng=np.random.default_rng(dim)
                re,im=rng.normal(size=(2,dim))
                self.assertTrue(np.isclose(basis.potential_old(basis.fields(re,im)),
                                           basis.potential_mass_basis(re,im),rtol=2e-13))
        for model in ('B_-1','C_-1'):
            basis=MixedDoubletMassBasis.build(model,3e6,4e6,20e3+70e3j)
            basis.verify()
            x=np.array([.2+.3j,.4-.1j]);y=np.array([-.3+.5j,.2+.7j])
            s1,s2=basis.original_fields(x,y)
            self.assertTrue(np.isclose(basis.old_potential(s1,s2),basis.new_potential(x,y),rtol=2e-13))

    def test_real_linear_gamma_preserves_conjugate_term(self):
        mu_f,mu_s=1000.,100.
        A=encode_sparse_matrix(np.array([[.3+0j]]))
        B=encode_sparse_matrix(np.array([[.7+0j]]))
        gamma=dict(format=REAL_LINEAR_FORMAT,equation=EQUATION,basis=BASIS,model='A_-4',
                   ordered_tensor_sha256='synthetic',closure_includes_zero_boundary_components=True,
                   conjugate_term_included=True,mu_S_gev=mu_s,coordinates=['c'],
                   samples=[dict(mu_gev=x,A=A,B=B) for x in (mu_s,mu_f)])
        result=evolve_real_linear(['c'],np.array([2+3j]),gamma,model='A_-4',
                                  tensor_sha256='synthetic',mu_f=mu_f)
        ln=np.log(mu_s/mu_f)/(16*np.pi**2)
        np.testing.assert_allclose(result['trajectory_real'][-1],[2*np.exp((.3+.7)*ln)])
        np.testing.assert_allclose(result['trajectory_imag'][-1],[3*np.exp((.3-.7)*ln)])
        self.assertFalse(result['physical_eft1_wilson_rge_certified'])

    def test_removed_paths_and_val_ownership(self):
        moves=json.loads((ROOT/'docs/NUMERICAL_SOURCE_MOVES.json').read_text())
        engine=json.loads((ROOT/'docs/NUMERICAL_ENGINE_MOVES.json').read_text())
        research=json.loads((ROOT/'docs/NUMERICAL_RESEARCH_MOVES.json').read_text())
        retired=json.loads((ROOT/'docs/NUMERICAL_RETIREMENTS.json').read_text())
        final=json.loads((ROOT/'docs/NUMERICAL_FINAL_MOVES.json').read_text())
        matching=json.loads((ROOT/'docs/MATCHING_MOVES.json').read_text())
        def assert_destination(new):
            if new:
                dest=matching.get(new,new)
                for name in ([dest] if isinstance(dest,str) else dest):
                    assert_current_destination(name)
        for old,new in moves.items():
            self.assertFalse((ROOT/old).exists(),old)
            new=research.get(engine.get(new,new),engine.get(new,new))
            if new in retired:
                self.assertFalse((ROOT/new).exists(),new)
                new=retired[new]['replacement']
                if new:
                    new=final.get(new,{'replacement':new})['replacement']
                    assert_destination(new)
            else:
                new=final.get(new,{'replacement':new})['replacement']
                assert_destination(new)
        source=(ROOT/'Numerical/running/IVP.py').read_text()
        self.assertEqual(source.count('_scipy_solve_ivp('),1)


if __name__=='__main__':
    unittest.main()
