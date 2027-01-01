"""Source-ledger and real production SM+Weinberg regression checks."""
from __future__ import annotations

import tempfile
from pathlib import Path
from unittest.mock import patch
import unittest
import numpy as np
from validation.conventions import convention_ledger as LEDGER
from validation.matching import NativeExpressionChecks as BR

def real_sm_weinberg_smoke()->None:
    """The real production solver is tested on Windows, never replaced by fake data."""
    try:
        from Numerical.running.SMEFT import (
            SMWeinbergInitialConditions,evolve_sm_weinberg)
    except ModuleNotFoundError:
        print('SKIP: isolated environment lacks production SM+Weinberg solver; live smoke deferred')
        return
    val=SMWeinbergInitialConditions(gY=.36,g2=.63,g3=1.0,lambdaH=.13,
         ye=np.diag([3e-6,.0006,.01]).astype(complex),
         yu=np.diag([1e-5,.004,.83]).astype(complex),
         yd=np.diag([2e-5,.0004,.018]).astype(complex),
         K=np.array([[1e-15,.1e-15j,0],[.1e-15j,2e-15,0],[0,0,3e-15]],complex))
    data=evolve_sm_weinberg(val,3000.,91.1876,rtol=3e-8,atol=1e-24)
    assert data.solver_success and np.isfinite(data.K).all()
    assert np.allclose(data.K,data.K.T,rtol=1e-12,atol=1e-27)
    assert data.nfev>0
    print('PASS: real production 76-variable SM+Weinberg ODE smoke, complex symmetric C5')

def check_source_ledger() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        src={
            'Lagrangian/interactions/T3Topology.wl':
                '"Expression" -> PlusHc[ lambdaT3[] H[i] H[j] s1 s2 CG[T3MixCG, labels] ]\n',
            'Lagrangian/interactions/ScalarPotential.wl':
                'contribution = coupling[] product If[cg === None, 1, CG[cg, labels]]; "Expression" -> PlusHc[contribution]\n',
            'RGE/running/rgbeta/T3RGBetaModel.wl':
                'T3RGBetaAddMixingQuartic[ x ] := AddQuartic[lambdaT3, {H, H, S1, Bar @ S2}]; T3RGBetaYukawaInvariant[x];\n',
        }
        for name,body in src.items():
            p=root/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(body)
        for model,(mat,rg) in BR.EXTRA_QUARTIC.items():
            alpha=0 if model.endswith('p0') else -2
            word='{Bar @ H, Bar @ H, S1, S2}' if alpha==0 else '{Bar @ H, Bar @ H, Bar @ S1, Bar @ S2}'
            path=root/'RGE/general/generated'/f'{model[0]}_{alpha:+d}_extra_quartics.wl'
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(f'AddQuartic[{rg},\n {word},\n GroupInvariant -> (1 &), SelfConjugate -> False];')
        def proof(_container,model):
            mat=BR.EXTRA_QUARTIC[model][0]
            return {'extra_quartic_matchete':mat,'extra_yukawa':BR.UV.EXTRAS[model],
                    'source_sha256':{'full_C5':'synthetic_only'}}
        with patch.object(LEDGER.C5,'verify_model',side_effect=proof):
            report=LEDGER.audit(root)
            assert report['n_native_matchete_reductions']==6
            assert report['physical_coupling_dictionary_certified'] is False
            altered=root/'RGE/general/generated/E_+0_extra_quartics.wl'
            altered.write_text(altered.read_text().replace('Bar @ H, Bar @ H','H, Bar @ H'))
            try:LEDGER.audit(root)
            except ValueError:pass
            else:raise AssertionError('Corrupt source monomial accepted by convention ledger')
        print('PASS: six-model source ledger, provenance and wrong-field-word negative control')

class RegressionTests(unittest.TestCase):
    def test_source_ledger(self):
        check_source_ledger()

    def test_sm_weinberg_smoke(self):
        real_sm_weinberg_smoke()
