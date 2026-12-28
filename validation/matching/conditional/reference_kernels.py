"""Conditional reference kernels from existing symbolic C5 artifacts.

This is the original historical hierarchical/legacy reference evaluation, not a
new production sequential matching implementation or a physical certificate.
"""
from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
REFERENCE_SCALAR_SCALE_GEV = 1e3  # Original Batch20 MU_S; reference comparison only.

def require(condition: bool, reason: str) -> None:
    if not condition:
        raise ValueError('Conditional hierarchical C5 reference: '+reason)


def fail(msg):
    raise ValueError('Conditional C5 reference: ' + str(msg))


def verify_hierarchical_artifact(path: Path) -> None:
    """Retain the historical artifact readiness gate; not a new certificate."""
    record = json.loads(Path(path).read_text(encoding='utf-8'))
    def field(section, key):
        value = record.get(section, {}) if isinstance(record, dict) else {}
        return value.get(key) if isinstance(value, dict) else None
    if (not isinstance(record, dict)
            or record.get('status') != 'Success'
            or record.get('scheme') != 'fixed_order_one_loop_MSbar_hierarchical'
            or field('renormalized_hard_threshold', 'status') != 'Success'
            or field('combined', 'ready_for_physical_majorana_numerics') is not True
            or field('direct_running_contribution', 'manifestly_symmetric_under_pq') is not True):
        fail('Hierarchical C5 matching artifact not validated/ready: ' + str(path))


class MatchedKernel:
    """Fast evaluation of a source-verified Stage36 hard + direct kernel.

    Build from the verified model-specific symbolic matching source. Compare
    numerically against Stage36 at the historical seed (once per study).
    """
    def __init__(self,path:Path):
        import sympy as sp
        from Lagrangian.matching.coefficients.WeinbergCoefficient import load_hierarchical_majorana_c5
        verify_hierarchical_artifact(path)
        symbolic=load_hierarchical_majorana_c5(path,n_lepton=3,n_heavy=3)
        expr=sp.simplify(symbolic['hard_kernel']+symbolic['running_kernel'])
        self.names=('MF','MS1','MS2','MS','lambdaT3','hbar')
        symbols=[sp.Symbol(x) for x in self.names]
        require(expr.free_symbols<=set(symbols),
                'C5 matching kernel contains an unexpected symbolic coupling')
        self.fun=sp.lambdify(symbols,expr,modules='numpy',cse=True)
        self.path=path

    def evaluate(self,uv:Any,eft:Any) -> np.ndarray:
        from Numerical.sources.CoefficientEvaluation import extract_final_c5_inputs
        view=SimpleNamespace(uv_threshold_state=uv,eft1_threshold_state=eft,
                             mu_scalar_threshold_gev=REFERENCE_SCALAR_SCALE_GEV)
        inp=extract_final_c5_inputs(view)
        args=inp.as_config()['t3']
        mf=np.asarray(args['MF'],dtype=float)
        weights=np.asarray([complex(self.fun(float(m),args['MS1'],args['MS2'],
                    args['MS'],args['lambdaT3'],args['hbar'])) for m in mf],dtype=complex)
        require(weights.shape==(3,) and np.isfinite(weights.real).all() and
                np.isfinite(weights.imag).all(), 'nonfinite matched hierarchical C5 kernel')
        y1=np.asarray(inp.y1,dtype=complex).conj()
        y2=np.asarray(inp.y2,dtype=complex).conj()
        c5=(y1*weights)@y2.T+(y2*weights)@y1.T
        require(c5.shape==(3,3) and np.isfinite(c5.real).all() and
                np.allclose(c5,c5.T,rtol=1e-10,atol=1e-17),
                'matched C5 nonfinite or not symmetric')
        return c5

    def parity_check(self,uv:Any,eft:Any) -> float:
        from Numerical.sources.CoefficientEvaluation import extract_final_c5_inputs
        from Numerical.sources.CoefficientEvaluation import evaluate_final_weinberg_json
        view=SimpleNamespace(uv_threshold_state=uv,eft1_threshold_state=eft,
                             mu_scalar_threshold_gev=REFERENCE_SCALAR_SCALE_GEV)
        official=evaluate_final_weinberg_json(self.path,
                         extract_final_c5_inputs(view).as_config())
        fast=self.evaluate(uv,eft)
        error=float(np.max(abs(fast-official))/max(1e-30,float(np.max(abs(official)))))
        require(error<3e-8,'fast model-specific kernel differs from Stage36 evaluator')
        return error


class LegacyKernel(MatchedKernel):
    """Explicit older one-scale approximation for four extreme hypercharges."""
    def __init__(self,path):
        import sympy as sp
        from Lagrangian.matching.coefficients.WeinbergCoefficient import parse_matchete_c5
        from Lagrangian.matching.coefficients.WeinbergCoefficient import extract_one_generation_loop_kernel
        expr=extract_one_generation_loop_kernel(parse_matchete_c5(Path(path).read_text(encoding='utf-8')))
        self.names=('MF','MS1','MS2','MS','lambdaT3','hbar')
        syms=[sp.Symbol(n) for n in self.names]
        if not expr.free_symbols<=set(syms):fail('Legacy C5 has unresolved non-standard symbols')
        self.fun=sp.lambdify(syms,expr,modules='numpy',cse=True)
        self.path=Path(path)

    def parity_check(self,uv,eft):
        from Numerical.sources.CoefficientEvaluation import extract_final_c5_inputs
        from Numerical.sources.CoefficientEvaluation import evaluate_symbolic_c5
        view=SimpleNamespace(uv_threshold_state=uv,eft1_threshold_state=eft,
                              mu_scalar_threshold_gev=1e3)
        exact=evaluate_symbolic_c5(self.path,extract_final_c5_inputs(view).as_config())
        rapid=self.evaluate(uv,eft)
        err=float(np.max(abs(exact-rapid))/max(float(np.max(abs(exact))),1e-30))
        if err>3e-8:fail('Legacy fast C5 numerical parity failed')
        return err


def matching(model):
    group,alpha=model.split('_')
    token=('m' if alpha.startswith('-') else 'p')+alpha[1:]
    p=ROOT/f'output/full/hypercharge/T3_{group}_alpha_{token}/data/final_weinberg_coefficient.json'
    if p.is_file():return MatchedKernel(p),p,'hierarchical-hard-plus-direct'
    legacy=ROOT/f'output/hypercharge/T3_{group}_alpha_{token}/data/c5_coefficient.txt'
    if legacy.is_file():return LegacyKernel(legacy),legacy,'legacy-common-scale'
    fail(model+': neither own hierarchical nor legacy matching artifact found')

