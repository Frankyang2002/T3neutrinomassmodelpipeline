"""Matrix-free dimension-five psi^2 phi^2 candidate anomalous dimension.

Always execute the maintained Numerical.running.WilsonBeta kernels.
The older standalone formula mirror has been archived. Missing numerical
dependencies now fail closed rather than silently selecting another formula.
No choice is presently physically certified.
"""
from __future__ import annotations
import numpy as np
from validation.rge.wilson.coordinates import symmetry_residual

SYMMETRIC_TERMS=("yukawa_wavefunction","scalar_pair","mixed_yukawa_gauge",
                 "crossed_yukawa","conjugate_coefficient_yukawa",
                 "scalar_anomalous_dimension","fermion_anomalous_dimension")
VARIANTS=('fonseca_eq22_six_term','ward_covariant_candidate','source_v1_unstarred')


def gauge_ward_residual(c:np.ndarray, t:np.ndarray, theta:np.ndarray) -> float:
    var=(np.einsum('ki,kjab->ijab',t,c,optimize=True)
         +np.einsum('kj,ikab->ijab',t,c,optimize=True)
         +np.einsum('ca,ijcb->ijab',theta,c,optimize=True)
         +np.einsum('cb,ijac->ijab',theta,c,optimize=True))
    return float(np.max(np.abs(var))/max(1e-300,np.max(np.abs(c))))


def beta(c:np.ndarray, y:np.ndarray, lam:np.ndarray,
         gauge:tuple=(), *, variant:str='fonseca_eq22_six_term') -> tuple[dict[str,np.ndarray],str]:
    """Return (seven named channels, execution_backend), each 16*pi^2 dC/dlnmu.

    'source_v1_unstarred' is known to fail covariance in general bases.
    'ward_covariant_candidate' has a C* crossed channel, unverified loop factor.
    'fonseca_eq22_six_term' matches independent gaugeless Eq.(22), but full
    gauge completion has not been separately validated. NO variant is certified.
    """
    if variant not in VARIANTS: raise ValueError('Unsupported ADM candidate')
    c=np.asarray(c,np.complex128)
    y=np.asarray(y,np.complex128)
    lam=np.asarray(lam,float)
    nf,ns=y.shape[0],y.shape[2]
    if c.shape!=(nf,nf,ns,ns) or y.shape!=(nf,nf,ns) or lam.shape!=(ns,)*4:
        raise ValueError('ADM tensor shape mismatch')
    if not all(np.isfinite(a).all() for a in (c,y,lam)):
        raise ValueError('Nonfinite ADM inputs')
    if symmetry_residual(c)>max(1e-24,1e-10*np.max(np.abs(c))):
        raise ValueError('Wilson violates pair exchange symmetry')
    if not np.allclose(y,y.swapaxes(0,1),atol=1e-12):
        raise ValueError('Yukawa must be fermion-symmetric')
    if any(not np.allclose(lam,lam.swapaxes(0,k),atol=1e-12) for k in (1,2,3)):
        raise ValueError('Quartic must be fully symmetric')
    from Numerical.running.WilsonBeta import Couplings, master_beta, candidate_beta, six_term_beta
    obj=Couplings(y,lam,tuple(gauge))
    if variant=='source_v1_unstarred':
        result=master_beta(c,obj)
    elif variant=='ward_covariant_candidate':
        result=candidate_beta(c,obj)
    else:
        result=six_term_beta(c,obj)
    tag='existing_repository_matrix_free_engine'
    if set(result)!=set(SYMMETRIC_TERMS): raise RuntimeError('Beta channel set changed')
    if not all(np.isfinite(a).all() for a in result.values()):
        raise FloatingPointError('Nonfinite Wilson beta')
    return result,tag


def total_beta(channels:dict) -> np.ndarray:
    return sum((channels[k] for k in SYMMETRIC_TERMS),
               np.zeros_like(channels[SYMMETRIC_TERMS[0]]))
