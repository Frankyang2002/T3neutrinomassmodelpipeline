"""Independent validation calculations: potential matching.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from fractions import Fraction
import re
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from Numerical.running import evaluate_inputform_expression
from validation.matching.NativeExpressionChecks import split_matchete_sum
from validation.rge.BCScalarEFTBackground import HBAR
from validation.rge.BCScalarEFTBackground import beta
from validation.rge.BCScalarEFTBackground import higgs_lambda
from validation.rge.BCScalarEFTBackground import three_pairings
from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta
from Numerical.matching.ScalarMatching import b0bar
from Numerical.matching.ScalarMatching import mass_eigenbasis
from itertools import permutations
from math import log
from math import log1p
from math import pi

# renormalisable reference
GAUGE = ("gY", "g2", "g3")
HIGGS = slice(0, 4)
HEAVY = slice(4, None)
MASS_LOG = "Log[μbar2/Coupling[MF, {}, 0]^2]"
ARCHIVE_GAUGE = re.compile(
    r"- \(?(?:(\d+)\*)?hbar\*FieldStrength\[([BWG]), [^*]+\]\^2\*"
    + re.escape(MASS_LOG) + r"(?:\)/(\d+))?"
)
ARCHIVE_YUKAWA = re.compile(r"\+ \((3\*)?(Sqrt\[3\]\*)?hbar\*(.*)\)/(8|4|\(4\*ϵ\))")
LEPTON_BILINEAR = (
    "NCM[Bar[Field[e, Fermion, {Index[d$$2, Flavor]}, {}]], DiracProduct[Proj[-1]], "
    "Field[l, Fermion, {Index[d$$1, SU2L[fund]], Index[d$$1, Flavor]}, {}]]"
)
H_BAR = "Bar[Field[H, Scalar, {Index[d$$1, SU2L[fund]]}, {}]]"


def relative(actual, expected):
    return float(np.linalg.norm(np.asarray(actual) - expected) / max(np.linalg.norm(expected), 1e-100))


def fermion_gauge_matching(uv, eft, rows, sm, masses, scale):
    """Use heavy Dynkin indices, then check the UV-to-EFT1 slope and Matchete log."""
    d = int(uv["metadata"]["dF"])
    y = Fraction(uv["metadata"]["YF"])
    multiple = Fraction(2 if uv["metadata"]["MajoranaFermion"] else 4, 3)
    per_flavour = dict(zip(GAUGE, (multiple * d * y**2, multiple * Fraction(d * (d*d - 1), 12), 0)))
    shifts = {
        name: HBAR * sm[name]**3 * float(per_flavour[name]) * float(np.log(masses / scale).sum())
        for name in GAUGE
    }
    expected_log = {name: len(masses) * per_flavour[name] / 4 for name in GAUGE}
    native = dict.fromkeys(GAUGE, Fraction(0))
    names = {"B": "gY", "W": "g2", "G": "g3"}
    for term in rows:
        if "FieldStrength[" not in term or "Coupling[MF," not in term or "Field[" in term:
            continue
        match = ARCHIVE_GAUGE.fullmatch(term.strip())
        if match is None:
            raise ValueError(f"Unsupported pure-gauge Matchete threshold source: {term}")
        numerator, field, denominator = match.groups()
        native[names[field]] += Fraction(int(numerator or 1), int(denominator or 1))
    if native != expected_log:
        raise ValueError(f"Matchete gauge log differs from the heavy gauge trace: {native} vs {expected_log}")
    slopes = []
    for name in GAUGE:
        high = evaluate_inputform_expression(uv["report_betas"][name], sm)
        low = evaluate_inputform_expression(eft["report_betas"][name], sm)
        scale_beta = sm[name]**3
        slopes.append(abs((high - low) / scale_beta - len(masses) * float(per_flavour[name])))
    return shifts, {
        "fermion_gauge_RGBeta_scale_slope": float(max(slopes)),
        "fermion_gauge_Matchete_log": 0.0,
    }


def fermion_lepton_matching(tree_text, rows, ye, yukawas, masses, scale):
    """Match Ye using the signed Matchete coefficient and its one-mass kinetic integral."""
    tree = [term for term in split_matchete_sum(tree_text) if "Coupling[Ye," in term and "Proj[-1]" in term]
    ye_indices = "Coupling[Ye, {Index[d$$1, Flavor], Index[d$$2, Flavor]}, 0]"
    if tree != [f"- Bar[{ye_indices}]*{H_BAR}*{LEPTON_BILINEAR}"]:
        raise ValueError("Unexpected sign or routing of the native tree charged-lepton Yukawa")
    native = {}
    for term in rows:
        if "Coupling[Ye," not in term or "Proj[-1]" not in term or "hbar" not in term:
            continue
        match = ARCHIVE_YUKAWA.fullmatch(term.strip())
        if not match:
            raise ValueError(f"Unsupported charged-lepton matching term: {term}")
        triple, root3, body, denominator = match.groups()
        component = "log" if MASS_LOG in body else "pole" if denominator == "(4*ϵ)" else "finite"
        for name in yukawas:
            left = f"Coupling[{name}, {{Index[d$$1, Flavor], Index[d$$1, NFlavor]}}, 0]"
            right = left.replace("d$$1, Flavor", "d$$3, Flavor")
            y_e = ye_indices.replace("d$$1, Flavor", "d$$3, Flavor")
            insert = f"*{MASS_LOG}" if component == "log" else ""
            expected = f"Bar[{left}]*Bar[{y_e}]*{H_BAR}*{right}{insert}*{LEPTON_BILINEAR}"
            if body == expected and (name, component) not in native:
                native[name, component] = (bool(root3), bool(triple), denominator)
                break
        else:
            raise ValueError(f"Unexpected flavour contraction in the native charged-lepton term: {term}")

    logs = 2 * np.log(scale / masses)
    wave_constant = quad(lambda x: -(1 - x)*np.log(x), 0, 1, epsabs=1e-13)[0]
    finite_shift = np.zeros_like(ye, dtype=complex)
    integral_shift = np.zeros_like(ye, dtype=complex)
    for name, y in yukawas.items():
        root3 = native[name, "log"][0]
        expected = {"log": (root3, False, "4"), "pole": (root3, False, "(4*ϵ)"), "finite": (root3, True, "8")}
        if any(native[name, part] != coeff for part, coeff in expected.items()):
            raise ValueError(f"Unexpected {name} finite/pole/log coefficients in the charged-lepton threshold")
        weak_trace = np.sqrt(3.) if root3 else 1.
        finite_shift -= HBAR * weak_trace * ((y * (3 / 8 + logs / 4)) @ y.conj().T @ ye)
        integral_shift -= 0.5 * HBAR * weak_trace * ((y * (wave_constant + logs / 2)) @ y.conj().T @ ye)
    return finite_shift, {"fermion_Ye_Matchete_vs_kinetic_integral": relative(finite_shift, integral_shift)}


def scalar_matching(mass, q, sm, generators, scale):
    """Match the heavy scalar determinant and gauge traces in their joint mass basis."""
    squares, rotation = mass_eigenbasis(mass[HEAVY, HEAVY])
    portal = rotation.T @ q[HIGGS, HIGGS, HEAVY, HEAVY] @ rotation
    log_m = np.log(squares / scale**2)
    divided = np.array([[-b0bar(a, b, scale) for b in squares] for a in squares])
    dm = 0.5 * HBAR * np.einsum("ABaa,a->AB", portal, squares * (log_m - 1))
    pairing = np.einsum("ABab,CDab,ab->ABCD", portal, portal, divided, optimize=True)
    dq = 0.5 * HBAR * three_pairings(pairing)
    rotated = rotation.T @ generators[:, HEAVY, HEAVY] @ rotation
    weights = np.einsum("iab,iba,b->i", rotated, rotated, log_m, optimize=True).real
    dg = {"gY": float(HBAR * sm["gY"]**3 * weights[3] / 12),
          "g2": float(HBAR * sm["g2"]**3 * weights[:3].mean() / 12), "g3": 0.}
    return dm, dq, dg


def determinant_derivatives(mass, q, scale):
    """Independent derivatives of the high-precision heavy scalar potential along h0."""
    with mp.workdps(55):
        matrix = mp.matrix(mass[HEAVY, HEAVY].tolist())
        insertion = mp.matrix(q[0, 0, HEAVY, HEAVY].tolist()) / 2
        scale2 = mp.mpf(scale)**2

        def potential(x):
            spectra = mp.eigsy(matrix + x * insertion, eigvals_only=True)
            return sum(v*v * (mp.log(v / scale2) - mp.mpf("1.5")) for v in spectra) / (64 * mp.pi**2)

        step = mp.mpf("0.03")
        lo2, lo1, mid, hi1, hi2 = (potential(i * step) for i in (-2, -1, 0, 1, 2))
        first = (lo2 - 8*lo1 + 8*hi1 - hi2) / (12*step)
        second = (-lo2 + 16*lo1 - 30*mid + 16*hi1 - hi2) / (12*step**2)
        return float(2*first), float(4*second)


def scalar_threshold_audit(mass, q, sm, gauge, scale):
    """Check scale cancellation, determinant normalisation and scalar-basis covariance."""
    generators, _ = gauge
    dm, dq, dg = scalar_matching(mass, q, sm, generators, scale)
    m_reference, lambda_reference = determinant_derivatives(mass, q, scale)
    delta = np.eye(4)
    higgs_unit = three_pairings(np.einsum("ab,cd->abcd", delta, delta))
    checks = {
        "scalar_determinant_mH_squared": relative(dm[0, 0], m_reference),
        "scalar_determinant_lambdaH": relative(higgs_lambda(dq), lambda_reference),
        "scalar_threshold_mH_isotropy": relative(dm, np.trace(dm) / 4 * delta),
        "scalar_threshold_lambdaH_invariant": relative(dq, higgs_lambda(dq) * higgs_unit),
    }

    step = 0.23
    plus = scalar_matching(mass, q, sm, generators, scale*np.exp(step))
    minus = scalar_matching(mass, q, sm, generators, scale*np.exp(-step))
    high_sm, high_m, high_q = beta(sm, mass, q, gauge)
    low = sm_weinberg_beta(gY=sm["gY"], g2_value=sm["g2"], g3=sm["g3"], lambdaH_value=sm["lambdaH"],
                           ye=sm["ye"], yu=sm["yu"], yd=sm["yd"], K=np.zeros((3, 3)))
    trace_y = sum(weight * np.vdot(sm[name], sm[name]).real for name, weight in (("ye", 1), ("yu", 3), ("yd", 3)))
    low_m = mass[HIGGS, HIGGS] * (6*sm["lambdaH"] + 2*trace_y - 4.5*sm["g2"]**2 - 1.5*sm["gY"]**2)
    dg_dt = np.array([(plus[2][name] - minus[2][name]) / (2*step) for name in GAUGE])
    checks.update({
        "scalar_mH_squared_scale_slope": relative((plus[0] - minus[0]) / (2*step),
                                                   HBAR*(low_m - high_m[HIGGS, HIGGS])),
        "scalar_lambdaH_scale_slope": relative((plus[1] - minus[1]) / (2*step),
                                               HBAR*(low[3]*higgs_unit - high_q[HIGGS, HIGGS, HIGGS, HIGGS])),
        "scalar_gauge_scale_slope": relative(dg_dt, HBAR*(np.asarray(low[:3]) - [high_sm[name] for name in GAUGE])),
        "scalar_Yukawa_beta_continuity": max(relative(value, high_sm[name])
                                             for name, value in zip(("ye", "yu", "yd"), low[4:7])),
    })

    rotation = np.eye(len(mass))
    rng = np.random.default_rng(291)
    rotation[HEAVY, HEAVY] = np.linalg.qr(rng.normal(size=mass[HEAVY, HEAVY].shape))[0]
    rotated_q = np.einsum("ai,bj,ck,dl,ijkl->abcd", rotation, rotation, rotation, rotation, q, optimize=True)
    rotated = scalar_matching(rotation @ mass @ rotation.T, rotated_q, sm,
                               rotation @ generators @ rotation.T, scale)
    degenerate = mass.copy()
    degenerate[HEAVY, HEAVY] = scale**2 * np.eye(len(mass) - 4)
    equal_dm, equal_dq, equal_dg = scalar_matching(degenerate, q, sm, generators, scale)
    expected_dm = -0.5 * HBAR * scale**2 * np.trace(q[HIGGS, HIGGS, HEAVY, HEAVY], axis1=-2, axis2=-1)
    checks.update({
        "scalar_mH_squared_basis_covariance": relative(rotated[0], dm),
        "scalar_lambdaH_basis_covariance": relative(rotated[1], dq),
        "scalar_gauge_basis_covariance": max(abs(rotated[2][name] - dg[name]) / (HBAR*sm[name]**3) for name in GAUGE),
        "equal_mass_scalar_mH_constant": relative(equal_dm, expected_dm),
        "equal_mass_scalar_lambdaH_zero": float(np.linalg.norm(equal_dq)),
        "equal_mass_scalar_gauge_zero": max(abs(value) for value in equal_dg.values()),
    })
    above = float(np.trace(mass[HIGGS, HIGGS]) / 4)
    shift = float(np.trace(dm) / 4)
    dlambda = higgs_lambda(dq)
    below = {**sm, **{name: sm[name] + dg[name] for name in GAUGE}, "lambdaH": sm["lambdaH"] + dlambda}
    return below, {
        "finite_shift_below_minus_above": {"mH_squared_GeV2": shift, "lambdaH": dlambda, **dg},
        "mH_squared_above_GeV2": above,
        "mH_squared_below_GeV2": above + shift,
    }, checks

# scalar_cw_batch3 reference
FORMAT='t3-scalar-cw-Higgs-potential-MSbar-common-MS-batch3-v1'


def _finite_real(a, name, *, shape=None):
    x=np.asarray(a)
    if shape is not None and x.shape!=shape:
        raise ValueError(f'{name}: shape {x.shape} expected {shape}')
    if not np.isfinite(x).all() or np.max(abs(x.imag))>1e-12*max(1.,float(np.max(abs(x.real)))):
        raise ValueError(f'{name}: nonfinite/non-real input')
    return np.asarray(x.real,dtype=float)


def fprime(m2:float,mu2:float)->float:
    if not np.isfinite([m2,mu2]).all() or m2<=0 or mu2<=0:
        raise ValueError('Positive finite squared masses/scales required')
    return 2*m2*(log(m2/mu2)-1.)


def divided_fprime(a:float,b:float,mu2:float)->float:
    """Stable divided difference of f'(x)=2x(log(x/mu2)-1)."""
    if not np.isfinite([a,b,mu2]).all() or min(a,b,mu2)<=0:
        raise ValueError('Positive finite squared masses/scales required')
    m=(a+b)/2
    d=(a-b)/(a+b)
    if abs(d)<1e-3:
        d2=d*d
        # ((1+d)ln(1+d)-(1-d)ln(1-d))/(2d)-1
        corr=-(d2/6+d2*d2/20+d2**3/42+d2**4/72)
    else:
        corr=((1+d)*log1p(d)-(1-d)*log1p(-d))/(2*d)-1.
    return 2*(log(m/mu2)+corr)


def _sym4(x:np.ndarray)->np.ndarray:
    """Symmetrise last four indices; channel and channel-pair axes unchanged."""
    return sum((x.transpose(tuple(range(x.ndim-4))+tuple(x.ndim-4+i for i in p))
                for p in permutations(range(4))),np.zeros_like(x))/24.


def higgs_quartic_reference()->np.ndarray:
    """Source real Higgs convention: V4=lambdaH*(H^dag H)^2/2.

    H=(h0+i h1,h2+i h3)/sqrt(2), so lambda4^H is the sum of
    Kronecker-delta pairings. Do not confuse with lambdaH*(H^dag H)^2.
    """
    eye=np.eye(4)
    return (np.einsum('ij,kl->ijkl',eye,eye)+
            np.einsum('ik,jl->ijkl',eye,eye)+
            np.einsum('il,jk->ijkl',eye,eye))


def one_loop_higgs_potential(mass_squared:np.ndarray, full_quartic:np.ndarray,
                             mu_s:float, *, channels:np.ndarray|None=None,
                             names:tuple[str,...]|None=None) -> dict:
    """Compute delta(mH^2)_ij and delta(lambda4)_ijkl, including all channels.

    Output is conditional on the FULL original EFT1 potential's source/Weyl
    frame identification. The source no-factorial fourth derivative is assumed.
    No SM gauge matching, C5 matching or external wavefunction correction
    is invented here. Those require distinct one-loop diagrams.
    """
    m=_finite_real(mass_squared,'heavy Hessian')
    if m.ndim!=2 or m.shape[0]!=m.shape[1] or m.shape[0]<2:
        raise ValueError('Require complete two-multiplet real heavy Hessian')
    n=len(m)
    q=_finite_real(full_quartic,'full real scalar quartic',shape=(n+4,)*4)
    if not np.allclose(m,m.T,atol=1e-7,rtol=1e-11):
        raise ValueError('Heavy Hessian is not symmetric')
    if not np.allclose(q,q.transpose(1,0,2,3),atol=1e-10,rtol=1e-10) or not np.allclose(q,q.transpose(0,2,1,3),atol=1e-10,rtol=1e-10) or not np.allclose(q,q.transpose(0,1,3,2),atol=1e-10,rtol=1e-10):
        raise ValueError('Quartic is not fully symmetric')
    if not (np.isfinite(mu_s) and mu_s>0):
        raise ValueError('Invalid common scalar scale')
    eig,U=np.linalg.eigh(m)
    if eig[0]<=0:
        raise ValueError('Tachyonic heavy scalar eigenstate')
    if channels is None:
        cq=q[np.newaxis]
        labels=('total_full_quartic',)
    else:
        cq=_finite_real(channels,'quartic channels')
        if cq.ndim!=5 or cq.shape[1:]!=q.shape:
            raise ValueError('Quartic channel tensor dimensions incorrect')
        labels=tuple(names or ())
        if len(labels)!=len(cq) or len(set(labels))!=len(labels) or not labels:
            raise ValueError('Unique quartic names required')
        if not np.allclose(cq.sum(axis=0),q,atol=1e-11,rtol=1e-10):
            raise ValueError('Quartic channels do not sum to the source quartic')
    # At fixed heavy background, only HHSS vertices contribute to h^2/h^4.
    hhss=cq[:,:4,:4,4:,4:]
    rotated=np.einsum('rijab,ac,bd->rijcd',hhss,U,U,optimize=True)
    if not np.allclose(rotated,rotated.swapaxes(-1,-2),atol=1e-9,rtol=1e-10):
        raise ValueError('Mass-eigenbasis HHSS coupling is not real symmetric')
    fp=np.array([fprime(float(x),mu_s*mu_s) for x in eig],float)
    dd=np.array([[divided_fprime(float(x),float(y),mu_s*mu_s) for y in eig] for x in eig],float)
    # Trace expansion: V_1^(2) = [sum_a f'(m2_a)*Q_ijaa] h_i h_j /(128pi²).
    # Hence delta mH²_ij = [sum_a f'(m2_a)*Q_ijaa] /(64pi²).
    md=np.einsum('a,rijaa->rij',fp,rotated,optimize=True)/(64*pi*pi)
    # V_1^(4) = sum_ab f'[ma2,mb2]*Q_ijab*Q_klba h_i h_j h_k h_l/(512pi²).
    # lambda4 is the FULL fourth derivative, i.e. 24 times its sym coefficient.
    raw=np.einsum('ab,rijab,sklab->rsijkl',dd,rotated,rotated,optimize=True)
    qd=_sym4(raw)*(24/(512*pi*pi))
    md_total=md.sum(axis=0)
    qd_total=qd.sum(axis=(0,1))
    ref=higgs_quartic_reference()
    dlam=float(np.vdot(ref,qd_total).real/np.vdot(ref,ref).real)
    lres=float(np.linalg.norm(qd_total-dlam*ref)/max(np.linalg.norm(qd_total),1e-100))
    mbar=float(np.trace(md_total)/4)
    mres=float(np.linalg.norm(md_total-mbar*np.eye(4))/max(np.linalg.norm(md_total),1e-100))
    channel_lambdas=np.einsum('ijkl,rsijkl->rs',ref,qd,optimize=True)/np.vdot(ref,ref)
    if not np.allclose(channel_lambdas.sum(),dlam,rtol=1e-10,atol=1e-14):
        raise AssertionError('Source-resolved one-loop quartic shift does not close')
    if not np.allclose(md_total,md.sum(axis=0),rtol=1e-10,atol=1e-14):
        raise AssertionError('Source-resolved mass threshold does not close')
    return {'format':FORMAT,'mass2_gev2':eig,'mass_eigenvectors':U,
            'higgs_mass2_channel_shifts_gev2':md,
            'higgs_mass2_shift_gev2':md_total,
            'higgs_quartic_channel_pairs':qd,
            'higgs_quartic_shift_tensor':qd_total,
            'delta_lambdaH_source_convention':dlam,
            'delta_mH_squared_source_convention_gev2':mbar,
            'quartic_projected_channel_pairs':channel_lambdas,
            'quartic_singlet_residual':lres,
            'quadratic_singlet_residual':mres,
            'channel_names':labels,
            'num_heavy_real_modes':n,
            'common_scalar_threshold_gev':float(mu_s),
            'scheme':'MSbar','unbroken_phase':True,
            'physical_source_normalization_certified':False,
            'C5_one_loop_matching_changed':False}
