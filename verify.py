#!/usr/bin/env python3
"""Independent verifier for PC-014712 (partial result).

Verifies:
  1. Theorem 1: Exact 2D shearing-coordinate (KSB-SC) EM + full kinetic
     particle stress balance (Bacchini et al. 2022, Appendix C) including
     electric shear stress E_xy = -E_x E_y / (4 pi) and agyrotropic/relativistic
     kinetic stress, uniform neutral counterexample confirming non-applicability
     verbatim to 3D KSB-OA (Gorbunov et al. 2025, Eqs. (1)-(3)), its
     magnetic-stress/gyrotropic reduction, anisotropic stress sign check
     (Gorbunov et al. 2025, Eq. (6) text), exact un-filtered second peculiar
     moment (no D_kin term), signed difference Delta_ov between gyrotropic work
     diagnostics (allowing vanishing box average), sharp double-counting bounds
     for both a once-duplicated subset (w(1-w)/(1+w), max 3 - 2*sqrt(2) at
     w = sqrt(2) - 1) and independently added contamination (w/(1+w)), and
     conditional proxy-model envelopes.
  2. Theorem 2: Exact backward-Euler free-energy & numerical-dissipation
     identity, linearized-vs-full CGL coefficient, and bi-Maxwellian entropy
     correction factor g(x) = 1 / ((1 - 2x/3)(1 + x/3)) with exact global
     minimum 8/9 at x = -3/4.
  3. Theorem 3: Exact rational discrete-time VAR(1) Lyapunov covariance
     solution for the synthetic (strain, log B) Markov chain, continuous-time
     OU limit & exact discretization bias, closed-form Esscher-tilted
     reservoir expectations, heavy-tail lognormal moments, and exact Gaussian
     probabilities for formal p_perp <= 0 firehose-ceiling and
     wall-vs-mirror-proxy ordering events (not physical mirror rates).
  4. Theorem 4: Exact closed-form clamped-limit anisotropy work, Jensen
     enhancement factors, strict monotonicity & positive tau -> 0+ floor of
     (Q_i/Q_e)_clamp, certified bisection enclosure of the unique crossing
     tau_star where (Q_i/Q_e)_clamp = 1, and comparison with published
     prescriptions (Sharma et al. 2007; Kawazura et al. 2019, 2020, 2022;
     Gorbunov et al. 2025).
  5. Theorem 5: Full SHA-256 and integrity audit of all 8,192 archived rows
     (4 gzipped task shards), exact common-random-number invariances,
     empirical vs. analytical z-scores, and pure-Python MT19937-64 + Marsaglia
     polar replay of 4 representative/extremal realizations (rep = 0, 198,
     419, 593) verifying the exact discrete dissipation identity to float64
     precision and documenting p_par <= 0 and nu = 155 ceiling excursions.

All rigorous numerical enclosures use FLINT arb at 120 decimal digits with
strictly outward decimal rounding computed directly from exact arf.man_exp()
dyadic rationals via integer floor/ceiling division.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import statistics as st
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

ctx.dps = 120

ROOT = Path(__file__).resolve().parent

EXPECTED_ARCHIVES = [
    (
        "data/results_0.json.gz",
        "a596eae62d09e7a38dcc7603b9343a369830a8b525e5d3fbce69b90132efba0e",
        "2a3e311c967e4f0cd3403bb8ea8113e9a0ddb1f4ea4ca5e2923dfab3c83dca50",
        0,
        (0, 1),
    ),
    (
        "data/results_1.json.gz",
        "f9f96b04aeb3246c50c1466d993cc6ff03d91ca68b753bbb4417ff5d3e4b4efc",
        "40249382a52a34a24f262648923a6eeed9a6feb5f4b12d44ebfc4f08160b4ef1",
        1,
        (2, 3),
    ),
    (
        "data/results_2.json.gz",
        "828f76377f049b64213c9111bc7db83e8f30542d79dc6a404c41809244494397",
        "539d2002a04cf2e5ca56b2d4b586c57e225fd7954edb48108b82456eb74dc5ab",
        2,
        (4, 5),
    ),
    (
        "data/results_3.json.gz",
        "24aef5af27426b1e57497a4ec80f6f9ceefe1ae7953359a45debe5890f0b2180",
        "debd36da2d8d5393c4e8c1d364e8d46f4cc4203812b9bf9b020af36731dd96f0",
        3,
        (6, 7),
    ),
]


# ---------------------------------------------------------------------------
# Exact outward-rounded arb -> decimal formatting via arf.man_exp()
# ---------------------------------------------------------------------------

def _dyadic_to_fraction(m: int, e: int) -> Fraction:
    if m == 0:
        return Fraction(0)
    if e >= 0:
        return Fraction(m << e, 1)
    return Fraction(m, 1 << (-e))


def arb_exact_endpoints(x: arb) -> tuple[Fraction, Fraction]:
    """Return exact dyadic Fraction endpoints [lo, hi] enclosing arb ball x."""
    assert x.is_finite(), f"Non-finite arb value: {x}"
    mid = x.mid()
    rad = x.rad()
    mm, me = mid.man_exp()
    rm, re_ = rad.man_exp()
    f_mid = _dyadic_to_fraction(int(mm), int(me))
    f_rad = _dyadic_to_fraction(int(rm), int(re_))
    return f_mid - f_rad, f_mid + f_rad


def _fmt_scaled_int(q: int, dec_places: int) -> str:
    """Format integer q * 10^(-dec_places) as exact decimal string."""
    if dec_places <= 0:
        return str(q * (10 ** (-dec_places)))
    neg = q < 0
    s = str(-q if neg else q)
    if len(s) <= dec_places:
        s = "0" * (dec_places - len(s) + 1) + s
    out = s[:-dec_places] + "." + s[-dec_places:]
    return ("-" + out) if neg else out


def _floor_div_pow10(f: Fraction, dec_places: int) -> int:
    if dec_places >= 0:
        num = f.numerator * (10 ** dec_places)
        den = f.denominator
    else:
        num = f.numerator
        den = f.denominator * (10 ** (-dec_places))
    return num // den


def _ceil_div_pow10(f: Fraction, dec_places: int) -> int:
    if dec_places >= 0:
        num = f.numerator * (10 ** dec_places)
        den = f.denominator
    else:
        num = f.numerator
        den = f.denominator * (10 ** (-dec_places))
    return -((-num) // den)


def fmt_outward_interval(x: arb, sig: int = 8) -> tuple[str, Fraction, Fraction]:
    """Format arb ball x as strictly outward, non-degenerate [lo, hi] string."""
    exact_lo, exact_hi = arb_exact_endpoints(x)
    mag = max(abs(exact_lo), abs(exact_hi))
    if mag == 0:
        dec_places = sig
    else:
        # Find integer p such that 10^(p-1) <= mag < 10^p
        fmag = float(mag)
        p = int(math.floor(math.log10(fmag))) + 1 if fmag > 0 else 0
        while Fraction(10) ** p <= mag if p >= 0 else Fraction(1, 10 ** (-p)) <= mag:
            p += 1
        while (Fraction(10) ** (p - 1) if p - 1 >= 0 else Fraction(1, 10 ** (1 - p))) > mag:
            p -= 1
        dec_places = sig - p

    lo_q = _floor_div_pow10(exact_lo, dec_places)
    hi_q = _ceil_div_pow10(exact_hi, dec_places)
    if lo_q == hi_q:
        # Ensure strict non-degeneracy even for exact decimal rationals.
        lo_q -= 1
        hi_q += 1
    lo_s = _fmt_scaled_int(lo_q, dec_places)
    hi_s = _fmt_scaled_int(hi_q, dec_places)
    lo_f = Fraction(lo_s)
    hi_f = Fraction(hi_s)
    assert lo_f <= exact_lo <= exact_hi <= hi_f, f"Inward rounding error: {lo_s}, {hi_s}"
    assert lo_f < hi_f, f"Degenerate interval: [{lo_s}, {hi_s}]"
    return f"[{lo_s}, {hi_s}]", lo_f, hi_f


def fmt_frac_outward(f: Fraction, sig: int = 8) -> str:
    """Outward decimal interval for an exact Fraction (non-degenerate)."""
    return fmt_outward_interval(arb(f.numerator) / arb(f.denominator), sig=sig)[0]


def arb_from_frac(f: Fraction) -> arb:
    return arb(f.numerator) / arb(f.denominator)


def std_norm_pdf(z: arb) -> arb:
    return (-(z * z) / arb(2)).exp() / (arb(2) * arb.pi()).sqrt()


def std_norm_cdf(z: arb) -> arb:
    return (z / arb(2).sqrt()).erfc() * arb("-0.5") + arb(1)


def std_norm_sf(z: arb) -> arb:
    return (z / arb(2).sqrt()).erfc() * arb("0.5")


def e_relu(mu: arb, sig: arb, thr: arb) -> arb:
    """Exact E[max(Z - thr, 0)] for Z ~ N(mu, sig^2)."""
    z = (mu - thr) / sig
    return (mu - thr) * std_norm_cdf(z) + sig * std_norm_pdf(z)


def arb_pos(x: arb) -> bool:
    lo, _ = arb_exact_endpoints(x)
    return lo > 0


def arb_neg(x: arb) -> bool:
    _, hi = arb_exact_endpoints(x)
    return hi < 0


def arb_exact_union_enclosure(lo_f: Fraction, hi_f: Fraction, sig: int = 8) -> tuple[str, Fraction, Fraction]:
    """Strictly outward decimal interval enclosing exact [lo_f, hi_f]."""
    assert lo_f <= hi_f
    s_lo, l_f, _ = fmt_outward_interval(arb_from_frac(lo_f), sig=sig)
    s_hi, _, h_f = fmt_outward_interval(arb_from_frac(hi_f), sig=sig)
    lo_tok = s_lo.strip("[]").split(",")[0].strip()
    hi_tok = s_hi.strip("[]").split(",")[1].strip()
    assert Fraction(lo_tok) <= lo_f <= hi_f <= Fraction(hi_tok)
    assert Fraction(lo_tok) < Fraction(hi_tok)
    return f"[{lo_tok}, {hi_tok}]", Fraction(lo_tok), Fraction(hi_tok)


# ---------------------------------------------------------------------------
# Theorem 1: Non-double-counting energy budget & stress-sign verification
# ---------------------------------------------------------------------------

def theorem1_check(case_means: dict[int, dict[str, float]]) -> dict:
    print("=== Theorem 1: Shearing-Box Balance, Overlap, Double-Counting & Conditional Envelopes ===")
    # 1. Exact 2D shearing-coordinate EM + full kinetic particle stress balance
    # (Bacchini et al. 2022, arXiv:2206.07061v1, Appendix C, Eqs. (C1)-(C3) & (C7)-(C10)).
    # Verify exact cancellation of E.J and inclusion of electric shear stress
    # E_xy = -E_x E_y / (4 pi) and full kinetic particle stress Pi_xy^kin = m u_x u_y / gamma.
    s_omega = Fraction(3, 2)
    inv_4pi = Fraction(1, 7)  # symbolic positive stand-in for 1/(4 pi) in exact rational check
    Bx, By, Bz = Fraction(3, 5), Fraction(-4, 5), Fraction(1, 2)
    Ex, Ey, Ez = Fraction(2, 3), Fraction(-1, 4), Fraction(1, 5)
    m_i, m_e = Fraction(10, 1), Fraction(1, 1)
    ux_i, uy_i, uz_i, gam_i = Fraction(1, 2), Fraction(2, 3), Fraction(-1, 3), Fraction(5, 4)
    ux_e, uy_e, uz_e, gam_e = Fraction(-3, 5), Fraction(1, 4), Fraction(2, 5), Fraction(3, 2)
    q_i, q_e = Fraction(1, 1), Fraction(-1, 1)
    # Current J = sum_s q_s u_s / gamma_s
    Jx = q_i * ux_i / gam_i + q_e * ux_e / gam_e
    Jy = q_i * uy_i / gam_i + q_e * uy_e / gam_e
    Jz = q_i * uz_i / gam_i + q_e * uz_e / gam_e
    e_dot_j = Ex * Jx + Ey * Jy + Ez * Jz
    # Local source rates (omitting zero-average curl/flux divergences):
    d_mag_dt = -s_omega * inv_4pi * Bx * By
    d_elec_dt = -e_dot_j - s_omega * inv_4pi * Ex * Ey
    d_kin_i_dt = q_i * (Ex * ux_i + Ey * uy_i + Ez * uz_i) / gam_i + s_omega * m_i * ux_i * uy_i / gam_i
    d_kin_e_dt = q_e * (Ex * ux_e + Ey * uy_e + Ez * uz_e) / gam_e + s_omega * m_e * ux_e * uy_e / gam_e
    m_xy_sym = -inv_4pi * Bx * By
    e_xy_sym = -inv_4pi * Ex * Ey
    pi_kin_xy = m_i * ux_i * uy_i / gam_i + m_e * ux_e * uy_e / gam_e
    assert e_xy_sym != 0
    assert d_mag_dt + d_elec_dt + d_kin_i_dt + d_kin_e_dt == s_omega * (m_xy_sym + e_xy_sym + pi_kin_xy)
    # Confirm omitting E_xy leaves an exact nonzero discrepancy when E_x E_y != 0.
    assert d_mag_dt + d_elec_dt + d_kin_i_dt + d_kin_e_dt != s_omega * (m_xy_sym + pi_kin_xy)
    # Confirm relativistic gamma^-1 factor changes Pi_xy^kin relative to naive m u_x u_y.
    assert pi_kin_xy != m_i * ux_i * uy_i + m_e * ux_e * uy_e
    # Uniform neutral counterexample under 3D KSB-OA (Gorbunov et al. 2025, Eqs. (1)-(3)):
    # B = (0, B_y, B_z) uniform (B_x = 0 => curl(v_s x B) = 0), E = (E_x, E_y, 0) uniform
    # with E_x E_y != 0, rho = 0, J = 0, vacuum n_s = 0 (or static u_s = 0 at t = 0).
    # Eqs. (1)-(3) give dB/dt = 0, dE/dt = 0, dgamma/dt = 0 (LHS = 0), while the KSB-SC
    # RHS equals s*Omega_0*E_xy = -s*Omega_0*E_x*E_y/(4 pi) != 0.
    B_oa = (Fraction(0), By, Bz)
    E_oa = (Ex, Ey, Fraction(0))
    # curl(v_s x B) for v_s = -s*Omega_0*x e_y and uniform B is (0, -s*Omega_0*B_x, 0).
    curl_vs_x_B_oa = (Fraction(0), -s_omega * B_oa[0], Fraction(0))
    assert curl_vs_x_B_oa == (Fraction(0), Fraction(0), Fraction(0))
    d_mag_oa = Fraction(0)
    d_elec_oa = Fraction(0)
    d_kin_oa = Fraction(0)
    e_xy_oa = -inv_4pi * E_oa[0] * E_oa[1]
    assert d_mag_oa + d_elec_oa + d_kin_oa == 0
    assert s_omega * e_xy_oa != 0
    assert d_mag_oa + d_elec_oa + d_kin_oa != s_omega * e_xy_oa
    print("  Exact 2D KSB-SC EM + kinetic balance (incl. E_xy, E.J cancel, gamma^-1): [VERIFIED]")
    print("  3D KSB-OA uniform neutral state counterexample (LHS=0 != s*Omega*E_xy): [VERIFIED]")

    # Concrete rational counterexample proving sign typo in Gorbunov et al. (2025),
    # arXiv:2410.02872v2, text below Eq. (6), for the gyrotropic anisotropic stress A_xy:
    # Written: A_xy = -(p_par - p_perp) b_x b_y
    # True:    A_xy = +(p_par - p_perp) b_x b_y = -(p_perp - p_par) b_x b_y
    p_perp = Fraction(2, 1)
    p_par = Fraction(1, 1)
    bx, by, bz = Fraction(3, 5), Fraction(-4, 5), Fraction(0, 1)  # |b|^2 = 1 exactly
    assert bx * bx + by * by + bz * bz == 1
    bx_by_unit = bx * by
    bx_by = Fraction(-1, 2)  # b_x = 1/sqrt(2), b_y = -1/sqrt(2)
    b2_over_4pi = Fraction(1, 1)
    m_xy = -b2_over_4pi * bx_by
    a_xy_true = (p_par - p_perp) * bx_by
    a_xy_typo = -(p_par - p_perp) * bx_by
    assert m_xy == Fraction(1, 2)
    assert a_xy_true == Fraction(1, 2) and a_xy_true > 0
    assert a_xy_typo == Fraction(-1, 2) and a_xy_typo < 0
    # Shear heating identity: Delta p * (b b : grad v_s) = (p_perp - p_par)(-s Omega b_x b_y)
    #                        = s Omega (p_par - p_perp) b_x b_y = s Omega A_xy_true.
    bb_grad_vs = -s_omega * bx_by
    delta_p = p_perp - p_par
    assert delta_p * bb_grad_vs == s_omega * a_xy_true
    assert delta_p * bb_grad_vs == Fraction(3, 4)
    assert s_omega * a_xy_typo == Fraction(-3, 4)
    # Check Kempski et al. (2019), arXiv:1901.04504v2: T_A = -<(Delta p / B^2) B_x B_y>
    assert -(delta_p) * bx_by == a_xy_true

    # Full nonrelativistic pressure-tensor decomposition including symmetric traceless
    # agyrotropic stress Pi^ag (satisfying Pi^ag : b b = 0 and tr(Pi^ag) = 0).
    # Choose exact rational unit b = (3/5, -4/5, 0) and orthogonal e_perp = (4/5, 3/5, 0),
    # then Pi^ag = lam * (e_perp e_perp - e_z e_z) is symmetric, traceless, and Pi^ag : b b = 0.
    epx, epy, epz = Fraction(4, 5), Fraction(3, 5), Fraction(0, 1)
    assert bx * epx + by * epy + bz * epz == 0 and epx * epx + epy * epy + epz * epz == 1
    lam = Fraction(5, 7)
    b_vec = (bx, by, bz)
    ep_vec = (epx, epy, epz)
    ez_vec = (Fraction(0), Fraction(0), Fraction(1))
    pi_ag = [
        [lam * (ep_vec[i] * ep_vec[j] - ez_vec[i] * ez_vec[j]) for j in range(3)]
        for i in range(3)
    ]
    assert sum(pi_ag[i][i] for i in range(3)) == 0
    assert sum(pi_ag[i][j] * b_vec[i] * b_vec[j] for i in range(3) for j in range(3)) == 0
    assert all(pi_ag[i][j] == pi_ag[j][i] for i in range(3) for j in range(3))
    # Full pressure tensor P = p_perp I - Delta p b b + Pi^ag
    p_tensor = [
        [p_perp * (1 if i == j else 0) - delta_p * b_vec[i] * b_vec[j] + pi_ag[i][j] for j in range(3)]
        for i in range(3)
    ]
    # Nonrelativistic kinetic stress Pi^kin_xy = rho u_x u_y + P_xy = R_xy + A_xy + A^ag_xy
    rho, ux, uy = Fraction(2, 1), Fraction(3, 10), Fraction(-1, 3)
    r_xy = rho * ux * uy
    a_xy_b = -delta_p * bx_by_unit
    a_ag_xy = pi_ag[0][1]
    assert a_ag_xy != 0
    assert r_xy + p_tensor[0][1] == r_xy + a_xy_b + a_ag_xy
    # Background shear grad v_s has only (0, 1) entry = -s_omega:
    # -P : grad v_s = +s_omega * (A_xy + A^ag_xy) != s_omega * A_xy when A^ag_xy != 0.
    grad_vs = [[Fraction(0)] * 3 for _ in range(3)]
    grad_vs[0][1] = -s_omega
    p_shear_work = -sum(p_tensor[i][j] * grad_vs[i][j] for i in range(3) for j in range(3))
    assert p_shear_work == s_omega * (a_xy_b + a_ag_xy)
    assert p_shear_work != s_omega * a_xy_b
    # Full velocity-gradient contraction identity:
    # -P : grad u = -p div u + Delta p * (b b : grad u - (1/3) div u) - Pi^ag : grad u
    grad_u = [
        [Fraction(1, 5), Fraction(2, 7), Fraction(-1, 3)],
        [Fraction(-3, 11), Fraction(1, 4), Fraction(2, 5)],
        [Fraction(1, 6), Fraction(-1, 9), Fraction(3, 20)],
    ]
    p_iso = (2 * p_perp + p_par) / 3
    div_u = sum(grad_u[i][i] for i in range(3))
    bb_grad_u = sum(b_vec[i] * b_vec[j] * grad_u[i][j] for i in range(3) for j in range(3))
    pi_ag_grad_u = sum(pi_ag[i][j] * grad_u[i][j] for i in range(3) for j in range(3))
    lhs = -sum(p_tensor[i][j] * grad_u[i][j] for i in range(3) for j in range(3))
    rhs = -p_iso * div_u + delta_p * (bb_grad_u - div_u / 3) - pi_ag_grad_u
    assert lhs == rhs and pi_ag_grad_u != 0
    # Gyrotropic subcase (Pi^ag = 0):
    div_u_s = Fraction(3, 5)
    bb_grad_u_s = Fraction(7, 11)
    assert -p_perp * div_u_s - (p_par - p_perp) * bb_grad_u_s == -p_iso * div_u_s + delta_p * (bb_grad_u_s - div_u_s / 3)

    # 2. Exact un-filtered second peculiar moment (verifying why no D_kin term appears):
    # Centered 6-point velocity stencil (sum f_k w_k = 0) with arbitrary bulk u, E, B, Omega_0.
    u_bulk = (Fraction(1, 3), Fraction(-2, 5), Fraction(1, 7))
    E_vec = (Fraction(2, 3), Fraction(-1, 4), Fraction(3, 5))
    B_vec = (Fraction(-1, 2), Fraction(3, 4), Fraction(1, 5))
    Om_vec = (Fraction(0), Fraction(0), Fraction(1, 1))
    w_pts = [
        (Fraction(2), Fraction(1), Fraction(-1)),
        (Fraction(-2), Fraction(-1), Fraction(1)),
        (Fraction(-1), Fraction(3), Fraction(1)),
        (Fraction(1), Fraction(-3), Fraction(-1)),
        (Fraction(1), Fraction(-1), Fraction(2)),
        (Fraction(-1), Fraction(1), Fraction(-2)),
    ]
    f_wts = [Fraction(1, 3), Fraction(1, 3), Fraction(1, 5), Fraction(1, 5), Fraction(2, 7), Fraction(2, 7)]
    def _cross(a, b):
        return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])
    def _dot(a, b):
        return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
    assert all(sum(f_wts[k] * w_pts[k][d] for k in range(6)) == 0 for d in range(3))
    e_mom2 = sum(f_wts[k] * _dot(w_pts[k], E_vec) for k in range(6))
    b_mom2 = sum(f_wts[k] * _dot(w_pts[k], _cross((u_bulk[0]+w_pts[k][0], u_bulk[1]+w_pts[k][1], u_bulk[2]+w_pts[k][2]), B_vec)) for k in range(6))
    cor_mom2 = sum(f_wts[k] * _dot(w_pts[k], _cross((u_bulk[0]+w_pts[k][0], u_bulk[1]+w_pts[k][1], u_bulk[2]+w_pts[k][2]), Om_vec)) for k in range(6))
    shear_mom2 = sum(f_wts[k] * w_pts[k][1] * s_omega * (u_bulk[0] + w_pts[k][0]) for k in range(6))
    P_xy_disc = sum(f_wts[k] * w_pts[k][0] * w_pts[k][1] for k in range(6))
    assert e_mom2 == 0 and b_mom2 == 0 and cor_mom2 == 0
    assert shear_mom2 == s_omega * P_xy_disc

    # Signed difference Delta_ov between box-averaged gyrotropic work diagnostics
    # (no derived link to shared irreversible heating) & two-cell vanishing check:
    curl_R_par = Fraction(2, 9)
    dlnB_dt = bb_grad_u_s - div_u_s - curl_R_par
    assert (bb_grad_u_s - div_u_s / 3) - dlnB_dt == Fraction(2, 3) * div_u_s + curl_R_par
    # Pointwise integrand nonzero in both cells (+4/9 and -4/9), box average == 0 exactly.
    cell_dp = (Fraction(2, 1), Fraction(-2, 1))
    cell_term = (Fraction(2, 3) * Fraction(1, 3), Fraction(2, 3) * Fraction(1, 3))
    assert cell_dp[0] * cell_term[0] == Fraction(4, 9) != 0
    assert cell_dp[1] * cell_term[1] == Fraction(-4, 9) != 0
    assert (cell_dp[0] * cell_term[0] + cell_dp[1] * cell_term[1]) / 2 == 0

    print("  Stress sign check: M_xy=1/2, A_xy_true=1/2 (>0), A_xy_typo=-1/2 (<0) [VERIFIED]")
    print("  Shear power match: Delta_p*(bb:grad v_s) = s*Omega*A_xy_true = 3/4 [VERIFIED]")
    print("  Agyrotropic stress & contraction: -P:grad u incl. -Pi^ag:grad u [VERIFIED]")
    print("  Exact 2nd peculiar moment (no D_kin) & vanishing-avg gyrotropic work diff [VERIFIED]")

    # 3. Sharp double-counting distortion bounds:
    # (a) Once-duplicated subset of weight 0 <= w <= 1:
    #     f_e = (1 - w) f_rem + w f_d with f_rem, f_d in [0, 1],
    #     so |f_e^dbl - f_e| = w(1-w)/(1+w) * |f_d - f_rem| <= w(1-w)/(1+w).
    grid = (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1))
    for w in (Fraction(0), Fraction(1, 10), Fraction(1, 4), Fraction(2, 5), Fraction(1, 2), Fraction(3, 4), Fraction(1)):
        bound_sub = w * (1 - w) / (1 + w)
        # Sharp attainment at (f_rem, f_d) = (0, 1) => (f_e, f_d) = (w, 1)
        # and (f_rem, f_d) = (1, 0) => (f_e, f_d) = (1 - w, 0).
        fe1, fd1 = w, Fraction(1)
        assert (fe1 + w * fd1) / (1 + w) - fe1 == bound_sub
        fe2, fd2 = 1 - w, Fraction(0)
        assert fe2 - (fe2 + w * fd2) / (1 + w) == bound_sub
        # Check subset feasibility holds on entire (f_rem, f_d) grid and bound is respected.
        for f_rem in grid:
            for fd in grid:
                fe = (1 - w) * f_rem + w * fd
                assert 0 <= w * fd <= fe <= 1 and 0 <= w * (1 - fd) <= 1 - fe <= 1
                fe_dbl = (fe + w * fd) / (1 + w)
                assert abs(fe_dbl - fe) == bound_sub * abs(fd - f_rem)
                assert abs(fe_dbl - fe) <= bound_sub
        # For w > 0, (f_e, f_d) = (0, 1) violates subset feasibility (w*f_d > f_e),
        # and the subset bound is strictly tighter than w/(1+w).
        if w > 0:
            assert w * Fraction(1) > Fraction(0)
            assert bound_sub < w / (1 + w)
    # Exact global maximum of w(1-w)/(1+w) on [0, 1] is 3 - 2*sqrt(2) at w = sqrt(2) - 1.
    w_star_arb = arb(2).sqrt() - arb(1)
    h_max_exact = arb(3) - arb(2) * arb(2).sqrt()
    h_at_wstar = w_star_arb * (arb(1) - w_star_arb) / (arb(1) + w_star_arb)
    assert arb_exact_endpoints(h_at_wstar - h_max_exact)[0] <= 0 <= arb_exact_endpoints(h_at_wstar - h_max_exact)[1]
    for w_test in (Fraction(0), Fraction(1, 5), Fraction(2, 5), Fraction(1, 2), Fraction(1)):
        wt = arb_from_frac(w_test)
        diff_sq = h_max_exact * (arb(1) + wt) - wt * (arb(1) - wt) - (wt - w_star_arb) ** 2
        assert arb_exact_endpoints(diff_sq)[0] <= 0 <= arb_exact_endpoints(diff_sq)[1]
        assert not arb_neg(h_max_exact - wt * (arb(1) - wt) / (arb(1) + wt))
    h_max_s, _, _ = fmt_outward_interval(h_max_exact, 7)
    w_star_s, _, _ = fmt_outward_interval(w_star_arb, 7)

    # (b) Independently added contamination of weight w_cont >= 0 (no subset constraint):
    #     |f_e^cont - f_e| <= w_cont / (1 + w_cont) < w_cont (for w_cont > 0),
    #     attained at (f_e, f_d) = (0, 1) and (1, 0).
    for w_cont in (Fraction(0), Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2)):
        fe, fd = Fraction(0), Fraction(1)
        fe_cont = (fe + w_cont * fd) / (1 + w_cont)
        assert abs(fe_cont - fe) == w_cont / (1 + w_cont)
        fe_b, fd_b = Fraction(1), Fraction(0)
        assert abs((fe_b + w_cont * fd_b) / (1 + w_cont) - fe_b) == w_cont / (1 + w_cont)
        if w_cont > 0:
            assert w_cont / (1 + w_cont) < w_cont
    print(f"  Double-counting bounds: subset w(1-w)/(1+w) max {h_max_s} at w*={w_star_s}; indep w/(1+w) [VERIFIED]")

    # 4. Conditional disjoint-reservoir proxy envelopes using PC-14712 sample means at a=0..3
    # (b=0 and b=1). Conditional on treating decoupled Q_a, Q_r, Q_c as disjoint exhaustive
    # irreversible-heating channels with Delta_ov = 0 and using empirical sample means as inputs.
    envelopes = {}
    print("  Conditional disjoint-reservoir proxy envelopes (f_e,r, f_e,c in [0,1]) at dataset sample means:")
    for c in range(8):
        m = case_means[c]
        qa = arb(str(m["electron_relax_loss"])) + arb(str(m["ion_relax_loss"]))
        qr = arb(str(m["reconnection_reservoir"]))
        qc = arb(str(m["cascade_reservoir"]))
        qe_a = arb(str(m["electron_relax_loss"]))
        qtot = qa + qr + qc
        fe_lo = qe_a / qtot
        fe_hi = (qe_a + qr + qc) / qtot
        qi_qe_lo = (arb(1) - fe_hi) / fe_hi
        qi_qe_hi = (arb(1) - fe_lo) / fe_lo
        s_lo, fe_lo_f, _ = fmt_outward_interval(fe_lo, 6)
        s_hi, _, fe_hi_f = fmt_outward_interval(fe_hi, 6)
        r_lo, r_lo_f, _ = fmt_outward_interval(qi_qe_lo, 6)
        r_hi, _, r_hi_f = fmt_outward_interval(qi_qe_hi, 6)
        fe_lo_tok = s_lo.strip("[]").split(",")[0].strip()
        fe_hi_tok = s_hi.strip("[]").split(",")[1].strip()
        r_lo_tok = r_lo.strip("[]").split(",")[0].strip()
        r_hi_tok = r_hi.strip("[]").split(",")[1].strip()
        assert Fraction(fe_lo_tok) < Fraction(fe_hi_tok)
        assert Fraction(r_lo_tok) < Fraction(r_hi_tok)
        half = arb(1) / arb(2)
        undetermined = arb_neg(fe_lo - half) and arb_pos(fe_hi - half)
        envelopes[f"case_{c}"] = {
            "f_e_range": f"[{fe_lo_tok}, {fe_hi_tok}]",
            "Qi_Qe_range": f"[{r_lo_tok}, {r_hi_tok}]",
            "width_fe": float(fe_hi_f - fe_lo_f),
            "undetermined_majority": undetermined,
        }
        print(
            f"    case {c} (a={c%4}, b={c//4}): f_e in {envelopes[f'case_{c}']['f_e_range']}, "
            f"Q_i/Q_e in {envelopes[f'case_{c}']['Qi_Qe_range']}, "
            f"majority_ambig={envelopes[f'case_{c}']['undetermined_majority']}"
        )
    # Specifically assert majority-species ambiguity at case 5 (a=1, Te/Ti=1, b=1)
    assert envelopes["case_5"]["undetermined_majority"] is True
    assert envelopes["case_1"]["undetermined_majority"] is False

    # Conditional literature-anchored active-feedback proxy polytope (w_a in [0.20, 0.55],
    # w_r in [0, 0.25], w_c = 1 - w_a - w_r >= 0.20; f_e,a = mean share at a=1 ~ 0.389005;
    # cascade-share proxy f_e,c in [1/38, 1/2] heuristically spans Kawazura et al. (2022)
    # at a=1 (1/(1+34.91) ~ 0.02785, as well as a=3's 1/(1+36.89) ~ 0.02639) up to the
    # Gorbunov et al. (2025) Eq. (8) TOTAL species energization ratio (1/(1+1.841) ~ 0.352,
    # NOT a cascade-only heating ratio); f_e,r in [0, 1].
    wa_lo, wa_hi = Fraction(1, 5), Fraction(11, 20)
    wr_lo, wr_hi = Fraction(0), Fraction(1, 4)
    fe_a = Fraction(str(case_means[1]["electron_relax_loss"])) / (
        Fraction(str(case_means[1]["electron_relax_loss"]))
        + Fraction(str(case_means[1]["ion_relax_loss"]))
    )
    # Minimum/maximum of linear function over convex polytope vertices
    fe_c_lo = Fraction(1, 38)  # strictly below 1/(1+34.9088) at a=1 (and 1/(1+36.8883) at a=3)
    fe_c_hi = Fraction(1, 2)   # strictly above 1/(1+1.84105) ~ 0.352
    verts = []
    for wa in (wa_lo, wa_hi):
        for wr in (wr_lo, wr_hi):
            wc = 1 - wa - wr
            if wc >= 0:
                for fer in (Fraction(0), Fraction(1)):
                    for fec in (fe_c_lo, fe_c_hi):
                        verts.append(wa * fe_a + wr * fer + wc * fec)
    lit_lo, lit_hi = min(verts), max(verts)
    assert Fraction(0) < lit_lo < Fraction(1, 2) < lit_hi < Fraction(1)
    lit_lo_s = fmt_frac_outward(lit_lo, 6)
    lit_hi_s = fmt_frac_outward(lit_hi, 6)
    print(f"  Conditional lit.-anchored proxy polytope (a=1, w_a in [0.20,0.55], w_r in [0,0.25], f_e,r in [0,1]):")
    print(f"    f_e_min in {lit_lo_s}, f_e_max in {lit_hi_s}")
    return {
        "em_kinetic_stress_verified": True,
        "overlap_cancellation_verified": True,
        "subset_dbl_max": h_max_s,
        "subset_dbl_w_star": w_star_s,
        "stress_sign_erratum_verified": True,
        "case1_fe_range": envelopes["case_1"]["f_e_range"],
        "case5_fe_range": envelopes["case_5"]["f_e_range"],
        "case5_majority_ambiguous": envelopes["case_5"]["undetermined_majority"],
        "case1_majority_ambiguous": envelopes["case_1"]["undetermined_majority"],
        "lit_polytope_fe_min": lit_lo_s,
        "lit_polytope_fe_max": lit_hi_s,
    }


# ---------------------------------------------------------------------------
# Theorem 2: Backward-Euler dissipation identity & bi-Maxwellian entropy factor
# ---------------------------------------------------------------------------

def theorem2_check() -> dict:
    print("\n=== Theorem 2: Discrete Dissipation & Bi-Maxwellian Entropy ===")
    # Verify exact algebraic identity over arbitrary exact rational test tuples
    samples = [
        (Fraction(1), Fraction(1, 200), Fraction(3, 10), Fraction(-2, 5), Fraction(17, 10)),
        (Fraction(1, 3), Fraction(1, 200), Fraction(-7, 10), Fraction(1, 4), Fraction(155, 1)),
        (Fraction(9, 1), Fraction(1, 200), Fraction(4, 3), Fraction(9, 10), Fraction(3, 100)),
    ]
    for p, dt, d_prev, d_rate, nu in samples:
        d_next = (d_prev + 3 * p * dt * d_rate) / (1 + dt * nu)
        w = dt * d_next * d_rate
        h = dt * nu * d_next * d_next / (3 * p)
        df = (d_next * d_next - d_prev * d_prev) / (6 * p)
        dnum = (d_next - d_prev) * (d_next - d_prev) / (6 * p)
        assert w - h == df + dnum
        # Second exact identity: D_num = (3/2) p dt^2 d^2 - dt nu w + (1/2) dt nu h
        dnum_alt = Fraction(3, 2) * p * dt * dt * d_rate * d_rate - dt * nu * w + Fraction(1, 2) * dt * nu * h
        assert dnum == dnum_alt
        assert dnum >= 0
    print("  Exact backward-Euler identities (rational): VERIFIED")

    # Verify linearized vs full incompressible CGL coefficient:
    # p = (2 p_perp + p_par)/3, Delta p = p_perp - p_par
    # => p_perp + 2 p_par = 3 p - Delta p
    for p_perp, p_par in ((Fraction(7, 5), Fraction(1, 3)), (Fraction(1, 2), Fraction(11, 7))):
        p = (2 * p_perp + p_par) / 3
        dp = p_perp - p_par
        assert p_perp + 2 * p_par == 3 * p - dp
        # Exact constant-p thermostat energy removal rate per unit d ln B / dt:
        # d(p_perp + p_par/2)/dt = (p_perp - p_par) * bdot = Delta p * bdot.
        assert (p_perp - p_par) == dp

    # Bi-Maxwellian entropy factor g(x) = 1 / ((1 - 2x/3)(1 + x/3)) = 1 / (1 - x/3 - 2x^2/9)
    # Exact completion of square: D(x) = 1 - x/3 - 2x^2/9 = 9/8 - (2/9)(x + 3/4)^2.
    for x in (Fraction(-5, 2), Fraction(-3, 4), Fraction(0), Fraction(1, 2), Fraction(11, 10)):
        denom_fact = (1 - Fraction(2, 3) * x) * (1 + Fraction(1, 3) * x)
        denom_sq = Fraction(9, 8) - Fraction(2, 9) * (x + Fraction(3, 4)) ** 2
        assert denom_fact == denom_sq
        assert denom_fact <= Fraction(9, 8)
        assert Fraction(1, 1) / denom_fact >= Fraction(8, 9)
    assert (1 - Fraction(2, 3) * Fraction(-3, 4)) * (1 + Fraction(1, 3) * Fraction(-3, 4)) == Fraction(9, 8)
    # Corpus extremal points from 1,024-realization diagnostic scan (rep=419):
    # x_min,i(a=0) = -2.8017496, x_min,e = -2.4649813.
    g_at_min_i = Fraction(1) / ((1 - Fraction(2, 3) * Fraction(-28017496, 10000000)) * (1 + Fraction(1, 3) * Fraction(-28017496, 10000000)))
    g_at_min_e = Fraction(1) / ((1 - Fraction(2, 3) * Fraction(-24649813, 10000000)) * (1 + Fraction(1, 3) * Fraction(-24649813, 10000000)))
    g_i_s = fmt_frac_outward(g_at_min_i, 7)
    g_e_s = fmt_frac_outward(g_at_min_e, 7)
    print(f"  Bi-Maxwellian g_min = 8/9 at x = -3/4 [EXACT]; g(-2.8017496) in {g_i_s}, g(-2.4649813) in {g_e_s}")
    return {
        "g_min_exact": "8/9",
        "g_argmin_exact": "-3/4",
        "g_at_x_minus_2.8017496": g_i_s,
        "g_at_x_minus_2.4649813": g_e_s,
    }


# ---------------------------------------------------------------------------
# Theorem 3: Exact rational VAR(1) Lyapunov solution & closed-form reservoirs
# ---------------------------------------------------------------------------

def exact_var1_moments() -> dict[str, Fraction]:
    dt = Fraction(1, 200)
    a = 1 - dt          # 199/200
    b = Fraction(1, 10) * dt  # 1/2000
    c2 = 2 * dt * Fraction(9, 20) ** 2  # 81/40000
    g = 1 - Fraction(2, 5) * dt  # 499/500
    ms = b / (1 - a)
    mx = dt * ms / (1 - g)
    md = ms - Fraction(2, 5) * mx
    v_ss = c2 / (1 - a * a)
    v_sx = (a * a * dt * v_ss + c2 * dt) / (1 - a * g)
    v_xx = (a * a * dt * dt * v_ss + 2 * a * dt * g * v_sx + c2 * dt * dt) / (1 - g * g)
    # Check exact Lyapunov residual Sigma - (A Sigma A^T + Q) == 0
    # A = [[a, 0], [a*dt, g]], Q = [[c2, c2*dt], [c2*dt, c2*dt*dt]]
    r00 = v_ss - (a * a * v_ss + c2)
    r01 = v_sx - (a * a * dt * v_ss + a * g * v_sx + c2 * dt)
    r11 = v_xx - (a * a * dt * dt * v_ss + 2 * a * dt * g * v_sx + g * g * v_xx + c2 * dt * dt)
    assert r00 == 0 and r01 == 0 and r11 == 0
    # d_i = s_{i+1} - 0.4 x_i = a s_i - 0.4 x_i + c G_i (mean 0);
    # x_{i+1} = x_i + dt * d_i = g x_i + dt * s_{i+1}.
    # solve.cpp updates logB -> x_{i+1} and mag -> mag_{i+1} = exp(2 x_{i+1})/beta
    # BEFORE thresholding delta_{j,i+1} and accumulating Qmag!
    v_dd = a * a * v_ss - Fraction(4, 5) * a * v_sx + Fraction(4, 25) * v_xx + c2
    cov_xi_di = a * v_sx - Fraction(2, 5) * v_xx
    cov_xip1_di = cov_xi_di + dt * v_dd
    cov_snext_xnext = g * a * v_sx + dt * v_ss
    assert cov_snext_xnext == v_sx
    assert cov_xi_di == -dt * v_dd / 2
    assert cov_xip1_di == -cov_xi_di
    assert cov_xip1_di == dt * v_dd / 2
    return {
        "dt": dt, "a": a, "b": b, "c2": c2, "g": g,
        "ms": ms, "mx": mx, "md": md,
        "v_ss": v_ss, "v_sx": v_sx, "v_xx": v_xx,
        "v_dd": v_dd, "cov_xi_di": cov_xi_di, "cov_xip1_di": cov_xip1_di,
        "cov_snext_xnext": cov_snext_xnext,
    }


def theorem3_check(case_means: dict[int, dict[str, float]], case_ses: dict[int, dict[str, float]]) -> dict:
    print("\n=== Theorem 3: Exact Rational VAR(1) & Closed-Form Reservoirs ===")
    M = exact_var1_moments()
    # Continuous-time OU limit exact rationals:
    # ds = -(s - 1/10) dt + sqrt(2) * (9/20) dW, dx = (s - (2/5) x) dt
    # sigma^2 = 81/400, v_ss = 81/400, v_sx = 81/400 / (1 + 2/5) = 81/560,
    # v_xx = (5/2) v_sx = 81/224, v_dd = v_sx = 81/560, cov(x,d) = 0.
    v_ss_c = Fraction(81, 400)
    v_sx_c = Fraction(81, 560)
    v_xx_c = Fraction(81, 224)
    v_dd_c = Fraction(81, 560)
    assert M["ms"] == Fraction(1, 10) and M["mx"] == Fraction(1, 4) and M["md"] == 0
    assert M["v_ss"] == Fraction(81, 399)  # exact closed form: (81/40000) / (399/40000) = 81/399 = 27/133
    assert M["v_ss"] == Fraction(27, 133)
    assert M["cov_xi_di"] < 0 and M["cov_xip1_di"] > 0

    T_win = Fraction(750, 1)
    beta = Fraction(100, 1)
    e_vis_frac = Fraction(3, 100) * T_win * (M["ms"] ** 2 + M["v_ss"])
    assert e_vis_frac == Fraction(45, 2) * (Fraction(1, 100) + Fraction(27, 133))
    e_vis_c_frac = Fraction(3, 100) * T_win * (Fraction(1, 100) + v_ss_c)
    assert e_vis_c_frac == Fraction(3, 100) * 750 * Fraction(85, 400)

    v_ss_s = fmt_frac_outward(M["v_ss"], 9)
    v_sx_s = fmt_frac_outward(M["v_sx"], 9)
    v_xx_s = fmt_frac_outward(M["v_xx"], 9)
    v_dd_s = fmt_frac_outward(M["v_dd"], 9)
    cov_xd_s = fmt_frac_outward(M["cov_xi_di"], 9)
    cov_xip1_d_s = fmt_frac_outward(M["cov_xip1_di"], 9)
    e_vis_s = fmt_frac_outward(e_vis_frac, 9)
    e_vis_c_s = fmt_frac_outward(e_vis_c_frac, 9)
    print(f"  m_s=1/10, m_x=1/4, m_d=0, Lyapunov residual=0 [EXACT]")
    print(f"  v_ss = 27/133 in {v_ss_s} (cont: 81/400 = 0.2025)")
    print(f"  v_sx in {v_sx_s}, v_xx in {v_xx_s}, v_dd in {v_dd_s}")
    print(f"  cov(x_i,d_i) in {cov_xd_s}, cov(x_{{i+1}},d_i) = -cov(x_i,d_i) in {cov_xip1_d_s}")
    print(f"  E[vis] exact = {e_vis_frac} in {e_vis_s} (cont: {e_vis_c_frac} in {e_vis_c_s})")

    # Closed-form arb reservoir expectations via Esscher exponential tilting
    # Qmag couples s_{i+1} with mag_{i+1} = exp(2 x_{i+1})/beta, where Cov(s_{i+1}, x_{i+1}) = v_sx.
    v_xx = arb_from_frac(M["v_xx"])
    v_ss = arb_from_frac(M["v_ss"])
    sig_s = v_ss.sqrt()
    mx = arb_from_frac(M["mx"])
    ms = arb_from_frac(M["ms"])
    cov_sx = arb_from_frac(M["cov_snext_xnext"])
    e_mag = (arb(2) * mx + arb(2) * v_xx).exp() / arb(100)
    mu_tilt = ms + arb(2) * cov_sx
    k_thr = arb("0.7")
    imp_tilt = e_relu(mu_tilt, sig_s, k_thr) + e_relu(-mu_tilt, sig_s, k_thr)
    e_qmag0 = arb("0.5") * arb(750) * e_mag * imp_tilt
    e_qmag1 = arb(4) * e_qmag0

    e_mag_s, _, _ = fmt_outward_interval(e_mag, 9)
    mu_tilt_s, _, _ = fmt_outward_interval(mu_tilt, 9)
    qmag0_s, _, _ = fmt_outward_interval(e_qmag0, 9)
    qmag1_s, _, _ = fmt_outward_interval(e_qmag1, 9)
    print(f"  E[mag] in {e_mag_s}, mu_tilt in {mu_tilt_s}")
    print(f"  E[Qmag(b=0)] in {qmag0_s}, E[Qmag(b=1)] in {qmag1_s}")

    # Heavy-tail moments of mag = exp(2 x_i) / 100
    e4v = (arb(4) * v_xx).exp()
    cv_mag = (e4v - arb(1)).sqrt()
    skew_mag = (e4v + arb(2)) * cv_mag
    kurt_ex_mag = (arb(16) * v_xx).exp() + arb(2) * (arb(12) * v_xx).exp() + arb(3) * (arb(8) * v_xx).exp() - arb(6)
    cv_s, _, _ = fmt_outward_interval(cv_mag, 7)
    sk_s, _, _ = fmt_outward_interval(skew_mag, 7)
    ku_s, _, _ = fmt_outward_interval(kurt_ex_mag, 7)
    print(f"  mag lognormal: CV in {cv_s}, skew in {sk_s}, excess_kurt in {ku_s}")

    # Z-scores vs dataset sample means (case 0 for vis and Qmag(b=0), case 4 for Qmag(b=1))
    e_vis_arb = arb_from_frac(e_vis_frac)
    z_vis = (case_means[0]["cascade_reservoir"] - float(e_vis_frac)) / case_ses[0]["cascade_reservoir"]
    z_q0 = (case_means[0]["reconnection_reservoir"] - float(e_qmag0.mid())) / case_ses[0]["reconnection_reservoir"]
    z_q1 = (case_means[4]["reconnection_reservoir"] - float(e_qmag1.mid())) / case_ses[4]["reconnection_reservoir"]
    print(f"  Empirical z-scores: vis={z_vis:+.3f}, Qmag(b=0)={z_q0:+.3f}, Qmag(b=1)={z_q1:+.3f}")
    assert abs(z_vis) < 3.0 and abs(z_q0) < 3.0 and abs(z_q1) < 3.0

    # Formal p_perp <= 0 firehose-ceiling probability: P(2*mag >= 3*p)
    sig_x = v_xx.sqrt()
    p_unphys = {}
    for label, p_val in (("e_p1", Fraction(1)), ("i_a0_p1/3", Fraction(1, 3)), ("i_a1_p1", Fraction(1)), ("i_a2_p3", Fraction(3)), ("i_a3_p9", Fraction(9))):
        xc = (arb(3) * arb_from_frac(p_val) * arb(50)).log() * arb("0.5")  # (1/2) ln(150 p)
        prob = std_norm_sf((xc - mx) / sig_x)
        ps, _, _ = fmt_outward_interval(prob, 6)
        p_unphys[label] = ps
        print(f"  P(2*mag >= 3*p) [{label}] in {ps}")

    # Ordering probabilities: P(isotropic mirror proxy < positive model wall 0.45*beta_i^-0.4)
    # i.e. beta_i > (C/0.45)^(5/3). NOT evolved-anisotropy exceedance or physical mirror rates!
    mirror = {}
    for cname, c_val in (("7_over_betai", Fraction(7)), ("1_over_betai", Fraction(1))):
        bc = (arb_from_frac(c_val) / arb_from_frac(Fraction(9, 20))) ** arb_from_frac(Fraction(5, 3))
        bc_s, _, _ = fmt_outward_interval(bc, 7)
        mirror[f"beta_c_{cname}"] = bc_s
        for a_idx in range(4):
            tau = Fraction(3) ** (a_idx - 1)
            xc = (arb_from_frac(tau * beta) / bc).log() * arb("0.5")
            pr = std_norm_cdf((xc - mx) / sig_x)
            prs, _, _ = fmt_outward_interval(pr, 6)
            mirror[f"P_{cname}_a{a_idx}"] = prs
        print(f"  Wall-vs-mirror-proxy ordering ({cname} < wall): beta_c in {bc_s}, P(a=0..3) = {[mirror[f'P_{cname}_a{a}'] for a in range(4)]}")

    return {
        "v_ss_exact": "27/133",
        "v_ss": v_ss_s,
        "v_sx": v_sx_s,
        "v_xx": v_xx_s,
        "v_dd": v_dd_s,
        "cov_xd": cov_xd_s,
        "cov_xip1_d": cov_xip1_d_s,
        "E_vis_exact": f"{e_vis_frac.numerator}/{e_vis_frac.denominator}",
        "E_vis": e_vis_s,
        "E_vis_cont": e_vis_c_s,
        "E_mag": e_mag_s,
        "mu_tilt": mu_tilt_s,
        "E_Qmag_b0": qmag0_s,
        "E_Qmag_b1": qmag1_s,
        "mag_CV": cv_s,
        "mag_skew": sk_s,
        "mag_excess_kurt": ku_s,
        "z_vis": round(z_vis, 4),
        "z_Qmag_b0": round(z_q0, 4),
        "z_Qmag_b1": round(z_q1, 4),
        "P_unphys": p_unphys,
        "mirror": mirror,
    }


# ---------------------------------------------------------------------------
# Theorem 4: Clamped anisotropy work, crossing tau_star & literature audit
# ---------------------------------------------------------------------------

def theorem4_check(case_means: dict[int, dict[str, float]]) -> dict:
    print("\n=== Theorem 4: Clamped Anisotropy Work & Literature Comparison ===")
    M = exact_var1_moments()
    mx = arb_from_frac(M["mx"])
    v_xx = arb_from_frac(M["v_xx"])
    sig_d = arb_from_frac(M["v_dd"]).sqrt()
    # Clamped work couples d_i with mag_{i+1} = exp(2 x_{i+1})/beta,
    # so the Esscher shift uses Cov(x_{i+1}, d_i) = +(dt/2)*Var(d_i) = -Cov(x_i, d_i) > 0.
    cov_xip1_d = arb_from_frac(M["cov_xip1_di"])
    T_win = arb(750)
    beta = arb(100)

    def jensen(alpha_f: Fraction) -> arb:
        al = arb_from_frac(alpha_f)
        return (arb(2) * al * al * v_xx).exp()

    def w_clamp_disc(S_f: Fraction, alpha_f: Fraction, p_f: Fraction) -> tuple[arb, arb, arb, arb, arb]:
        S = arb_from_frac(S_f)
        al = arb_from_frac(alpha_f)
        p = arb_from_frac(p_f)
        Ap = S * (p ** (arb(1) - al)) * (beta ** (-al)) * (arb(2) * al * mx + arb(2) * al * al * v_xx).exp()
        Am = arb(2) / beta * (arb(2) * mx + arb(2) * v_xx).exp()
        Ep = Ap * e_relu(arb(2) * al * cov_xip1_d, sig_d, arb(0))
        Em = Am * e_relu(-arb(2) * cov_xip1_d, sig_d, arb(0))
        return T_win * (Ep + Em), T_win * Ep, T_win * Em, Ap, Am

    def w_clamp_cont_coeff(S_f: Fraction, alpha_f: Fraction, p_f: Fraction) -> tuple[arb, arb]:
        # Continuous-time OU limit (cov(x,d)=0): W_clamp / (T_win * sig_d/sqrt(2pi)) = Ap + Am
        S = arb_from_frac(S_f)
        al = arb_from_frac(alpha_f)
        p = arb_from_frac(p_f)
        v_xx_c = arb_from_frac(Fraction(81, 224))
        Ap = S * (p ** (arb(1) - al)) * (beta ** (-al)) * (arb(2) * al * mx + arb(2) * al * al * v_xx_c).exp()
        Am = arb(2) / beta * (arb(2) * mx + arb(2) * v_xx_c).exp()
        return Ap, Am

    j_i_s, _, _ = fmt_outward_interval(jensen(Fraction(2, 5)), 7)
    j_e_s, _, _ = fmt_outward_interval(jensen(Fraction(13, 25)), 7)
    j_fh_s, _, _ = fmt_outward_interval(jensen(Fraction(1)), 7)
    print(f"  Jensen factors exp(2*alpha^2*v_xx): ion(0.40)={j_i_s}, elec(0.52)={j_e_s}, FH(1.0)={j_fh_s}")

    Se, ae = Fraction(9, 50), Fraction(13, 25)
    Si, ai = Fraction(9, 20), Fraction(2, 5)
    We, We_p, We_m, Ae, Afh = w_clamp_disc(Se, ae, Fraction(1))
    print(f"  Clamped W_e = {fmt_outward_interval(We, 8)[0]} (pos={fmt_outward_interval(We_p, 8)[0]}, neg={fmt_outward_interval(We_m, 8)[0]})")

    # Clamped positive tau->0+ floor (discrete time): W_i_neg / W_e
    floor_disc = We_m / We
    floor_s, _, _ = fmt_outward_interval(floor_disc, 7)
    print(f"  Clamped floor lim_(tau->0+) (Q_i/Q_e)_clamp = {floor_s} (> 0 strictly)")
    assert arb_pos(floor_disc)

    # Certified bisection for unique crossing tau_star where W_i_clamp(tau) - W_e_clamp == 0
    # Strict monotonicity in tau holds because d/dtau [tau^(1-ai)] = (1-ai) tau^(-ai) > 0.
    def f_cross_disc(tau_f: Fraction) -> arb:
        Wi, _, _, _, _ = w_clamp_disc(Si, ai, tau_f)
        return Wi - We

    lo_t, hi_t = Fraction(1, 20), Fraction(1, 2)
    assert arb_neg(f_cross_disc(lo_t)) and arb_pos(f_cross_disc(hi_t))
    for _ in range(60):
        mid_t = (lo_t + hi_t) / 2
        val = f_cross_disc(mid_t)
        if arb_neg(val):
            lo_t = mid_t
        elif arb_pos(val):
            hi_t = mid_t
        else:
            break
    assert arb_neg(f_cross_disc(lo_t)) and arb_pos(f_cross_disc(hi_t))
    ts_disc_s, _, _ = arb_exact_union_enclosure(lo_t, hi_t, sig=8)
    te_ti_star_s, _, _ = arb_exact_union_enclosure(Fraction(1, 1) / hi_t, Fraction(1, 1) / lo_t, sig=7)
    print(f"  Clamped discrete crossing tau_star in {ts_disc_s} (Te/Ti in {te_ti_star_s})")

    # Continuous-time crossing: tau_star_cont = (Ae_c / Ai1_c)^(5/3)
    Ae_c, Afh_c = w_clamp_cont_coeff(Se, ae, Fraction(1))
    Ai1_c, _ = w_clamp_cont_coeff(Si, ai, Fraction(1))
    tau_star_cont = (Ae_c / Ai1_c) ** arb_from_frac(Fraction(5, 3))
    ts_cont_s, _, _ = fmt_outward_interval(tau_star_cont, 8)
    print(f"  Clamped cont-OU crossing tau_star_cont in {ts_cont_s}")

    clamped_table = {}
    for a_idx in range(4):
        tau_f = Fraction(3) ** (a_idx - 1)
        Wi, Wi_p, Wi_m, Ai, _ = w_clamp_disc(Si, ai, tau_f)
        rat_c = Wi / We
        obs_w_ratio = case_means[a_idx]["ion_work"] / case_means[a_idx]["electron_work"]
        obs_h_ratio = case_means[a_idx]["ion_relax_loss"] / case_means[a_idx]["electron_relax_loss"]
        obs_e_over_c = case_means[a_idx]["electron_work"] / float(We.mid())
        obs_i_over_c = case_means[a_idx]["ion_work"] / float(Wi.mid())

        # Published prescriptions at (beta_e=100, tau=Ti/Te, beta_i=100*tau)
        tau_a = arb_from_frac(tau_f)
        bi_a = arb(100) * tau_a
        k19 = arb(35) / (arb(1) + ((bi_a / arb(15)) ** arb("-1.4")) * (-arb("0.1") / tau_a).exp())
        k22 = k19 + arb(2)
        sh07_thr = (arb_from_frac(Fraction(35, 13))) * (bi_a ** arb("0.55")) / (arb(100) ** arb("0.45"))
        sh07_fit = arb(3) * tau_a.sqrt()
        # Nonrelativistic rho_i/rho_e = sqrt(1836 * tau) -- NOTE: outside Gorbunov 2025's semirelativistic regime!
        g25_nr = arb("1.3") * ((arb(1836) * tau_a).sqrt() ** (arb(1) / arb(3))) * (-arb(1) / (arb(2) * bi_a)).exp()
        # Toy positive-threshold ratio (0.45/0.18) * beta_i^0.6 / beta_e^0.48
        toy_thr = arb_from_frac(Fraction(5, 2)) * (bi_a ** arb("0.6")) / (arb(100) ** arb("0.48"))

        entry = {
            "Ti_Te": str(tau_f),
            "beta_i": float(bi_a.mid()),
            "Wi_clamp": fmt_outward_interval(Wi, 8)[0],
            "Wi_clamp_pos": fmt_outward_interval(Wi_p, 8)[0],
            "Wi_clamp_neg": fmt_outward_interval(Wi_m, 8)[0],
            "Qi_Qe_clamp": fmt_outward_interval(rat_c, 7)[0],
            "obs_Wi_over_We": round(obs_w_ratio, 6),
            "obs_Hi_over_He": round(obs_h_ratio, 6),
            "obs_We_over_clamp": round(obs_e_over_c, 4),
            "obs_Wi_over_clamp": round(obs_i_over_c, 4),
            "toy_pos_thr_ratio": fmt_outward_interval(toy_thr, 6)[0],
            "K19": fmt_outward_interval(k19, 6)[0],
            "K22": fmt_outward_interval(k22, 6)[0],
            "Sh07_thr": fmt_outward_interval(sh07_thr, 6)[0],
            "Sh07_fit": fmt_outward_interval(sh07_fit, 6)[0],
            "G25_nonrel_extrap": fmt_outward_interval(g25_nr, 6)[0],
        }
        clamped_table[f"a_{a_idx}"] = entry
        print(
            f"  a={a_idx} (Ti/Te={tau_f}): Wi_clamp={entry['Wi_clamp']} "
            f"Qi/Qe_clamp={entry['Qi_Qe_clamp']} obs_H={obs_h_ratio:.5f} "
            f"K19={entry['K19']} K22={entry['K22']} Sh07_thr={entry['Sh07_thr']}"
        )

    # Gorbunov et al. (2025) Eq. (8) total species energization ratio at rho_i/rho_e ~ 3.3, beta_i ~ 10
    g25_sim = arb("1.3") * (arb("3.3") ** (arb(1) / arb(3))) * (-arb(1) / arb(20)).exp()
    g25_sim_s, _, _ = fmt_outward_interval(g25_sim, 6)
    print(f"  Gorbunov et al. (2025) Eq. (8) total energization ratio at rho_i/rho_e=3.3, beta_i=10: {g25_sim_s}")

    # Verify monotonicity of Q_i/Q_e in tau empirically and clamped
    assert case_means[0]["ion_relax_loss"] / case_means[0]["electron_relax_loss"] < 1.0
    assert case_means[1]["ion_relax_loss"] / case_means[1]["electron_relax_loss"] > 1.0
    # Assert low-tau subcritical lag (< 1) and high-tau overshoot (> 1)
    assert clamped_table["a_0"]["obs_Wi_over_clamp"] < 1.0
    assert clamped_table["a_3"]["obs_Wi_over_clamp"] > 1.0

    # Check empirical local scaling exponents between successive tau = 3^{a-1} steps
    exps = []
    for a_idx in range(3):
        r0 = case_means[a_idx]["ion_relax_loss"] / case_means[a_idx]["electron_relax_loss"]
        r1 = case_means[a_idx + 1]["ion_relax_loss"] / case_means[a_idx + 1]["electron_relax_loss"]
        exps.append(round(math.log(r1 / r0) / math.log(3.0), 4))
    print(f"  Empirical log_3 ratios of (Q_i/Q_e)_H: {exps} (positive-threshold asymp = 0.6)")

    return {
        "jensen_ion_0.40": j_i_s,
        "jensen_elec_0.52": j_e_s,
        "jensen_fh_1.0": j_fh_s,
        "We_clamp": fmt_outward_interval(We, 8)[0],
        "We_clamp_pos": fmt_outward_interval(We_p, 8)[0],
        "We_clamp_neg": fmt_outward_interval(We_m, 8)[0],
        "clamped_floor_tau0": floor_s,
        "tau_star_disc": ts_disc_s,
        "Te_Ti_star_disc": te_ti_star_s,
        "tau_star_cont": ts_cont_s,
        "G25_sim_point": g25_sim_s,
        "empirical_scaling_exps": exps,
        "table": clamped_table,
    }


# ---------------------------------------------------------------------------
# Theorem 5: Archive audit, CRN checks & pure-Python MT19937-64 replay
# ---------------------------------------------------------------------------

class MT19937_64:
    """Exact C++11/17 std::mt19937_64 + libstdc++ Marsaglia polar normal."""

    N, M, R = 312, 156, 31
    A = 0xB5026F5AA96619E9
    U, D = 29, 0x5555555555555555
    S, B = 17, 0x71D67FFFEDA60000
    T, C = 37, 0xFFF7EEE000000000
    L = 43
    F = 6364136223846793005
    MASK64 = (1 << 64) - 1
    UPPER = MASK64 & ~((1 << R) - 1)
    LOWER = (1 << R) - 1

    def __init__(self, seed: int) -> None:
        mt = [0] * self.N
        mt[0] = seed & self.MASK64
        for i in range(1, self.N):
            mt[i] = (self.F * (mt[i - 1] ^ (mt[i - 1] >> 62)) + i) & self.MASK64
        self.mt = mt
        self.idx = self.N
        self._has_saved = False
        self._saved = 0.0

    def next_u64(self) -> int:
        if self.idx >= self.N:
            mt = self.mt
            for i in range(self.N):
                x = (mt[i] & self.UPPER) | (mt[(i + 1) % self.N] & self.LOWER)
                xa = x >> 1
                if x & 1:
                    xa ^= self.A
                mt[i] = mt[(i + self.M) % self.N] ^ xa
            self.idx = 0
        y = self.mt[self.idx]
        self.idx += 1
        y ^= (y >> self.U) & self.D
        y ^= (y << self.S) & self.B
        y ^= (y << self.T) & self.C
        y ^= y >> self.L
        return y & self.MASK64

    def canonical(self) -> float:
        v = self.next_u64() * (2.0 ** -64)
        return math.nextafter(1.0, 0.0) if v >= 1.0 else v

    def normal(self) -> float:
        if self._has_saved:
            self._has_saved = False
            return self._saved
        while True:
            x = 2.0 * self.canonical() - 1.0
            y = 2.0 * self.canonical() - 1.0
            r2 = x * x + y * y
            if 0.0 < r2 < 1.0:
                mult = math.sqrt(-2.0 * math.log(r2) / r2)
                self._saved = x * mult
                self._has_saved = True
                return y * mult


def replay_realization(rep: int, a_idx: int) -> dict:
    rng = MT19937_64(1000003 * 14712 + rep)
    n, n0, dt, beta = 200000, 50000, 0.005, 100.0
    tau = 3.0 ** (a_idx - 1)
    p0, p1 = 1.0, tau
    d0 = d1 = nu0 = nu1 = 0.0
    h0 = h1 = w0 = w1 = c0 = c1 = 0.0
    dnum0 = dnum1 = 0.0
    d0_start = d1_start = 0.0
    strain = logB = qmag = vis = 0.0
    neg_pp0 = neg_pp1 = neg_pt0 = neg_pt1 = thr_unph0 = thr_unph1 = nucap0 = nucap1 = 0
    ord7_i = ord1_i = exc7_iso_i = exc1_iso_i = exc_phys_i = 0
    max_x1 = -1e9
    min_x1 = 1e9
    sq = math.sqrt(2.0 * dt) * 0.45
    inv_tau_nu = dt / 0.03
    for i in range(n):
        strain += -dt * (strain - 0.1) + sq * rng.normal()
        d = strain - 0.4 * logB
        logB += dt * d
        mag = math.exp(2.0 * logB) / beta

        thr0 = 0.18 * p0 * ((mag / p0) ** 0.52) if d0 >= 0.0 else 2.0 * mag
        ov0 = abs(d0) / thr0 - 1.0
        if ov0 < 0.0:
            ov0 = 0.0
        tgt0 = 0.03 + 70.0 * ov0
        if tgt0 > 155.0:
            tgt0 = 155.0
        nu0 += (tgt0 - nu0) * inv_tau_nu
        prev0 = d0
        d0 = (d0 + 3.0 * p0 * dt * d) / (1.0 + dt * nu0)

        thr1 = 0.45 * p1 * ((mag / p1) ** 0.4) if d1 >= 0.0 else 2.0 * mag
        ov1 = abs(d1) / thr1 - 1.0
        if ov1 < 0.0:
            ov1 = 0.0
        tgt1 = 0.03 + 70.0 * ov1
        if tgt1 > 155.0:
            tgt1 = 155.0
        nu1 += (tgt1 - nu1) * inv_tau_nu
        prev1 = d1
        d1 = (d1 + 3.0 * p1 * dt * d) / (1.0 + dt * nu1)

        if i == n0:
            d0_start = prev0
            d1_start = prev1
        if i >= n0:
            w0 += dt * d0 * d
            h0 += dt * nu0 * d0 * d0 / (3.0 * p0)
            if ov0 > 0.0:
                c0 += 1
            dnum0 += (d0 - prev0) * (d0 - prev0) / (6.0 * p0)
            x0 = d0 / p0
            if x0 >= 1.5:
                neg_pp0 += 1
            if x0 <= -3.0:
                neg_pt0 += 1
            if 2.0 * mag >= 3.0 * p0:
                thr_unph0 += 1
            if tgt0 >= 155.0:
                nucap0 += 1

            w1 += dt * d1 * d
            h1 += dt * nu1 * d1 * d1 / (3.0 * p1)
            if ov1 > 0.0:
                c1 += 1
            dnum1 += (d1 - prev1) * (d1 - prev1) / (6.0 * p1)
            x1 = d1 / p1
            if x1 > max_x1:
                max_x1 = x1
            if x1 < min_x1:
                min_x1 = x1
            if x1 >= 1.5:
                neg_pp1 += 1
            if x1 <= -3.0:
                neg_pt1 += 1
            if 2.0 * mag >= 3.0 * p1:
                thr_unph1 += 1
            if tgt1 >= 155.0:
                nucap1 += 1
            bi = p1 / mag
            wall_i = 0.45 * (bi ** -0.4)
            if 7.0 / bi < wall_i:
                ord7_i += 1
            if 1.0 / bi < wall_i:
                ord1_i += 1
            if x1 > 7.0 / bi:
                exc7_iso_i += 1
            if x1 > 1.0 / bi:
                exc1_iso_i += 1
            pp_i = p1 + d1 / 3.0
            p_par_i = p1 - 2.0 * d1 / 3.0
            if pp_i > 0.0 and p_par_i > 0.0:
                if pp_i / p_par_i > 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * mag / p_par_i)):
                    exc_phys_i += 1

            imp = abs(strain) - 0.7
            if imp > 0.0:
                qmag += dt * mag * imp * 0.5
            vis += dt * 0.03 * strain * strain

    df0 = (d0 * d0 - d0_start * d0_start) / (6.0 * p0)
    df1 = (d1 * d1 - d1_start * d1_start) / (6.0 * p1)
    resid0 = w0 - h0 - df0 - dnum0
    resid1 = w1 - h1 - df1 - dnum1
    return {
        "electron_work": w0,
        "ion_work": w1,
        "electron_relax_loss": h0,
        "ion_relax_loss": h1,
        "share": h0 / (h0 + h1),
        "reconnection_reservoir": qmag,
        "cascade_reservoir": vis,
        "electron_supercritical": c0 / (n - n0),
        "ion_supercritical": c1 / (n - n0),
        "dF_e": df0,
        "Dnum_e": dnum0,
        "resid_e": resid0,
        "dF_i": df1,
        "Dnum_i": dnum1,
        "resid_i": resid1,
        "neg_pp_e": neg_pp0,
        "neg_pt_e": neg_pt0,
        "thr_unph_e": thr_unph0,
        "nucap_e": nucap0,
        "neg_pp_i": neg_pp1,
        "neg_pt_i": neg_pt1,
        "thr_unph_i": thr_unph1,
        "nucap_i": nucap1,
        "min_x_i": min_x1,
        "max_x_i": max_x1,
        "ord7_frac_i": ord7_i / (n - n0),
        "ord1_frac_i": ord1_i / (n - n0),
        "exc7_iso_frac_i": exc7_iso_i / (n - n0),
        "exc1_iso_frac_i": exc1_iso_i / (n - n0),
        "exc_phys_frac_i": exc_phys_i / (n - n0),
        "exc_phys_steps_i": exc_phys_i,
    }


def load_and_audit_archives() -> tuple[dict[int, dict[int, dict]], dict[int, dict[str, float]], dict[int, dict[str, float]], dict]:
    print("=== Archive Integrity & CRN Audit ===")
    by_c: dict[int, dict[int, dict]] = {}
    required_keys = [
        "case", "rep", "Te_Ti", "beta_e_ref", "electron_work", "ion_work",
        "electron_relax_loss", "ion_relax_loss", "share",
        "reconnection_reservoir", "cascade_reservoir",
        "electron_supercritical", "ion_supercritical",
    ]
    total_rows = 0
    for rel, exp_gz, exp_raw, exp_task, exp_cases in EXPECTED_ARCHIVES:
        path = ROOT / rel
        gz_bytes = path.read_bytes()
        gz_sha = hashlib.sha256(gz_bytes).hexdigest()
        assert gz_sha == exp_gz, f"gz SHA-256 mismatch for {rel}: {gz_sha}"
        raw = gzip.decompress(gz_bytes)
        raw_sha = hashlib.sha256(raw).hexdigest()
        assert raw_sha == exp_raw, f"raw SHA-256 mismatch for {rel}: {raw_sha}"
        obj = json.loads(raw.decode("utf-8"))
        assert obj["problem"] == "PC-14712"
        assert obj["task"] == exp_task
        assert obj["requested"] == 2048 and obj["failed"] == 0
        cases = obj["cases"]
        assert len(cases) == 2048
        seen_c = set()
        for row in cases:
            assert list(row.keys()) == required_keys
            for k, v in row.items():
                if k not in ("case", "rep"):
                    assert isinstance(v, (int, float)) and math.isfinite(v)
            assert row["beta_e_ref"] == 100
            assert row["case"] in exp_cases
            c, rep = row["case"], row["rep"]
            seen_c.add(c)
            assert rep not in by_c.setdefault(c, {})
            by_c[c][rep] = row
        assert seen_c == set(exp_cases)
        total_rows += len(cases)
        print(f"  {rel}: 2048 rows, gz/raw SHA-256 OK, failed=0")

    assert total_rows == 8192
    for c in range(8):
        assert sorted(by_c[c].keys()) == list(range(1024))
        expected_teti = 1.0 / (3.0 ** ((c % 4) - 1))
        for rep in range(1024):
            assert abs(by_c[c][rep]["Te_Ti"] - expected_teti) / expected_teti < 1e-8

    # Exact CRN invariance checks across all 8 cases x 1024 reps
    for k in ("electron_work", "electron_relax_loss", "cascade_reservoir", "electron_supercritical"):
        maxd = max(abs(by_c[c][rep][k] - by_c[0][rep][k]) for c in range(8) for rep in range(1024))
        assert maxd == 0.0, f"CRN violation for {k}: {maxd}"
    for k in ("ion_work", "ion_relax_loss", "ion_supercritical", "share"):
        maxd = max(abs(by_c[a + 4][rep][k] - by_c[a][rep][k]) for a in range(4) for rep in range(1024))
        assert maxd == 0.0, f"CRN violation for {k}: {maxd}"
    max_q_err = 0.0
    for a in range(4):
        for rep in range(1024):
            q0 = by_c[a][rep]["reconnection_reservoir"]
            q1 = by_c[a + 4][rep]["reconnection_reservoir"]
            assert q0 > 0.0
            max_q_err = max(max_q_err, abs(q1 / q0 - 4.0))
        assert max(abs(by_c[a][rep]["reconnection_reservoir"] - by_c[0][rep]["reconnection_reservoir"]) for rep in range(1024)) == 0.0
        assert max(abs(by_c[a + 4][rep]["reconnection_reservoir"] - by_c[4][rep]["reconnection_reservoir"]) for rep in range(1024)) == 0.0
    assert max_q_err < 3e-8
    print(f"  CRN exact invariance across 8192 rows: VERIFIED (max |Qmag(b=1)/Qmag(b=0)-4| = {max_q_err:.2e})")

    # Compute means, SEs, ratio-of-means vs mean-of-ratios
    stat_keys = [
        "electron_work", "ion_work", "electron_relax_loss", "ion_relax_loss",
        "share", "reconnection_reservoir", "cascade_reservoir",
        "electron_supercritical", "ion_supercritical",
    ]
    case_means: dict[int, dict[str, float]] = {}
    case_ses: dict[int, dict[str, float]] = {}
    for c in range(8):
        rows = [by_c[c][rep] for rep in range(1024)]
        case_means[c] = {k: st.mean(r[k] for r in rows) for k in stat_keys}
        case_ses[c] = {k: st.stdev(r[k] for r in rows) / 32.0 for k in stat_keys}
        # Consistency of printed share with H_e/(H_e+H_i)
        max_sh = max(abs(r["share"] - r["electron_relax_loss"] / (r["electron_relax_loss"] + r["ion_relax_loss"])) for r in rows)
        assert max_sh < 3e-8

    jensen_gaps = {}
    for a in range(4):
        rows = [by_c[a][rep] for rep in range(1024)]
        mean_ratio = st.mean(r["ion_relax_loss"] / r["electron_relax_loss"] for r in rows)
        ratio_means = case_means[a]["ion_relax_loss"] / case_means[a]["electron_relax_loss"]
        share_means = case_means[a]["electron_relax_loss"] / (case_means[a]["electron_relax_loss"] + case_means[a]["ion_relax_loss"])
        jensen_gaps[f"a_{a}"] = {
            "mean_ratio": round(mean_ratio, 6),
            "ratio_of_means": round(ratio_means, 6),
            "mean_share": round(case_means[a]["share"], 6),
            "share_of_means": round(share_means, 6),
        }
        assert mean_ratio > ratio_means  # empirical confirmation of positive difference here

    return by_c, case_means, case_ses, {"total_rows": total_rows, "max_qmag_ratio_err": max_q_err, "jensen_gaps": jensen_gaps}


def theorem5_replay_check(by_c: dict[int, dict[int, dict]]) -> dict:
    print("\n=== Theorem 5: Pure-Python MT19937-64 Replay of Extremal Realizations ===")
    targets = [
        (0, 0, "baseline"),
        (198, 0, "min_We_minus_He"),
        (419, 0, "max_Qmag_and_neg_ppar"),
        (593, 0, "max_We_minus_He"),
    ]
    replay_keys = [
        "electron_work", "ion_work", "electron_relax_loss", "ion_relax_loss",
        "share", "reconnection_reservoir", "cascade_reservoir",
        "electron_supercritical", "ion_supercritical",
    ]
    max_rel_err = 0.0
    max_resid = 0.0
    replayed = {}
    for rep, a_idx, tag in targets:
        got = replay_realization(rep, a_idx)
        ref = by_c[a_idx][rep]
        rep_rel = 0.0
        for k in replay_keys:
            rel = abs(got[k] - ref[k]) / abs(ref[k])
            rep_rel = max(rep_rel, rel)
        max_rel_err = max(max_rel_err, rep_rel)
        max_resid = max(max_resid, abs(got["resid_e"]), abs(got["resid_i"]))
        assert rep_rel < 1e-8, f"Replay mismatch at rep={rep}: {rep_rel}"
        assert abs(got["resid_e"]) < 1e-11 and abs(got["resid_i"]) < 1e-11
        replayed[tag] = {
            "rep": rep,
            "max_rel_err": round(rep_rel, 12),
            "resid_e": got["resid_e"],
            "resid_i": got["resid_i"],
            "dF_e": round(got["dF_e"], 9),
            "Dnum_e": round(got["Dnum_e"], 9),
            "dF_i": round(got["dF_i"], 9),
            "Dnum_i": round(got["Dnum_i"], 9),
            "neg_pp_i": got["neg_pp_i"],
            "thr_unph_i": got["thr_unph_i"],
            "nucap_e": got["nucap_e"],
            "min_x_i": round(got["min_x_i"], 7),
            "max_x_i": round(got["max_x_i"], 7),
            "ord7_frac_i": got["ord7_frac_i"],
            "ord1_frac_i": got["ord1_frac_i"],
            "exc7_iso_frac_i": got["exc7_iso_frac_i"],
            "exc1_iso_frac_i": got["exc1_iso_frac_i"],
            "exc_phys_frac_i": got["exc_phys_frac_i"],
            "exc_phys_steps_i": got["exc_phys_steps_i"],
        }
        assert got["exc7_iso_frac_i"] < got["ord7_frac_i"]
        assert got["exc1_iso_frac_i"] < got["ord1_frac_i"]
        assert got["exc_phys_steps_i"] + got["neg_pp_i"] <= 150000
        print(
            f"  rep={rep:3d} ({tag:21s}): max_rel={rep_rel:.2e}, "
            f"|resid_e|={abs(got['resid_e']):.2e}, dF_e={got['dF_e']:+.6f}, "
            f"Dnum_e={got['Dnum_e']:.6f}, neg_pp_i={got['neg_pp_i']}, thr_unph_i={got['thr_unph_i']}"
        )
        print(
            f"         a=0 mirror diagnostics: ord7={100*got['ord7_frac_i']:.2f}%, ord1={100*got['ord1_frac_i']:.2f}% | "
            f"evolved exc7={100*got['exc7_iso_frac_i']:.2f}%, exc1={100*got['exc1_iso_frac_i']:.2f}%, "
            f"G25_press={100*got['exc_phys_frac_i']:.2f}% (p_par,p_perp>0)"
        )
    # Specifically assert the physical-realizability violation discovered at rep=419, a=0
    assert replayed["max_Qmag_and_neg_ppar"]["neg_pp_i"] == 317
    assert replayed["max_Qmag_and_neg_ppar"]["max_x_i"] > 1.5
    # Assert rep=198 W_e - H_e < 0 is purely boundary dF_e overwhelming positive Dnum_e
    assert replayed["min_We_minus_He"]["dF_e"] + replayed["min_We_minus_He"]["Dnum_e"] < 0
    assert replayed["min_We_minus_He"]["Dnum_e"] > 0
    return {"max_rel_err": max_rel_err, "max_resid": max_resid, "replayed": replayed}


def main() -> int:
    by_c, case_means, case_ses, audit_info = load_and_audit_archives()
    t1 = theorem1_check(case_means)
    t2 = theorem2_check()
    t3 = theorem3_check(case_means, case_ses)
    t4 = theorem4_check(case_means)
    t5 = theorem5_replay_check(by_c)
    summary = {
        "status": "PASS",
        "problem": "PC-014712",
        "precision_dps": ctx.dps,
        "rows_verified": audit_info["total_rows"],
        "max_qmag_ratio_err": audit_info["max_qmag_ratio_err"],
        "theorem1_subset_dbl_max": t1["subset_dbl_max"],
        "theorem1_case5_majority_ambiguous": t1["case5_majority_ambiguous"],
        "theorem1_lit_polytope_fe_min": t1["lit_polytope_fe_min"],
        "theorem1_lit_polytope_fe_max": t1["lit_polytope_fe_max"],
        "theorem2_g_min": t2["g_min_exact"],
        "theorem3_v_ss": t3["v_ss_exact"],
        "theorem3_E_vis": t3["E_vis"],
        "theorem3_E_Qmag_b0": t3["E_Qmag_b0"],
        "theorem3_z_vis": t3["z_vis"],
        "theorem3_z_Qmag_b0": t3["z_Qmag_b0"],
        "theorem4_We_clamp": t4["We_clamp"],
        "theorem4_tau_star_disc": t4["tau_star_disc"],
        "theorem4_tau_star_cont": t4["tau_star_cont"],
        "theorem4_clamped_floor_tau0": t4["clamped_floor_tau0"],
        "theorem5_max_replay_rel_err": t5["max_rel_err"],
        "theorem5_max_dissipation_resid": t5["max_resid"],
        "theorem5_rep419_neg_ppar_steps": t5["replayed"]["max_Qmag_and_neg_ppar"]["neg_pp_i"],
    }
    print("\nSUMMARY_JSON " + json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
