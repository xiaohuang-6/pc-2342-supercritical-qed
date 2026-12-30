"""Theorem 4: Consistent non-uniformity atlas and WKB barrier convergence bounds for PC-2342.

Strictly separates:
  (1) Matched physical detuning in full QED (e^-(1s)-e^+(E_+) Coulomb screening exp(+2*pi*alpha/v),
      breaking fixed-order alpha expansion at Delta_scr* = 2*pi^2*alpha^2 = 0.5371 keV).
  (2) Fixed nuclear charge Z (physical Hermitian radiative shift delta E_rad(Z_cr) < 0 enhances
      the rate as exp(pi*Z_cr*alpha*(-delta E_rad)/(sqrt(2)*Delta_D^(3/2))), breaking down at
      Delta_D* = (pi*Z_cr*alpha*|delta E_rad(Z_cr)|/sqrt(2))^(2/3)).
  (3) Restricted one-particle matched detuning (convergent short-range WKB integrals: Uehling,
      Wichmann-Kroll, anomalous magnetic moment r^{-2}, Lamb form factor r^{-3}; residual Z_cr
      shift Delta_res* = 2*pi^2*(alpha*delta Z_cr)^2 if comparing Z vs Z_D).
  (4) Non-Hermitian complex-scaled pole residue excess (arXiv:2409.08121v2 Eq. (4) contour
      prescription, NOT present in physical Hermitian [2] or [4]):
      s * Re(Delta E_pole) / Im(E_D) ~ -pi*Z*alpha*Re(Delta E_pole)/(sqrt(2)*Delta^(3/2)),
      with scale Delta_CS* = (pi*Z_cr*alpha*Re(Delta E_pole)/sqrt(2))^(2/3).
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _guard as G

import flint
import numpy as np
import sympy as sp
from scipy import integrate, interpolate, optimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prove_theorem_1 as T1

flint.ctx.dps = 80


def sympy_and_arb_wkb() -> dict:
    r, p, r1, D, alpha, Zcr, dE = sp.symbols("r p r1 Delta alpha Z_cr dE", positive=True)
    # WKB barrier integral convergence criterion for perturbation |delta V| ~ r^{-p}:
    # int_{r1}^inf r^{-p} / sqrt(1/r) dr = int_{r1}^inf r^{1/2 - p} dr
    # Converges iff p > 3/2!
    int_p2 = sp.integrate(r ** (sp.Rational(1, 2) - 2), (r, r1, sp.oo))       # AMM r^{-2}
    int_p3 = sp.integrate(r ** (sp.Rational(1, 2) - 3), (r, r1, sp.oo))       # Lamb r^{-3}
    int_p5 = sp.integrate(r ** (sp.Rational(1, 2) - 5), (r, r1, sp.oo))       # WK r^{-5}
    int_p1 = sp.integrate(r ** (sp.Rational(1, 2) - 1), (r, r1, r1 * 1000))   # Coulomb r^{-1} diverges as r_turn^{1/2} ~ 1/sqrt(Delta)!
    assert int_p2 == 2 / sp.sqrt(r1)
    assert int_p3 == sp.Rational(2, 3) / r1 ** sp.Rational(3, 2)
    assert int_p5 == sp.Rational(2, 7) / r1 ** sp.Rational(7, 2)

    # Full Voskresensky Eqs. (84)/(110) relativistic Coulomb WKB exponent (|kappa| = 1, m = 1):
    #   I(Z, D) = 2*pi*(Z*alpha / v(D) - sqrt((Z*alpha)^2 - 1)),  v(D) = sqrt(2D+D^2)/(1+D).
    # Under Z -> Z - 1 at matched physical detuning Delta, SymPy verifies:
    #   I(Z, D) - I(Z-1, D) = 2*pi*alpha/v(D) - 2*pi*(sqrt((Z*alpha)^2-1) - sqrt(((Z-1)*alpha)^2-1)).
    Z_sym = sp.symbols("Z", positive=True)
    v_D = sp.sqrt(2 * D + D**2) / (1 + D)
    I_vosk = 2 * sp.pi * (Z_sym * alpha / v_D - sp.sqrt((Z_sym * alpha) ** 2 - 1))
    wkb_shift_Z_m1 = I_vosk - I_vosk.subs(Z_sym, Z_sym - 1)
    wkb_expected = 2 * sp.pi * alpha / v_D - 2 * sp.pi * (sp.sqrt((Z_sym * alpha) ** 2 - 1) - sp.sqrt(((Z_sym - 1) * alpha) ** 2 - 1))
    assert sp.expand(wkb_shift_Z_m1 - wkb_expected) == 0

    # Leading singular breakdown condition (Delta -> 0+): pi*sqrt(2)*alpha / sqrt(Delta_scr*) = 1 => Delta_scr* = 2*pi^2*alpha^2
    scr_eq = sp.solve(sp.pi * sp.sqrt(2) * alpha / sp.sqrt(D) - 1, D)[0]
    assert sp.simplify(scr_eq - 2 * sp.pi**2 * alpha**2) == 0

    # Exact relativistic solution of 2*pi*alpha / v(D) = 1:
    c_al = 2 * flint.arb.pi() * (flint.arb(1) / flint.arb(str(G.ALPHA_2018_INV)))
    D_scr_rel_mc2 = float(1 / (1 - c_al**2).sqrt() - 1)

    # Exact fixed-Z shift breakdown scale: pi*Zcr*alpha*dE / (sqrt(2)*D^(3/2)) = 1
    dz_eq = sp.solve(sp.pi * Zcr * alpha * dE / (sp.sqrt(2) * D ** sp.Rational(3, 2)) - 1, D)[0]
    assert sp.simplify(dz_eq - (sp.pi * Zcr * alpha * dE / sp.sqrt(2)) ** sp.Rational(2, 3)) == 0

    # 80-dps Arb evaluations
    pi_a = flint.arb.pi()
    al_2018 = flint.arb(1) / flint.arb(str(G.ALPHA_2018_INV))
    al_2022 = flint.arb(1) / flint.arb(str(G.ALPHA_2022_INV))
    me_kev = flint.arb(str(G.M_E_KEV))

    D_scr_2018 = 2 * pi_a**2 * al_2018**2
    D_scr_2022 = 2 * pi_a**2 * al_2022**2
    scr_codata_rel_diff = float(abs(D_scr_2018 - D_scr_2022) / D_scr_2018)

    # Load Model A parameters dynamically from results_t1.json and results_t3.json (no magic fallbacks)
    with open("data/results_t1.json") as f:
        t1 = json.load(f)
    z_cr = t1["models"]["A"]["Z_cr_1s"]
    beta_1 = t1["models"]["A"]["beta_1_1s"]
    with open("data/results_t3.json") as f:
        t3 = json.load(f)
    dE_rad_zcr = t3["delta_E_rad_Zcr_est"]
    re_pole_z175 = next(row["Re_pole"] for row in t3["z_table_1s"] if abs(row["Z"] - 175.0) < 0.01)

    dZ_cr = dE_rad_zcr / beta_1
    za_a = flint.arb(str(z_cr)) * al_2018
    D_D_star = (pi_a * za_a * abs(flint.arb(str(dE_rad_zcr))) / flint.arb(2).sqrt()) ** (flint.arb(2) / 3)
    D_res_star = 2 * pi_a**2 * (al_2018 * flint.arb(str(dZ_cr))) ** 2
    D_cs_star = (pi_a * za_a * flint.arb(str(re_pole_z175)) / flint.arb(2).sqrt()) ** (flint.arb(2) / 3)

    # Full Voskresensky Eqs. (84)/(110) inner-term offset and root of full exponent == 1 at Z_cr
    zam_a = flint.arb(str(z_cr - 1.0)) * al_2018
    d_sqrt_zcr_a = (za_a**2 - 1).sqrt() - (zam_a**2 - 1).sqrt()
    c_full_a = c_al / (1 + 2 * pi_a * d_sqrt_zcr_a)
    D_scr_full_vosk_zcr_mc2 = float(1 / (1 - c_full_a**2).sqrt() - 1)
    # Full Voskresensky Z -> Z-1 ratio at Z = 175 (Delta read dynamically from results_t1.json)
    D_175 = next(r["Delta"] for r in t1["resonances_1s_ModelA"] if abs(r["Z"] - 175.0) < 0.01)
    za_175 = 175.0 * G.ALPHA
    zam_175 = 174.0 * G.ALPHA
    d_sqrt_175 = math.sqrt(za_175 * za_175 - 1.0) - math.sqrt(zam_175 * zam_175 - 1.0)
    v_175 = math.sqrt(2.0 * D_175 + D_175 * D_175) / (1.0 + D_175)
    z175_vosk_exp = 2.0 * math.pi * G.ALPHA / v_175 - 2.0 * math.pi * d_sqrt_175
    z175_vosk_pct = (math.exp(z175_vosk_exp) - 1.0) * 100.0
    z175_singular_only_pct = (math.exp(2.0 * math.pi * G.ALPHA / v_175) - 1.0) * 100.0

    # Sensitivity scan for delta E_rad(Z_cr) in [-0.5, -1.0, -1.5, -2.0] keV
    sens = []
    for kev in [-0.5, -1.0, -1.5, -2.0]:
        de_mc = abs(kev) / G.M_E_KEV
        ds = float((pi_a * za_a * flint.arb(str(de_mc)) / flint.arb(2).sqrt()) ** (flint.arb(2) / 3))
        dr = float(2 * pi_a**2 * (al_2018 * flint.arb(str(kev / G.M_E_KEV / beta_1))) ** 2)
        sens.append({"dE_rad_keV": kev, "Delta_D_star_mc2": ds, "Delta_D_star_keV": ds * G.M_E_KEV, "Delta_res_star_eV": dr * G.M_E_KEV * 1000.0})

    return {
        "wkb_integrals": {
            "p2_AMM": str(int_p2),
            "p3_Lamb": str(int_p3),
            "p5_WK": str(int_p5),
            "p1_Coulomb_finite": str(int_p1),
            "convergence_condition": "p > 3/2",
        },
        "Delta_scr_star_mc2": float(D_scr_2018),
        "Delta_scr_star_keV": float(D_scr_2018 * me_kev),
        "Delta_scr_star_rel_mc2": D_scr_rel_mc2,
        "Delta_scr_star_rel_keV": D_scr_rel_mc2 * G.M_E_KEV,
        "Delta_scr_full_Vosk_Zcr_keV": D_scr_full_vosk_zcr_mc2 * G.M_E_KEV,
        "Zcr_Vosk_d_sqrt": float(d_sqrt_zcr_a),
        "Z175_Delta_used": D_175,
        "Z175_Vosk_d_sqrt": d_sqrt_175,
        "Z175_point_Vosk_screening_pct": z175_vosk_pct,
        "Z175_singular_only_pct": z175_singular_only_pct,
        "screening_wkb_derivation_verified": True,
        "Delta_scr_star_80dps": str(D_scr_2018)[:30],
        "Delta_scr_codata2018_vs_2022_rel_diff": scr_codata_rel_diff,
        "Z_cr_used": z_cr,
        "beta_1_used": beta_1,
        "dE_rad_Zcr_mc2": dE_rad_zcr,
        "dE_rad_Zcr_keV": dE_rad_zcr * G.M_E_KEV,
        "dZ_cr": dZ_cr,
        "Delta_D_star_mc2": float(D_D_star),
        "Delta_D_star_keV": float(D_D_star * me_kev),
        "Delta_res_star_mc2": float(D_res_star),
        "Delta_res_star_eV": float(D_res_star * me_kev * 1000.0),
        "Re_pole_Z175_used": re_pole_z175,
        "Delta_CS_pole_artifact_star_mc2": float(D_cs_star),
        "Delta_CS_pole_artifact_star_keV": float(D_cs_star * me_kev),
        "dE_rad_sensitivity": sens,
    }


def build_atlas(params: dict) -> list:
    z_cr = params["Z_cr_used"]
    dE_rad = params["dE_rad_Zcr_mc2"]  # negative!
    dZ_cr = params["dZ_cr"]
    re_pole = params["Re_pole_Z175_used"]
    # Load g0 and c_brem from t1/t2
    g0 = 50.5371
    c_brem = -2.04869
    if os.path.exists("data/results_t1.json"):
        with open("data/results_t1.json") as f:
            g0 = json.load(f)["models"]["A"]["Gamma0_Popov"]
    if os.path.exists("data/results_t2.json"):
        with open("data/results_t2.json") as f:
            c_brem = json.load(f)["c_brem"]["c_brem_scat"]

    rows = []
    for D in [1e-6, 1e-5, 1e-4, 5e-4, 1e-3, 5e-3, 1e-2, 3e-2, 1e-1, 3e-1]:
        v = math.sqrt(2.0 * D + D * D) / (1.0 + D)
        L = (1.0 / v) * math.log((1.0 + v) / (1.0 - v)) - 2.0
        B_D = (G.ALPHA / math.pi) * L
        za = z_cr * G.ALPHA
        eta = za * (1.0 + D) / math.sqrt(2.0 * D + D * D)
        tau_c = za / ((2.0 * D) ** 1.5)
        r_1g = B_D * (2.0 * math.pi * eta - math.log(0.5 * g0 * tau_c) + c_brem)
        # Full Voskresensky Eqs. (84)/(110) Z -> Z-1 screening factor:
        # exp{2*pi*alpha/v - 2*pi*[sqrt((Z*alpha)^2-1) - sqrt(((Z-1)*alpha)^2-1)]}
        d_sqrt_zcr = math.sqrt(za * za - 1.0) - math.sqrt(((z_cr - 1.0) * G.ALPHA) ** 2 - 1.0)
        log10_scr_sing = (2.0 * math.pi * G.ALPHA / v) / math.log(10.0)
        log10_scr = (2.0 * math.pi * G.ALPHA / v - 2.0 * math.pi * d_sqrt_zcr) / math.log(10.0)
        # Residual Z_cr shift exp(-2*pi*alpha*dZ_cr / v)
        log10_res = (-2.0 * math.pi * G.ALPHA * dZ_cr / v) / math.log(10.0)
        # Physical fixed-Z shift factor (using dE_rad(Z_cr) < 0 => enhances!)
        D_full = D - dE_rad  # > D
        log10_fixZ_phys = (-2.0 * math.pi * za * ((1.0 + D_full) / math.sqrt(2.0 * D_full + D_full**2) - (1.0 + D) / math.sqrt(2.0 * D + D**2))) / math.log(10.0)
        # Non-Hermitian CS-pole residue excess linearized s*Re(pole)/Im(E_D) = -2*pi*za*Re(pole)/(2D+D^2)^(3/2)
        cs_lin_excess = -2.0 * math.pi * za * re_pole / ((2.0 * D + D * D) ** 1.5)
        rows.append({
            "Delta_mc2": D,
            "Delta_keV": D * G.M_E_KEV,
            "B_Delta": B_D,
            "Gamma_1g_reg_over_Gamma_D": r_1g,
            "log10_screening_full_Vosk": log10_scr,
            "screening_full_Vosk_factor": 10.0**log10_scr if log10_scr < 300 else None,
            "log10_screening_singular_only": log10_scr_sing,
            "log10_residual_Zcr": log10_res,
            "residual_Zcr_factor": 10.0**log10_res,
            "log10_fixedZ_phys_shift": log10_fixZ_phys,
            "fixedZ_phys_shift_factor": 10.0**log10_fixZ_phys if log10_fixZ_phys < 300 else None,
            "cs_pole_linear_excess_at_matched_Delta": cs_lin_excess,
        })
    return rows


def finite_1s_screening_wkb_check(z_cr: float, d_175: float) -> list:
    """Compare the FULL Voskresensky Eqs. (83)/(84)/(110) point-charge Z -> Z-1 WKB shift
    2*pi*alpha/v - 2*pi*[sqrt((Z*alpha)^2-1) - sqrt(((Z-1)*alpha)^2-1)] against numerical WKB
    integration using the actual Model A critical 1s_1/2 radial density Phi_1s(r) and exact
    kappa = -1 centrifugal term (p*^2 = (E-V)^2 - 1 - 1/r^2). Smooth CubicSpline avoids kinks."""
    R = T1.r_rms_compton(z_cr, "A")
    r_max = 6.0
    r0 = 1e-6 * R
    V0 = T1.v_gauss_real(0.0, z_cr, R)
    rs = np.geomspace(r0, r_max, 800)
    def rhs(r, y):
        g, f = y
        v = T1.v_gauss_real(r, z_cr, R)
        return [(1.0 / r) * g + (-v) * f, (-1.0 / r) * f + (2.0 + v) * g]
    sol = integrate.solve_ivp(rhs, (r0, r_max), [r0, ((2.0 + V0) / 3.0) * r0 * r0], method="DOP853", t_eval=rs, rtol=1e-11, atol=1e-14)
    assert sol.success
    gs, fs = sol.y[0], sol.y[1]
    rho = gs * gs + fs * fs
    dr = np.diff(rs)
    mid_rho = 0.5 * (rho[:-1] + rho[1:])
    mid_r = 0.5 * (rs[:-1] + rs[1:])
    q_in = np.concatenate([[0.0], np.cumsum(mid_rho * dr)])
    norm = q_in[-1]
    q_in /= norm
    mid_rho_n = mid_rho / norm
    tail_inv = np.concatenate([np.cumsum((mid_rho_n * dr / mid_r)[::-1])[::-1], [0.0]])
    phi_vals = np.where(rs > 1e-12, q_in / np.maximum(rs, 1e-12) + tail_inv, tail_inv[0])
    assert np.all(phi_vals <= (1.0 / np.maximum(rs, 1e-12)) * (1.0 + 1e-6)), "Phi_1s(r) must satisfy <= 1/r!"
    phi_spline = interpolate.CubicSpline(rs, phi_vals)

    def phi_1s(r_val: float) -> float:
        if r_val >= rs[-1]:
            return 1.0 / r_val
        return float(phi_spline(r_val))

    za = z_cr * G.ALPHA
    zam = (z_cr - 1.0) * G.ALPHA
    d_sqrt = math.sqrt(za * za - 1.0) - math.sqrt(zam * zam - 1.0)
    out = []
    for D in [0.01, 0.05, 0.10, d_175]:
        v_pos = math.sqrt(2.0 * D + D * D) / (1.0 + D)
        singular_shift = 2.0 * math.pi * G.ALPHA / v_pos
        full_vosk_shift = singular_shift - 2.0 * math.pi * d_sqrt
        # Exact turning points of 1 - (-1 - D + za/r)^2 + 1/r^2 = 0 (Voskresensky Eq. (83), |kappa|=1)
        A_q = D * D + 2.0 * D
        B_q = -2.0 * za * (1.0 + D)
        C_q = za * za - 1.0
        disc = math.sqrt(B_q * B_q - 4.0 * A_q * C_q)
        r1_u = (-B_q - disc) / (2.0 * A_q)
        r2_u = (-B_q + disc) / (2.0 * A_q)

        def f_s(r):
            return 1.0 - (-1.0 - D + za / r - G.ALPHA * phi_1s(r)) ** 2 + 1.0 / (r * r)

        r1_s = optimize.brentq(f_s, 0.5 * r1_u, 1.5 * r1_u, xtol=1e-12)
        r2_s = optimize.brentq(f_s, 0.7 * r2_u, 1.2 * r2_u, xtol=1e-12)

        def p_u(r):
            val = 1.0 - (-1.0 - D + za / r) ** 2 + 1.0 / (r * r)
            return math.sqrt(val) if val > 0.0 else 0.0

        def p_s(r):
            val = f_s(r)
            return math.sqrt(val) if val > 0.0 else 0.0

        def wkb_int(pfn, a, b):
            mid = 0.5 * (a + b)
            hlf = 0.5 * (b - a)
            val, _ = integrate.quad(lambda u: pfn(mid + hlf * math.sin(u)) * hlf * math.cos(u), -0.5 * math.pi, 0.5 * math.pi, epsabs=1e-9, epsrel=1e-8, limit=200)
            return 2.0 * val

        iu = wkb_int(p_u, r1_u, r2_u)
        ana_u = 2.0 * math.pi * (za / v_pos - math.sqrt(za * za - 1.0))
        assert abs(iu - ana_u) < 1e-6, f"Voskresensky Eq. (83)/(84) integral mismatch: {iu} vs {ana_u}"
        i_s = wkb_int(p_s, r1_s, r2_s)
        num_shift = iu - i_s
        out.append({
            "Delta_mc2": D,
            "r_turn_inner_kappa1": r1_u,
            "r_turn_outer_kappa1": r2_u,
            "full_Vosk_Zcr_shift": full_vosk_shift,
            "singular_only_2pi_alpha_over_v": singular_shift,
            "exact_1s_WKB_kappa1_shift": num_shift,
            "exp_full_Vosk_Zcr_pct": (math.exp(full_vosk_shift) - 1.0) * 100.0,
            "exp_singular_only_pct": (math.exp(singular_shift) - 1.0) * 100.0,
            "exp_exact_1s_WKB_kappa1_pct": (math.exp(num_shift) - 1.0) * 100.0,
            "diff_1s_minus_point_Vosk_pp": (math.exp(num_shift) - math.exp(full_vosk_shift)) * 100.0,
        })
    return out


def main():
    os.makedirs("data", exist_ok=True)
    params = sympy_and_arb_wkb()
    atlas = build_atlas(params)
    scr_wkb = finite_1s_screening_wkb_check(params["Z_cr_used"], params["Z175_Delta_used"])
    out = {
        "schema": "pc-2342-t4/3",
        "scales_and_wkb": params,
        "finite_1s_screening_wkb_check": scr_wkb,
        "detuning_atlas": atlas,
    }
    with open("data/results_t4.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Delta_scr* = {params['Delta_scr_star_keV']:.4f} keV (exact rel: {params['Delta_scr_star_rel_keV']:.4f} keV; full Vosk Z_cr root: {params['Delta_scr_full_Vosk_Zcr_keV']:.4f} keV)")
    print(f"Z=175 full Vosk Z->Z-1 = {params['Z175_point_Vosk_screening_pct']:+.2f}% (singular-only 2pi*a/v = {params['Z175_singular_only_pct']:+.2f}%)")
    print(f"Delta_D*   = {params['Delta_D_star_keV']:.4f} keV (dE_rad={params['dE_rad_Zcr_keV']:.4f} keV)")
    print(f"Delta_res* = {params['Delta_res_star_eV']:.4f} eV")
    print(f"Delta_CS*  = {params['Delta_CS_pole_artifact_star_keV']:.2f} keV (non-Hermitian CS-pole artifact)")
    for row in scr_wkb:
        print(f"  1s-WKB(k=1) D={row['Delta_mc2']:.4f}: point_Vosk={row['exp_full_Vosk_Zcr_pct']:+.2f}%, 1s-WKB={row['exp_exact_1s_WKB_kappa1_pct']:+.2f}% (diff={row['diff_1s_minus_point_Vosk_pp']:+.2f} pp, sing_only={row['exp_singular_only_pct']:+.2f}%)")
    print("Wrote data/results_t4.json")


if __name__ == "__main__":
    main()
