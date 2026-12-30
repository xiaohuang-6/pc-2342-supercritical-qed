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
import sympy as sp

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

    # Exact Coulomb screening breakdown scale: pi*sqrt(2)*alpha / sqrt(Delta_scr*) = 1 => Delta_scr* = 2*pi^2*alpha^2
    scr_eq = sp.solve(sp.pi * sp.sqrt(2) * alpha / sp.sqrt(D) - 1, D)[0]
    assert sp.simplify(scr_eq - 2 * sp.pi**2 * alpha**2) == 0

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
        # Screening factor exp(+2*pi*alpha/v)
        log10_scr = (2.0 * math.pi * G.ALPHA / v) / math.log(10.0)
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
            "log10_screening": log10_scr,
            "screening_factor": 10.0**log10_scr if log10_scr < 300 else None,
            "log10_residual_Zcr": log10_res,
            "residual_Zcr_factor": 10.0**log10_res,
            "log10_fixedZ_phys_shift": log10_fixZ_phys,
            "fixedZ_phys_shift_factor": 10.0**log10_fixZ_phys if log10_fixZ_phys < 300 else None,
            "cs_pole_linear_excess_at_matched_Delta": cs_lin_excess,
        })
    return rows


def main():
    os.makedirs("data", exist_ok=True)
    params = sympy_and_arb_wkb()
    atlas = build_atlas(params)
    out = {
        "schema": "pc-2342-t4/1",
        "scales_and_wkb": params,
        "detuning_atlas": atlas,
    }
    with open("data/results_t4.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Delta_scr* = {params['Delta_scr_star_keV']:.4f} keV")
    print(f"Delta_D*   = {params['Delta_D_star_keV']:.4f} keV (dE_rad={params['dE_rad_Zcr_keV']:.4f} keV)")
    print(f"Delta_res* = {params['Delta_res_star_eV']:.4f} eV")
    print(f"Delta_CS*  = {params['Delta_CS_pole_artifact_star_keV']:.2f} keV (non-Hermitian CS-pole artifact)")
    print("Wrote data/results_t4.json")


if __name__ == "__main__":
    main()
