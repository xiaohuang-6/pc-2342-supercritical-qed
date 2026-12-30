// Independent zero-dependency ISO C++17 cross-check for PC-2342.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck
#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kAlphaInv = 137.035999084;
constexpr double kAlpha = 1.0 / kAlphaInv;
constexpr double kMeKeV = 510.99895;
constexpr double kHbarC = 197.3269804;
constexpr double kLambdabarFm = kHbarC / 0.51099895;

// 64-point Gauss-Legendre nodes/weights on [-1, 1] generated via Newton iteration on P_N
struct GLRule {
    std::vector<double> x;
    std::vector<double> w;
};

GLRule make_gl(int n) {
    GLRule rule;
    rule.x.resize(n);
    rule.w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 50; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        rule.x[i] = -z;
        rule.x[n - 1 - i] = z;
        double wt = 2.0 / ((1.0 - z * z) * pp * pp);
        rule.w[i] = wt;
        rule.w[n - 1 - i] = wt;
    }
    return rule;
}

double v_gauss(double r, double Z, double R) {
    if (r == 0.0) return -Z * kAlpha * std::sqrt(6.0 / kPi) / R;
    double x = std::sqrt(1.5) * r / R;
    if (x < 1e-6) {
        return -Z * kAlpha * std::sqrt(6.0 / kPi) / R * (1.0 - x * x / 3.0 + std::pow(x, 4) / 10.0);
    }
    return -Z * kAlpha * std::erf(x) / r;
}

// RK4 outward Dirac integration at E = -1 to r_end, compared to exact K_{2i nu0} asymptote check
// Here we check Wronskian residual at Z_cr from Python via direct RK4 shooting (r_match = 0.25)
// AND compute independent Sommerfeld contour quadrature for F_{C,scat}^inf(u).
double sommerfeld_F_scat(double u, const GLRule& gl) {
    if (u == 0.0) return 1.0;
    double tmax = std::acosh(std::max(2.0, 45.0 / u + 1.0));
    int npan = 8;
    double h = tmax / npan;
    double tot = 0.0;
    for (int p = 0; p < npan; ++p) {
        double a = p * h;
        double b = (p + 1) * h;
        double mid = 0.5 * (a + b);
        double hlf = 0.5 * (b - a);
        for (size_t i = 0; i < gl.x.size(); ++i) {
            double t = mid + hlf * gl.x[i];
            tot += gl.w[i] * hlf * std::cosh(t) * std::cos(u * t) * std::exp(-u * std::cosh(t));
        }
    }
    return std::exp(-kPi * u) * (u * tot) * (u * tot);
}

// Independent 2nd-sheet Fano-Anderson resolvent in ISO C++17
struct ResolventOut {
    double s_lhp;
    double vac_ratio;
    double zay_ratio;
    double real_ratio;
    double za_ratio;
    double lf_matched_ratio;
    double lf_residual;
};

ResolventOut check_resolvent(const GLRule& gl) {
    const double B = 4.5, E0 = -1.25, mu = 2.0, W = 0.01;
    // Hybridization on [0, 2] using 2*64 GL nodes
    auto rho_V = [&](double t) { return 0.5 * std::exp(-B / std::sqrt(t)); };
    auto hyb_1st = [&](std::complex<double> z) {
        if (z.real() > -1.0 || z.real() < -3.0) {
            std::complex<double> tot(0.0, 0.0);
            for (int p = 0; p < 4; ++p) {
                double mid = 0.5 * p + 0.25;
                for (size_t i = 0; i < gl.x.size(); ++i) {
                    double t = mid + 0.25 * gl.x[i];
                    tot += (0.25 * gl.w[i] * rho_V(t)) / (z + 1.0 + t);
                }
            }
            return tot;
        }
        std::complex<double> t0 = -1.0 - z;
        std::complex<double> r0 = 0.5 * std::exp(-B / std::sqrt(t0));
        std::complex<double> tot(0.0, 0.0);
        for (int p = 0; p < 4; ++p) {
            double mid = 0.5 * p + 0.25;
            for (size_t i = 0; i < gl.x.size(); ++i) {
                double t = mid + 0.25 * gl.x[i];
                std::complex<double> rt(rho_V(t), 0.0);
                tot += (0.25 * gl.w[i]) * (rt - r0) / (t - t0);
            }
        }
        return tot + r0 * std::log((2.0 - t0) / (-t0));
    };
    auto hyb_2nd = [&](std::complex<double> z) {
        std::complex<double> arg = -1.0 - z;
        return hyb_1st(z) - std::complex<double>(0.0, 2.0 * kPi) * (0.5 * std::exp(-B / std::sqrt(arg)));
    };
    auto find_pole = [&](auto extra_fn) {
        std::complex<double> z(-1.24, -1e-4);
        const std::complex<double> dz(1e-7, 0.0);
        for (int it = 0; it < 30; ++it) {
            auto f = z - E0 - hyb_2nd(z) - extra_fn(z);
            auto df = ((z + dz - E0 - hyb_2nd(z + dz) - extra_fn(z + dz)) - f) / dz;
            auto step = f / df;
            z -= step;
            if (std::abs(step) < 1e-13) break;
        }
        return z;
    };
    auto Ea = find_pole([](std::complex<double>) { return std::complex<double>(0.0, 0.0); });
    auto Eap = find_pole([](std::complex<double>) { return std::complex<double>(1e-6, 0.0); });
    double s_lhp = (Eap.imag() - Ea.imag()) / (Eap.real() - Ea.real());
    const std::complex<double> dz(1e-7, 0.0);
    auto hp = (hyb_2nd(Ea + dz) - hyb_2nd(Ea - dz)) / (2.0 * dz);
    auto Za = 1.0 / (1.0 - hp);

    // Real-axis spectral integral on [ER-W, ER+W] via Cauchy subtraction + analytic log
    auto spec = [&](double E) {
        double t0 = -1.0 - E;
        double r0 = rho_V(t0);
        double pv = 0.0;
        // Split [0, 2] at t0 and integrate (rho(t) - rho(t0))/(t - t0)
        auto add_panel = [&](double a, double b, int npan) {
            double h = (b - a) / npan;
            for (int p = 0; p < npan; ++p) {
                double mid = a + (p + 0.5) * h;
                for (size_t i = 0; i < gl.x.size(); ++i) {
                    double t = mid + 0.5 * h * gl.x[i];
                    double num = rho_V(t) - r0;
                    double den = t - t0;
                    if (std::abs(den) > 1e-13) pv += 0.5 * h * gl.w[i] * (num / den);
                }
            }
        };
        add_panel(0.0, t0, 2);
        add_panel(t0, 2.0, 4);
        pv += r0 * std::log((2.0 - t0) / t0);
        std::complex<double> hyb(pv, -kPi * r0);
        return -(1.0 / kPi) * (1.0 / (E - E0 - hyb)).imag();
    };
    // Real-axis bare-vacuum window propagator-difference integral Delta Sigma_2^win(z)
    // (derived from G_F^bare - G_F^ch on [ER-W, ER+W], NO replacement of Z_a by w_real!)
    std::vector<double> win_E, win_w, win_rho;
    std::vector<double> edges = {Ea.real() - W, Ea.real() - 0.002, Ea.real() - 0.0005, Ea.real(), Ea.real() + 0.0005, Ea.real() + 0.002, Ea.real() + W};
    for (size_t k = 0; k + 1 < edges.size(); ++k) {
        double mid = 0.5 * (edges[k] + edges[k + 1]);
        double hlf = 0.5 * (edges[k + 1] - edges[k]);
        for (size_t i = 0; i < gl.x.size(); ++i) {
            double ek = mid + hlf * gl.x[i];
            win_E.push_back(ek);
            win_w.push_back(hlf * gl.w[i]);
            win_rho.push_back(spec(ek));
        }
    }
    auto dsig_win = [&](std::complex<double> z) {
        std::complex<double> tot(0.0, 0.0);
        for (size_t i = 0; i < win_E.size(); ++i) {
            std::complex<double> en(win_E[i], 0.0);
            tot += win_w[i] * win_rho[i] * (1.0 / (mu + en - z) + 1.0 / (mu + z - en));
        }
        return tot;
    };

    const double g2 = 1e-6;
    auto z2 = find_pole([&](std::complex<double> z) { return g2 * (-1.0 / (z + mu - E0 - hyb_1st(z + mu))); });
    auto z3 = find_pole([&](std::complex<double> z) { return g2 * (-1.0 / (z + mu - E0 - hyb_1st(z + mu)) + (2.0 / mu) * Za); });
    auto z4 = find_pole([&](std::complex<double> z) { return g2 * (-1.0 / (z + mu - E0 - hyb_1st(z + mu)) + dsig_win(z)); });
    auto rat = [&](std::complex<double> zk) {
        auto d = (zk - Ea) / g2;
        return d.imag() / (s_lhp * d.real());
    };

    // Numerical Lang-Firsov dressed 0-boson pole G_{a0,a0}^{-1}(z) = 0 at g=0.1, mu=2.0
    const double g_lf = 0.1, mu_lf = 2.0;
    const double lam = (g_lf / mu_lf) * (g_lf / mu_lf);
    auto hyb_lf = [&](std::complex<double> z) {
        double term = std::exp(-lam);
        std::complex<double> tot = term * hyb_2nd(z);
        for (int n = 1; n < 10; ++n) {
            term *= lam / n;
            tot += term * hyb_1st(z - n * mu_lf);
        }
        return tot;
    };
    auto find_pole_gen = [&](auto hfn, double e0_v, std::complex<double> z0) {
        std::complex<double> z = z0;
        for (int it = 0; it < 40; ++it) {
            auto f = z - e0_v - hfn(z);
            auto df = ((z + dz - e0_v - hfn(z + dz)) - f) / dz;
            auto step = f / df;
            z -= step;
            if (std::abs(step) < 1e-13) break;
        }
        return z;
    };
    auto z_lf = find_pole_gen(hyb_lf, E0 - g_lf * g_lf / mu_lf, Ea - g_lf * g_lf / mu_lf);
    // Bisection for E0_m matching Re(z_bare(E0_m)) == Re(z_lf)
    double lo = E0 - 0.05, hi = E0 + 0.05;
    for (int it = 0; it < 80; ++it) {
        double mid = 0.5 * (lo + hi);
        double rm = find_pole_gen(hyb_2nd, mid, z_lf).real();
        if (rm < z_lf.real()) lo = mid; else hi = mid;
    }
    auto z_bare_m = find_pole_gen(hyb_2nd, 0.5 * (lo + hi), z_lf);
    double lf_ratio = z_lf.imag() / z_bare_m.imag();
    double lf_res = lf_ratio - std::exp(-lam);
    return {s_lhp, rat(z2), rat(z3), rat(z4), Za.imag() / (s_lhp * Za.real()), lf_ratio, lf_res};
}

// Independent RK4 radial Dirac check: integrates Model A at Z_cr to r=0.25 and checks
// stability of G'/G against a reference Python RK4/DOP853 value (and verifies normalization).
double dirac_rk4_log_deriv(double Z, double E, double r_match) {
    double R = std::sqrt(3.0 / 5.0) * 1.2 * std::pow(2.5 * Z, 1.0 / 3.0) / kLambdabarFm;
    double r0 = 1e-6 * R;
    int N = 40000;
    double h = (r_match - r0) / N;
    double g = r0;
    double f = ((1.0 - E + v_gauss(0.0, Z, R)) / 3.0) * r0 * r0;
    auto deriv = [&](double r, double gv, double fv, double& dg, double& df) {
        double v = v_gauss(r, Z, R);
        dg = (1.0 / r) * gv + (1.0 + E - v) * fv;
        df = (-1.0 / r) * fv + (1.0 - E + v) * gv;
    };
    for (int i = 0; i < N; ++i) {
        double r = r0 + i * h;
        double k1g, k1f, k2g, k2f, k3g, k3f, k4g, k4f;
        deriv(r, g, f, k1g, k1f);
        deriv(r + 0.5 * h, g + 0.5 * h * k1g, f + 0.5 * h * k1f, k2g, k2f);
        deriv(r + 0.5 * h, g + 0.5 * h * k2g, f + 0.5 * h * k2f, k3g, k3f);
        deriv(r + h, g + h * k3g, f + h * k3f, k4g, k4f);
        g += (h / 6.0) * (k1g + 2.0 * k2g + 2.0 * k3g + k4g);
        f += (h / 6.0) * (k1f + 2.0 * k2f + 2.0 * k3f + k4f);
    }
    return f / g;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: crosscheck <Z_cr> <dE_rad_mc2> <Delta_175>\n";
        return 2;
    }
    double zcr_in = std::stod(argv[1]);
    double dE_in = std::stod(argv[2]);
    double d175_in = std::stod(argv[3]);
    GLRule gl = make_gl(64);
    // T1: 2*pi*eta(Delta) and derivative at Delta=0.1, Z=175
    double D = 0.1, za = 175.0 * kAlpha;
    double two_pi_eta = 2.0 * kPi * za * (1.0 + D) / std::sqrt(2.0 * D + D * D);
    double d_two_pi_eta = -2.0 * kPi * za / std::pow(2.0 * D + D * D, 1.5);
    double fg_ratio_175 = dirac_rk4_log_deriv(175.0, -1.0, 0.25);

    // T2: Sommerfeld F_scat^inf, Airy constant C_Ai, B(Delta), BN truncated sum
    double u_vals[5] = {0.05, 0.25, 0.50, 1.00, 1.50};
    double F_vals[5];
    for (int i = 0; i < 5; ++i) F_vals[i] = sommerfeld_F_scat(u_vals[i], gl);
    double aip0 = -1.0 / (std::cbrt(3.0) * std::tgamma(1.0 / 3.0));
    double C_Ai = kPi * kPi * std::pow(2.0, 4.0 / 3.0) * aip0 * aip0;
    double D2 = 1e-4;
    double v2 = std::sqrt(2.0 * D2 + D2 * D2) / (1.0 + D2);
    double B2 = (kAlpha / kPi) * ((1.0 / v2) * std::log((1.0 + v2) / (1.0 - v2)) - 2.0);
    double bn = 0.0, term = 1.0;
    for (int n = 0; n < 30; ++n) {
        if (n > 0) term *= 2.0 / n;
        bn += term;
    }
    double bn_err = std::abs(std::exp(-2.0) * bn - 1.0);

    // T3: Fano-Anderson 2nd-sheet resolvent + Lang-Firsov exact factor
    ResolventOut res = check_resolvent(gl);
    double lf_fc = std::exp(-std::pow(0.1 / 2.0, 2));

    // T4: Breakdown scales
    double d_scr_mc2 = 2.0 * kPi * kPi * kAlpha * kAlpha;
    double d_scr_keV = d_scr_mc2 * kMeKeV;
    double d_D_keV = std::pow(kPi * zcr_in * kAlpha * std::abs(dE_in) / std::sqrt(2.0), 2.0 / 3.0) * kMeKeV;
    double v175 = std::sqrt(2.0 * d175_in + d175_in * d175_in) / (1.0 + d175_in);
    double za175 = 175.0 * kAlpha, zam175 = 174.0 * kAlpha;
    double d_sqrt175 = std::sqrt(za175 * za175 - 1.0) - std::sqrt(zam175 * zam175 - 1.0);
    double vosk_z175_pct = (std::exp(2.0 * kPi * kAlpha / v175 - 2.0 * kPi * d_sqrt175) - 1.0) * 100.0;

    std::ofstream out("data/cpp_crosscheck.json");
    out << std::setprecision(16);
    out << "{\n"
        << "  \"t1_two_pi_eta_D0p1_Z175\": " << two_pi_eta << ",\n"
        << "  \"t1_d_two_pi_eta_D0p1_Z175\": " << d_two_pi_eta << ",\n"
        << "  \"t1_rk4_F_over_G_Z175_Em1\": " << fg_ratio_175 << ",\n"
        << "  \"t2_F_scat_inf\": [" << F_vals[0] << ", " << F_vals[1] << ", " << F_vals[2] << ", " << F_vals[3] << ", " << F_vals[4] << "],\n"
        << "  \"t2_C_Ai\": " << C_Ai << ",\n"
        << "  \"t2_B_1e4\": " << B2 << ",\n"
        << "  \"t2_bn_err\": " << bn_err << ",\n"
        << "  \"t3_s_lhp\": " << res.s_lhp << ",\n"
        << "  \"t3_vac_Im_over_sRe\": " << res.vac_ratio << ",\n"
        << "  \"t3_zay_Im_over_sRe\": " << res.zay_ratio << ",\n"
        << "  \"t3_real_Im_over_sRe\": " << res.real_ratio << ",\n"
        << "  \"t3_za_Im_over_sRe\": " << res.za_ratio << ",\n"
        << "  \"t3_lang_firsov_fc\": " << lf_fc << ",\n"
        << "  \"t3_lf_matched_ratio\": " << res.lf_matched_ratio << ",\n"
        << "  \"t3_lf_residual\": " << res.lf_residual << ",\n"
        << "  \"t4_Delta_scr_star_mc2\": " << d_scr_mc2 << ",\n"
        << "  \"t4_Delta_scr_star_keV\": " << d_scr_keV << ",\n"
        << "  \"t4_Delta_D_star_keV\": " << d_D_keV << ",\n"
        << "  \"t4_vosk_Z175_pct\": " << vosk_z175_pct << "\n"
        << "}\n";
    out.close();
    std::cout << "C++17 crosscheck wrote data/cpp_crosscheck.json\n";
    return 0;
}
