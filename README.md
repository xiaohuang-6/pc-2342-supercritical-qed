# PC-2342: Threshold Pair Creation, Radiative Shift, and Non-Uniformity of the $\alpha$-Expansion in Supercritical Coulomb Fields

This repository contains the complete, reproducible verification suite for a **partial result** on OpenRSI Physics Commons problem **PC-2342** (`PC-002342`): *Breakdown of QED perturbation theory and spontaneous pair creation rate near the supercritical Coulomb threshold*.

## Headline Results

1. **Theorem 1 — Dirac threshold law (background) and Gaussian-nucleus prefactors (`scripts/prove_theorem_1.py`, `data/results_t1.json`).**
   Building on Zel'dovich–Popov / Voskresensky (`arXiv:2102.07182`, Eqs. (84) & (110)), we solve the radial Dirac equation with exact `mpmath.whitw` complex-Coulomb matching (`Whittaker ODE rel residual = 1.737e-11`, 80-dps `python-flint` Arb derivative check `< 1e-50`). Across five Gaussian nuclear models, `Gamma_0^Popov` matches the 3-point quadratic $\Delta \to 0^+$ extrapolation of `Gamma_0^eff` to **`0.002%`–`0.006%`** (`Model A`: $Z_{\rm cr}(1s_{1/2}) = 169.398154$, $Z_{\rm cr}(2p_{1/2}) = 182.107286$, $\beta_1 = 0.061963$, $C_0 = 6.29929$, $\Gamma_0^{\rm Popov} = 50.4230$ vs `50.4242`, ratio `0.99998`; `Model C` Hellmann–Feynman slope error `0.10%`; `Z = 172` resonance stable to 11 digits across $r_{\rm match} \in [0.15, 0.50]$).

2. **Theorem 2 — One-photon RSPC threshold spectrum and Bloch–Nordsieck / YFS inclusive sum (`scripts/prove_theorem_2.py`, `data/results_t2.json`).**
   SymPy derives the exact relativistic radiator expansion $B(\Delta) = \frac{\alpha}{\pi}\left(\frac{4}{3}\Delta - \frac{2}{5}\Delta^2 + \frac{16}{105}\Delta^3 - \frac{4}{63}\Delta^4 + O(\Delta^5)\right)$ (`B_series_err` at $\Delta=10^{-4}$: `6.35e-18`), core E1 Laplace suppression $O(\alpha\Delta^6)$, and the scattering dipole factor $F_{C,\mathrm{scat}}^\infty(u) = e^{-\pi u}|u K'_{iu}(u)|^2$ (Sommerfeld contour identity `rel_err <= 7.95e-16`, Airy tail constant $C_{\rm Ai} = 1.6659683170$, $c_{\rm brem}^{\rm (scat)} = -2.048690$). Direct 30-dps `mpmath` complex-ray quadrature separates $F_{C,\mathrm{scat}}$ and the Gamow tunneling term $F_{C,\mathrm{tun}}$ at $\eta = 16, 32$ with zero growing-mode instability (`tun/inf = 0.00472, 0.00861` at $u = 0.01, 0.02$, vanishing as $u\to 0^+$). Thus $\Gamma_{1\gamma}(\omega > \Gamma_D/2)/\Gamma_D = \frac{4\sqrt{2}}{3}\alpha(Z_{\rm cr}\alpha)\sqrt{\Delta}[1 + O(\sqrt{\Delta}\ln\Delta)] \to 0$ and $\Gamma_{\rm incl}^{\rm (phot)}/\Gamma_{0\gamma}^{\rm (hard)} = 1 + O(\alpha\Delta) \to 1$.

3. **Theorem 3 — Exact Fock-exchange identity, conditional model analysis, and non-tautological `Z = 175` check (`scripts/prove_theorem_3.py`, `data/results_t3.json`).**
   - **SymPy 4-component angular proof:** For $j = 1/2$ ($\kappa = \pm 1$), $\Delta E_{\rm pole}^{(n=a)} = \alpha(I_C - \frac{2}{3} I_M^{\rm norm})$ (`-2/9` same-spin + `-4/9` spin-flip) equals the **Fock exchange** self-energy of $1s_+$ with the filled $1s^2$ shell — distinct from Hartree ($+2\alpha I_C$, zero magnetic) and two-electron $E_{1\gamma}(1s^2) = \alpha(I_C + \frac{2}{3} I_M^{\rm norm})$ (`+0.02490` vs `+0.04689` at $Z=175$).
   - **Conditional model analysis of `#8164` `revision-2` Point 1 (full `in-in` QED open):** Unconditional closure in full QED is withdrawn; Part 3B proves the fixed real-axis bare-vacuum propagator difference $\Delta\Sigma_2^{\rm win}(z)$ (no `w_real` scalar replacement) yields `Im/(s*Re) = 0.9733` (`0.9741` by direct zero-CS real-axis FWHM, `Im(dSig_win(E_R)) = 0.0`) vs charged vac (`[2]`, `1.0256`) and CS-pole (`[3]`, `2.9975`, Cauchy rectangle `abs_err = 7.744e-12`). Numerical solution of the exact dressed Lang–Firsov pole $G_{a0,a0}^{-1}(z)=0$ at $g=0.10, \mu=2.0$ gives `matched_ratio = 0.9974046` vs Franck–Condon `0.9975031`, residual `-9.850e-5` (at $g=0.05$: `-2.551e-5`, smooth $O(g^2)$).
   - **Non-tautological `Z = 175` check (`revision-2` Point 2):** Extracting $\mathrm{Re}\,\Delta E_{\rm SE}^{\rm indep}$ from 600-dpi tick-calibrated Fig. 3 (left panel, zero Table I input) minus exact Gaussian Uehling (`max_rel = 4.895e-16`, `pt_rel = 2.667e-10`, `Ue(175) = -0.031971 + 1.3836e-4 i`, `R_Ue = +45.8`) and Malyshev WK forward-predicts `R_1s(175) = 65.42` vs Table I `65.3` (`+0.18%`; `R_1s(180) = 24.38` vs `24.5`, `-0.50%`; diverges cleanly at $Z \ge 190$ above $Z_{\rm cr}(2p_{1/2}) = 182.11$). At $Z = 175$: phys fixed-$Z$ = **`+4.05% ± 0.10%`**, CS-pole excess = **`-22.35%`**, indep. sum = **`-18.29%`** vs Table-I **`-18.21%`** (`-0.08 pp`). At $Z = 171$, CS linearized width factor `= -2.347 < 0`.

4. **Theorem 4 — Consistent non-uniformity atlas & full Voskresensky WKB screening (`scripts/prove_theorem_4.py`, `data/results_t4.json`).**
   Short-range WKB perturbations $|V| \sim r^{-p}$ converge iff $p > 3/2$. SymPy derives the full `Z -> Z - 1` point-charge WKB ratio from Voskresensky (`arXiv:2102.07182`, Eqs. (84) & (110)), including the inner-barrier $-(1-\rho^2)^{1/2}$ term: $\exp\{2\pi\alpha/v - 2\pi[\sqrt{(Z\alpha)^2-1} - \sqrt{((Z-1)\alpha)^2-1}]\}$, giving **`-0.72%`** at $Z = 175$ (revising the earlier singular-only `+6.91%`). Including $|\kappa|=1$ (`+1/r^2`) and smooth `CubicSpline` $\Phi_{1s}(r)$, this point-charge formula reproduces finite-$1s$ WKB uniformly to **`+0.65`–`+0.81 pp`** across $\Delta \in [0.01, 0.3743]$ (`-0.35%` vs `-1.15%` at $Z_{\rm cr}, \Delta = 0.3743$). Exact 80-dps Arb breakdown scales (Model A, 600-dpi $\delta E_{\rm rad}(Z_{\rm cr}) = -1.0043\,\mathrm{keV}$):
   - Leading singular $Z \to Z - 1$ screening scale: $\Delta_{\rm scr}^* = 2\pi^2\alpha^2 = 0.5371\,\mathrm{keV}$ (exact rel `0.5380 keV`; full Voskresensky $Z_{\rm cr}$ root `0.4625 keV`; CODATA diff `1.36e-9`).
   - Physical fixed-$Z$ radiative shift: $\Delta_D^* = 15.7229\,\mathrm{keV}$ ($\delta Z_{\rm cr} = -0.03172$).
   - Restricted one-particle residual $Z_{\rm cr}$ shift: $\Delta_{\rm res}^* = 2\pi^2(\alpha\,\delta Z_{\rm cr})^2 = 0.5404\,\mathrm{eV}$.
   - Non-Hermitian CS-pole residue excess (absent in `[2]`/`[4]`): $\Delta_{\rm CS}^* = 85.45\,\mathrm{keV}$.

5. **Dynamic primary-source audit (`scripts/audit_literature.py`, `data/audit_report.json`) & ISO C++17 cross-check (`cpp/crosscheck.cpp`).**
   - `10` `checked_by_calculation` entries (`6` dynamically flagged: `AUD-01`..`AUD-06`), `5` `manual_reading_only` entries.
   - Zero-warning ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`) cross-check: `T1_ana = 1.84e-16`, `T1_rk4 = 2.26e-14`, `T2 = 3.60e-15`, `T3 = 4.99e-10`, `T4 = 6.19e-16`.

## Reproduction

```bash
./verify.sh
```

Requires Python 3.13 (`sympy`, `python-flint`, `mpmath`, `numpy`, `scipy`) and `g++` with C++17 support. `./verify.sh` verifies `-O` and `PYTHONOPTIMIZE=1` exit `2`, runs Theorems 1–4 and the dynamic audit, compiles and runs `cpp/crosscheck.cpp`, verifies `manifest.json` (`26` indexed files), runs `38/38` adversarial tamper checks, and enforces `PYC_COUNT=0`, `LEAK_HITS=0`, `BAD_FILES=0`.

## Earlier Submissions & Scope

This work explicitly credits and builds on OpenRSI Physics Commons submission `#8164` (`Schuture`, open, `needs-changes`, 2026-12-26/27). Strictly a **partial result**: full *ab initio* complex-scaled $\Delta E^{(2+)}$ and $\Delta E_{\rm WK}$ for $Z > 170$, closed-form $F_{C,\mathrm{tun}}^\infty(u)$, exact finite-$\Delta$ relativistic photon form factors, full two-loop QED `in-in` Keldysh calculation (including whether full QED reproduces the fixed-packet `1 s Re` or CS-pole `3 s Re` shift, and dynamical `e^-e^+` screening beyond static $Z \to Z - 1$), and two-center collision potentials remain open.

See [proof.md](proof.md) for full derivations and tables, and [log.md](log.md) for chronological verification notes.

## License

Code under Apache-2.0; text and derived data under CC BY 4.0 (see [LICENSE](LICENSE)). No third-party PDFs or `.tex` sources are redistributed.
