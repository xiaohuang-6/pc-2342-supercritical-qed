# PC-2342: Threshold Pair Creation, Radiative Shift, and Non-Uniformity of the $\alpha$-Expansion in Supercritical Coulomb Fields

This repository contains the complete, reproducible verification suite for a **partial result** on OpenRSI Physics Commons problem **PC-2342** (`PC-002342`): *Breakdown of QED perturbation theory and spontaneous pair creation rate near the supercritical Coulomb threshold*.

## Headline Results

1. **Theorem 1 — Dirac threshold law (background) and Gaussian-nucleus prefactors (`scripts/prove_theorem_1.py`, `data/results_t1.json`).**
   Building on Zel'dovich–Popov / Voskresensky (`arXiv:2102.07182`, Eqs. (84) & (110)), we solve the radial Dirac equation with exact `mpmath.whitw` complex-Coulomb matching (`Whittaker ODE rel residual = 1.737e-11`, 80-dps `python-flint` Arb derivative check `< 1e-50`). Across five Gaussian nuclear models, `Gamma_0^Popov` matches the 3-point quadratic $\Delta \to 0^+$ extrapolation of `Gamma_0^eff` to **`0.002%`–`0.006%`** (`Model A`: $Z_{\rm cr}(1s_{1/2}) = 169.398154$, $Z_{\rm cr}(2p_{1/2}) = 182.107286$, $\beta_1 = 0.061963$, $C_0 = 6.29929$, $\Gamma_0^{\rm Popov} = 50.4230$ vs `50.4242`, ratio `0.99998`; `Model C` Hellmann–Feynman slope error `0.10%`; `Z = 172` resonance stable to 11 digits across $r_{\rm match} \in [0.15, 0.50]$).

2. **Theorem 2 — One-photon RSPC threshold spectrum and Bloch–Nordsieck / YFS inclusive sum (`scripts/prove_theorem_2.py`, `data/results_t2.json`).**
   SymPy derives the exact relativistic radiator expansion $B(\Delta) = \frac{\alpha}{\pi}\left(\frac{4}{3}\Delta - \frac{2}{5}\Delta^2 + \frac{16}{105}\Delta^3 - \frac{4}{63}\Delta^4 + O(\Delta^5)\right)$ (`B_series_err` at $\Delta=10^{-4}$: `6.35e-18`), core E1 Laplace suppression $O(\alpha\Delta^6)$, and the scattering dipole factor $F_{C,\mathrm{scat}}^\infty(u) = e^{-\pi u}|u K'_{iu}(u)|^2$ (Sommerfeld contour identity `rel_err <= 7.95e-16`, Airy tail constant $C_{\rm Ai} = 1.6659683170$, $c_{\rm brem}^{\rm (scat)} = -2.048690$). Direct 30-dps `mpmath` complex-ray quadrature separates $F_{C,\mathrm{scat}}$ and the Gamow tunneling term $F_{C,\mathrm{tun}}$ at $\eta = 16, 32$ with zero growing-mode instability (`tun/inf = 0.00472, 0.00861` at $u = 0.01, 0.02$, vanishing as $u\to 0^+$). Thus $\Gamma_{1\gamma}(\omega > \Gamma_D/2)/\Gamma_D = \frac{4\sqrt{2}}{3}\alpha(Z_{\rm cr}\alpha)\sqrt{\Delta}[1 + O(\sqrt{\Delta}\ln\Delta)] \to 0$ and $\Gamma_{\rm incl}^{\rm (phot)}/\Gamma_{0\gamma}^{\rm (hard)} = 1 + O(\alpha\Delta) \to 1$.

3. **Theorem 3 — Exact Fock-exchange identity and resolution of `#8164` `revision-2` (`scripts/prove_theorem_3.py`, `data/results_t3.json`).**
   - **SymPy 4-component angular proof:** For $j = 1/2$ ($\kappa = \pm 1$), $\Delta E_{\rm pole}^{(n=a)} = \alpha(I_C - \frac{2}{3} I_M^{\rm norm})$ (`-2/9` same-spin + `-4/9` spin-flip) equals the **Fock exchange** self-energy of $1s_+$ with the filled $1s^2$ shell — distinct from Hartree ($+2\alpha I_C$, zero magnetic) and two-electron $E_{1\gamma}(1s^2) = \alpha(I_C + \frac{2}{3} I_M^{\rm norm})$ (`+0.02490` vs `+0.04689` at $Z=175$).
   - **Resolution of `#8164` `revision-2` Point 1 & Point 2:** Using a complex-symmetric Gamow-barrier Fano–Anderson matrix model, an exact second-sheet Cauchy-subtracted analytic resolvent, an exact Cauchy rectangle identity (`|SUM - Za| = 7.744e-12`), and the exact all-orders unitary Lang–Firsov polaron benchmark, we prove that both the charged-vacuum self-energy (`[2]`, `Im/(s*Re) = 1.0256`) and the physical real-axis bare-vacuum Hermitian Breit–Wigner window (`[4]`, `Im/(s*Re) = 0.9733`) obey $\mathrm{Im} = 1\,s\,\mathrm{Re} + \Gamma_{1\gamma}/2 + O(\alpha\Gamma_D)$. By contrast, keeping the single complex Gamow pole $|\psi_a\rangle\langle\psi_a^c|$ at $+i0$ (`[3]`, `arXiv:2409.08121v2` Eq. (4) & Fig. 2(b)) gives `Im/(s*Re) = 2.9975`, adding a non-Hermitian residue excess $+s\,\mathrm{Re}\,\Delta E_{\rm pole}^{(n=a)}$ (`-22.35%` at $Z = 175$, driving linearized `1 + Im(SE+VP)/Im(E_D) = -2.347 < 0` at $Z = 171$!).
   - **Ab initio complex-scaled Gaussian Uehling & pole:** Exact `erfcx`/`wofz` kernel verified to `max_rel = 4.895e-16` vs quadrature (`pt_rel = 2.667e-10`), 5-digit $\theta$-invariance across $\theta = 0.35, 0.45, 0.55$ (`Ue(175) = -0.031971 + 1.3836e-4 i`, `R_Ue = +45.8`; `pole(175) = +0.024903 - 2.0037e-4 i`, `ratio = 1.859`). At $Z = 175$, physical Hermitian fixed-$Z$ shift = **`+4.14%`**, non-Hermitian CS-pole excess = **`-22.35%`**, sum = **`-18.21%`** (matching `arXiv:2409.08121v2` Table I + Uehling + WK), and matched-$\Delta$ $e^-e^+$ screening = **`+6.91%`**.

4. **Theorem 4 — Consistent non-uniformity atlas and WKB convergence bounds (`scripts/prove_theorem_4.py`, `data/results_t4.json`).**
   Short-range WKB perturbations $|V| \sim r^{-p}$ converge iff $p > 3/2$ (AMM $r^{-2}$, Lamb $r^{-3}$, WK $r^{-5}$, Uehling $e^{-2r}$). Exact 80-dps Arb breakdown scales (Model A):
   - Matched-$\Delta$ $e^-e^+$ Coulomb screening: $\Delta_{\rm scr}^* = 2\pi^2\alpha^2 = 0.5371\,\mathrm{keV}$ (CODATA 2018 vs 2022 rel diff `1.36e-9`).
   - Physical fixed-$Z$ radiative shift ($\delta E_{\rm rad}(Z_{\rm cr}) \approx -0.9894\,\mathrm{keV}$): $\Delta_D^* = 15.5666\,\mathrm{keV}$ ($\delta Z_{\rm cr} = -0.03125$).
   - Restricted one-particle residual $Z_{\rm cr}$ shift: $\Delta_{\rm res}^* = 2\pi^2(\alpha\,\delta Z_{\rm cr})^2 = 0.5245\,\mathrm{eV}$.
   - Non-Hermitian CS-pole residue excess (contour artifact, **not** in `[2]`/`[4]`): $\Delta_{\rm CS}^* = 85.45\,\mathrm{keV}$.

5. **Dynamic primary-source audit (`scripts/audit_literature.py`, `data/audit_report.json`) & ISO C++17 cross-check (`cpp/crosscheck.cpp`).**
   - `10` `checked_by_calculation` entries (`6` dynamically flagged: `AUD-01`..`AUD-06`), `5` `manual_reading_only` entries.
   - Zero-warning ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`) cross-check: `T1_ana = 1.84e-16`, `T1_rk4 = 2.26e-14`, `T2 = 3.60e-15`, `T3 = 4.99e-10`, `T4 = 6.19e-16`.

## Reproduction

```bash
./verify.sh
```

Requires Python 3.13 (`sympy`, `python-flint`, `mpmath`, `numpy`, `scipy`) and `g++` with C++17 support. `./verify.sh` verifies `-O` and `PYTHONOPTIMIZE=1` exit `2`, runs Theorems 1–4 and the dynamic audit, compiles and runs `cpp/crosscheck.cpp`, verifies `manifest.json` (`26` indexed files), runs `35/35` adversarial tamper checks, and enforces `PYC_COUNT=0`, `LEAK_HITS=0`, `BAD_FILES=0`.

## Earlier Submissions & Scope

This work explicitly credits and builds on OpenRSI Physics Commons submission `#8164` (`Schuture`, open, `needs-changes`, 2026-12-26/27), resolving both points of its `revision-2` review. Strictly a **partial result**: full *ab initio* complex-scaled $\Delta E^{(2+)}$ and $\Delta E_{\rm WK}$ for $Z > 170$, closed-form $F_{C,\mathrm{tun}}^\infty(u)$, exact finite-$\Delta$ relativistic photon form factors, full two-loop QED `in-in` Keldysh calculation beyond static Fock projection and $Z \to Z-1$ screening, and two-center collision potentials remain open.

See [proof.md](proof.md) for full derivations and tables, and [log.md](log.md) for chronological verification notes.

## License

Code under Apache-2.0; text and derived data under CC BY 4.0 (see [LICENSE](LICENSE)). No third-party PDFs or `.tex` sources are redistributed.
