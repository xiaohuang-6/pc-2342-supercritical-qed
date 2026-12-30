# Detailed Proofs and Verification Results for PC-2342

Units throughout: $\hbar = c = m_e = 1$, $\alpha = 1/137.035999084$ (CODATA 2018; CODATA 2022 sensitivity check `< 1.4e-9` relative), $\lambdabar_C = 386.15926784\,\mathrm{fm}$, $m_e c^2 = 510.99895\,\mathrm{keV}$.

## Conventions & Background Credit

- **Dirac threshold law (background):** Popov (1970, 1971), Zel'dovich & Popov (*Sov. Phys. Usp.* **14**, 673, 1972; DOI `10.1070/pu1972v014n06abeh004735`), and Voskresensky (*Universe* **7**, 104, 2021, `arXiv:2102.07182`, Eqs. (84) and (110); DOI `10.3390/universe7040104`).
- **SE–VP near-cancellation at diving (background):** Gyulassy (*Phys. Rev. Lett.* **33**, 921, 1974), Rinker & Wilets (*Phys. Rev. A* **12**, 748, 1975), Soff, Schlüter, Müller, & Greiner (*Phys. Rev. Lett.* **48**, 1465, 1982), Soff & Mohr (*Phys. Rev. A* **38**, 5066, 1988), and Malyshev et al. (*Phys. Rev. A* **106**, 012806, 2022, `arXiv:2209.00463`, Tables I, II, VI, VII, VIII).
- **Primary supercritical calculation & prior submission:** Zaytsev, Yerokhin, Keitel, & Oreshkina (*Phys. Rev. D* **114**, 056006, 2026, `arXiv:2409.08121v2`, DOI `10.1103/895d-7cpx`), and prior OpenRSI submission `#8164` (`Schuture`, open, `needs-changes`, `revision-1`/`revision-2`).
- **Complex-scaling sign convention:** Under $r \to r e^{i\theta}$ ($\theta > 0$), the negative-energy continuum $E = -\sqrt{1 + p^2 e^{-2i\theta}}$ rotates into the upper half-plane ($\mathrm{Im}\,E > 0$), exposing submerged positron resonances at $E_D = -E_+ = -1 - \Delta_D + i\Gamma_D/2$ with $\Delta_D, \Gamma_D > 0$. Thus $s = \frac{1}{2}\frac{d\Gamma_D}{dE_R} = -\frac{2\pi Z\alpha}{(2\Delta+\Delta^2)^{3/2}}\mathrm{Im}\,E_D < 0$: attractive perturbations ($\mathrm{Re}\,\delta V < 0$, e.g. Uehling) yield $\mathrm{Im}\,\delta E > 0$, repulsive perturbations ($\mathrm{Re}\,\delta V > 0$, e.g. self-energy) yield $\mathrm{Im}\,\delta E < 0$, and real-photon RSPC yields $+\Gamma_{1\gamma}/2 > 0$.

---

## Theorem 1 — Threshold Law & Gaussian-Nucleus Prefactors

For $V_{\rm nuc}(r) = -\frac{Z\alpha}{r}\mathrm{erf}\!\left(\sqrt{\frac{3}{2}}\frac{r}{R_{\rm rms}}\right)$, SymPy verifies:
- $\sqrt{\Delta}\,\eta(\Delta) = Z\alpha\left(\frac{1}{\sqrt{2}} + \frac{3}{4\sqrt{2}}\Delta - \frac{5}{32\sqrt{2}}\Delta^2 + \frac{7}{128\sqrt{2}}\Delta^3 + O(\Delta^4)\right)$,
- $\frac{d(2\pi\eta)}{d\Delta} = -\frac{2\pi Z\alpha}{(2\Delta + \Delta^2)^{3/2}}$ (100-dps Arb finite-difference error `< 1e-50`),
- At $E = -1, \kappa = -1$, the pure-Coulomb Dirac system reduces identically to $r^2 G'' + r G' + (\nu_0^2 - 2 Z_{\rm cr}\alpha r) G = 0$ ($\nu_0 = \sqrt{(Z_{\rm cr}\alpha)^2 - 1}$), solved by $K_{2i\nu_0}(\sqrt{8 Z_{\rm cr}\alpha r})$.

Using `DOP853` outward shooting matched to 50-dps `mpmath.whitw` (`Whittaker ODE rel residual = 1.737e-11`; `C0` and `Gamma0_Popov` matched against 3-point quadratic Lagrange extrapolation of `Gamma0_eff(Delta)` as $\Delta \to 0^+$ from $Z_{\rm cr} + \{0.6, 1.0, 1.5\}$):

| Model | $R_{\rm rms}(Z_{\rm cr})$ [fm] | $Z_{\rm cr}(1s_{1/2})$ | $Z_{\rm cr}(2p_{1/2})$ | $\beta_1$ | $C_0$ ($r_{\rm end}=6$) | $\Gamma_0^{\rm Popov}$ | $\Gamma_0^{\rm fit}$ | Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 6.9803 | 169.398154 | 182.107286 | 0.061963 | 6.29929 | 50.4230 | 50.4242 | 0.99998 |
| B | 6.8451 | 169.165760 | 181.723254 | 0.062633 | 6.24593 | 49.6404 | 49.6420 | 0.99997 |
| C | 7.0000 | 169.431874 | 181.731464 | 0.063371 | 6.30706 | 50.5375 | 50.5387 | 0.99998 |
| R1.5 | 1.5000 | 156.421302 | — | 0.119093 | 3.82521 | 20.1358 | 20.1369 | 0.99994 |
| R3.0 | 3.0000 | 161.149427 | — | 0.090635 | 4.61617 | 28.4635 | 28.4623 | 1.00004 |

Model C fixed-$R$ Hellmann–Feynman slope check gives `0.063437` vs `0.063371` (`0.103%`). At $Z = 172$, $E_D = -1.167216782993 + 7.9669853527\times 10^{-6}\,i$ across $r_{\rm match} \in \{0.15, 0.20, 0.35, 0.50\}$. Critical $C_0$ converges across $r_{\rm end} = 3.0, 4.5, 6.0, 8.0$ (`6.29842, 6.29922, 6.29929, 6.29930`). Independent ISO C++17 RK4 shooting at $Z = 175, E = -1, r_{\rm match} = 0.25$ matches Python `DOP853` to `2.26e-14`.

---

## Theorem 2 — One-Photon RSPC & Inclusive Photon Sum

SymPy verifies the relativistic Bloch–Nordsieck radiator expansion ($v = \sqrt{2\Delta+\Delta^2}/(1+\Delta)$):
$$B(\Delta) = \frac{\alpha}{\pi}\left[\frac{1}{v}\ln\!\left(\frac{1+v}{1-v}\right) - 2\right] = \frac{\alpha}{\pi}\left(\frac{4}{3}\Delta - \frac{2}{5}\Delta^2 + \frac{16}{105}\Delta^3 - \frac{4}{63}\Delta^4 + O(\Delta^5)\right),$$
verified at $\Delta = 10^{-4}$ to `6.35e-18` (80-dps Arb), and verifies $\int_0^\infty \omega^3 e^{-A\omega}\,d\omega = 6/A^4$, giving core ($r \le r_{\rm cut}$) E1 suppression $\Gamma_{1\gamma}^{\rm (core)}/\Gamma_D \propto \alpha \Delta^6 / (Z_{\rm cr}\alpha)^4$.

For barrier-exit emission ($u = Z\alpha\omega/(2\Delta)^{3/2}$), decomposing $H_0^+ = G_0 + i F_0$ separates $F_C(\eta, u) = F_{C,\mathrm{scat}}(\eta, u) + F_{C,\mathrm{tun}}(\eta, u)$:
- Exact $\eta \to \infty$ scattering factor $F_{C,\mathrm{scat}}^\infty(u) = e^{-\pi u}|u K'_{iu}(u)|^2$: agrees with the Sommerfeld contour integral to `rel_err <= 7.95e-16` across $u \in [0.02, 2.00]$ (C++17 GL check `3.60e-15`), satisfies $F_{C,\mathrm{scat}}^\infty(0) = 1$, Airy tail $C_{\rm Ai} = \pi^2 2^{4/3}[\mathrm{Ai}'(0)]^2 = 1.6659683169793395\ldots$ (80-dps Arb), and $c_{\rm brem}^{\rm (scat)} = -2.048690$.
- Direct 30-dps `mpmath` complex-ray quadrature (zero growing-mode instability, adaptive oscillatory sub-panels above $\rho = 2.0$) confirms:
  - $u = 0.05$: $\eta = 16 \to (0.97252, 0.03025)$, $\eta = 32 \to (0.98715, 0.02051)$;
  - $u = 0.25$: $\eta = 16 \to (0.89861, 0.09700)$, $\eta = 32 \to (0.94933, 0.08074)$;
  - $u = 0.50$: $\eta = 16 \to (0.77450, 0.12999)$, $\eta = 32 \to (0.88320, 0.11939)$;
  - Small-$u$ tunneling at $\eta = 32$: `tun/inf = 0.00472` ($u = 0.01$), `0.00861` ($u = 0.02$), vanishing linearly as $u \to 0^+$.
- Regulated at $\omega_{\rm min} = \Gamma_D/2$ (evaluated via overflow/underflow-free $2\pi\eta - \ln(\frac{1}{2}\Gamma_0\tau_c) + c_{\rm brem}$):
  $$\frac{\Gamma_{1\gamma}(\Delta; \omega > \Gamma_D/2)}{\Gamma_D(\Delta)} = \frac{4\sqrt{2}}{3}\alpha(Z_{\rm cr}\alpha)\sqrt{\Delta}\bigl[1 + O(\sqrt{\Delta}\ln\Delta)\bigr] \to 0.$$
- Bloch–Nordsieck / YFS resummation cancels the IR logarithm identically (`N=25, X=2` truncation error `0.0` in float64), giving $\Gamma_{\rm incl}^{\rm (phot)}(\Delta)/\Gamma_{0\gamma}^{\rm (hard)}(\Delta) = 1 + O(\alpha\Delta) \to 1$.

---

## Theorem 3 — Fock-Exchange Identity, Conditional Model Proof, and Non-Tautological `Z = 175` Check

### Part 3A: Exact Angular & Contour Identity (SymPy)

For any $j_a = 1/2$ state ($\kappa = \pm 1$), 4-component spherical-spinor integration proves:
- Crossing the $n = a$ pole across $C_F$ inserts $\Delta G_{n=a} = -2\pi i\,\delta(\omega)\sum_{m_n=\pm 1/2}|\psi_{a,m_n}\rangle\langle\psi_{a,m_n}^c|$ with prefactor $2i\alpha(-2\pi i)/(4\pi) = +\alpha$.
- $\Delta E_{\rm pole}^{(n=a)} = \alpha(I_C - \frac{2}{3} I_M^{\rm norm})$ (`-2/9` same-spin, `-4/9` spin-flip), which equals the exact **Fock exchange** self-energy of $1s_+$ with the filled $1s^2$ shell.
- By contrast, the **Hartree** direct interaction with $1s^2$ is $+2\alpha I_C$ (zero magnetic term), and the two-electron interaction energy is $E_{1\gamma}(1s^2) = \mathrm{Direct}(+,-) - \mathrm{Exchange}(+,-) = \alpha(I_C + \frac{2}{3} I_M^{\rm norm})$.
- Scaling algebra: $(1 + is) R_{\rm vac} + (1 + is)^2 R_{\rm pole}$ has imaginary part $s(R_{\rm vac} + R_{\rm pole}) + s R_{\rm pole} = s R_{\rm CS,+} + s R_{\rm pole}$.

### Part 3B: Conditional Model Analysis of `#8164` `revision-2` Point 1 (Full `in-in` QED Open)

*Scope revision (honest narrowing):* We **withdraw** the unconditional claim that `#8164` `revision-2` Point 1 is closed in full relativistic QED. What is proved rigorously below is a **model-level result** for (a) a fixed bare-vacuum wave packet in the real-energy Dirac eigenbasis (via the exact second-order propagator difference, without replacing $Z_a$ by a real scalar) and (b) the exact all-orders unitary Lang–Firsov polaron benchmark (solved numerically from $G_{a0,a0}^{-1}(z)=0$). Whether full two-loop `in-in` Keldysh QED for a decaying empty-$1s$ nucleus produces the fixed-packet (`1 s Re`) or complex-scaled single-pole (`3 s Re`) width shift remains strictly **open**.

From the second-order Fock self-energy operator in the real-energy eigenbasis, subtracting the charged vacuum ($n_k = 1$ for $E_k < -1$) from a fixed bare-vacuum wave packet whose empty level has real normalized density $\rho_a(E_n)$ on $[E_R - W, E_R + W]$ yields the propagator difference $G_F^{\rm bare} - G_F^{\rm ch} = -2\pi i\,\delta(\omega - E_n)\mathbf{1}_{E_n\in[E_R-W,E_R+W]}$, hence the explicit integral
$$\Delta\Sigma_2^{\rm win}(z) = g^2 \int_{E_R - W}^{E_R + W} dE_n\,\rho_a(E_n)\!\left(\frac{1}{\mu + E_n - z} + \frac{1}{\mu + z - E_n}\right),$$
evaluated directly by composite Gauss–Legendre quadrature (zero replacement of $Z_a$ by `w_real`). On the real axis ($E = E_R$, $\mu > 2W$), $\mathrm{Im}\,\Delta\Sigma_2^{\rm win}(E_R) = 0$ identically (`0.00e+00`).

| Prescription | Physical Meaning | $\mathrm{Im}\,\delta E / (s\,\mathrm{Re}\,\delta E)$ | Anomalous $-\alpha/\Delta^{3/2}$ term? |
|---|---|---:|---|
| `[2]` Charged vac ($E_F = -1$, $a$ at $-i0$) | Hole in charged vacuum $\|\widetilde{0}\rangle$ | `1.0256` | No |
| `[4]` Real-axis bare-vac integral $\Delta\Sigma_2^{\rm win}(z)$ | Fixed real-energy packet in $\|0_{\rm in}\rangle$ | `0.9733` (pole), `0.9741` (real FWHM) | No |
| `[3]` Complex-scaled single pole (`2409.08121v2` Eq. (4)) | Non-Hermitian $\|\psi_a\rangle\langle\psi_a^c\|$ kept at $+i0$ | `2.9975` | Yes ($+s\,\mathrm{Re}\,\Delta E_{\rm pole}$) |

- **Direct real-axis FWHM check (zero complex scaling):** Peak-tracking and `brentq` half-max root-finding on $\rho_a^{\rm full}(E) = -\frac{1}{\pi}\mathrm{Im}[E - E_0 - \Sigma_0(E+i0^+) - \Sigma_2^{\rm bare}(E+i0^+)]^{-1}$ gives $\delta(\Gamma_{\rm FWHM}/2)/(s_{\rm real}\,\delta E_{\rm peak}) = 0.9741$ (matching the 2nd-sheet pole `0.9733`).
- **Cauchy rectangle identity:** Integrating $G_{\rm 2nd} - G_{\rm 1st}$ clockwise around $[E_R - W, E_R + W] \times [-H, -10^{-9}]$ (`W = 0.01, H = 0.02`) yields `top` (`0.9749548 + 1.8e-10 i`) + `wings` (`0.0092177 + 0.0028586 i`) = `Za` (`0.9841724 + 0.0028586 i`, **`|SUM - Za| = 7.744e-12`**), isolating the exact contour difference between `[4]` and `[3]`.
- **Numerical all-orders unitary Lang–Firsov benchmark:** Solving the dressed 0-boson pole $G_{a0,a0}^{-1}(z) = z - (E_0 - g^2/\mu) - \sum_{n=0}^{9} \frac{\lambda^n e^{-\lambda}}{n!}\Sigma_0(z - n\mu) = 0$ ($\lambda = (g/\mu)^2$, $\mu = 2.0$) and matching $\mathrm{Re}\,E_a^{\rm LF} = \mathrm{Re}\,E_a^{(0)}(E_0')$ numerically (cross-checked in ISO C++17 to `< 1e-7`) gives at $g = 0.10$: `matched_ratio = 0.9974046` vs exact Franck–Condon `exp(-lambda) = 0.9975031`, computed residual **`-9.850e-5`** (at $g = 0.05$: **`-2.551e-5`**, exact smooth $O(g^2)$ scaling `3.86x`, vs hypothetical CS-pole excess `+0.0974`, a `989x` separation).

### Part 3C: Complex-Scaled Gaussian Uehling, Pole, and Non-Tautological `Z = 175` Test (`revision-2` Point 2)

Our closed-form `erfcx`/`wofz` Gaussian Uehling kernel matches direct real-axis quadrature to `max_rel = 4.895e-16` and the point-nucleus limit to `2.667e-10`. Across $\theta = 0.35, 0.45, 0.55$ at $Z = 175$:
- `Ue = -0.031971 + 1.3838e-4 i`, `-0.031971 + 1.3836e-4 i`, `-0.031971 + 1.3832e-4 i` (`R_Ue = +45.8`).
- `pole = +0.024903 - 2.0032e-4 i`, `+0.024903 - 2.0037e-4 i`, `+0.024903 - 2.0033e-4 i` (`pole/(s*Re) = 1.859`).

To eliminate circularity, **$\mathrm{Re}\,\Delta E_{\rm SE}$ is extracted completely independently of Table I** using 600-dpi tick-calibrated digitization of Fig. 3 (left panel, axis-tick residual `1.1e-5 m_e c^2`, conservative uncertainty `±1.0e-4 m_e c^2`; validated on the right panel against Table I to `0.0%–0.9%`):
$$\mathrm{Re}\,\Delta E_{\rm SE}^{\rm (indep)} = \mathrm{Re}(\mathrm{SE}+\mathrm{VP})_{\rm Fig.3} - \mathrm{Re}\,\Delta E_{\rm Ue} - \mathrm{Re}\,\Delta E_{\rm WK}^{\rm (quad)}.$$
We then forward-predict $\mathcal{R}_{1s}^{\rm pred}$ and compare against Table I (non-zero residuals reported):

| $Z$ | $\mathrm{Re}(\mathrm{SE}+\mathrm{VP})_{\rm Fig.3}$ | $\mathrm{Re}\,\Delta E_{\rm SE}^{\rm indep}$ | $\mathcal{R}_{1s}^{\rm pred}$ ($\pm$Fig.3 $\pm$WK20%) | $\mathcal{R}_{1s}^{\rm Tab.I}$ | Rel. diff [%] | Phys. fixed-$Z$ [%] | CS-pole excess [%] | Indep. sum [%] | Tab.I total [%] | Diff [pp] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 175 | $-0.003882$ | $+0.02431$ | `65.42` ($\pm 0.14\,\pm 1.08$) | `65.3` | `+0.18` | `+4.05` | `-22.35` | `-18.29` | `-18.21` | `-0.08` |
| 180 | $-0.006259$ | $+0.02747$ | `24.38` ($\pm 0.05\,\pm 0.49$) | `24.5` | `-0.50` | `+2.19` | `-8.18` | `-6.00` | `-6.09` | `+0.09` |
| 185* | $-0.009193$ | $+0.03021$ | `13.70` ($\pm 0.02\,\pm 0.34$) | `13.6` | `+0.73` | `+1.64` | `-4.61` | `-2.97` | `-2.89` | `-0.07` |
| 190* | $-0.012610$ | $+0.03231$ | `9.13` ($\pm 0.02\,\pm 0.28$) | `7.7` | `+18.58` | `+1.39` | `-3.10` | `-1.71` | `-0.66` | `-1.04` |
| 195* | $-0.016486$ | $+0.03353$ | `6.65` ($\pm 0.01\,\pm 0.25$) | `5.1` | `+30.30` | `+1.26` | `-2.29` | `-1.03` | `+0.10` | `-1.13` |
| 200* | $-0.020678$ | $+0.03380$ | `5.09` ($\pm 0.01\,\pm 0.24$) | `3.9` | `+30.41` | `+1.18` | `-1.79` | `-0.61` | `+0.26` | `-0.87` |

*\*Above $Z_{\rm cr}(2p_{1/2}) = 182.11$, the submerged $2p_{1/2}\leftrightarrow 1s_{1/2}$ exchange pole enters $1s_{1/2}$, causing the single-pole forward prediction to diverge cleanly from Table I for $Z \ge 190$.* At $Z = 175$, $\mathrm{Re}\,I_C = 4.919$, $\mathrm{Re}\,I_M = 1.506$, $E_{1\gamma}(1s^2) = +0.04689$, and the Table-I-independent physical fixed-$Z$ shift is `+4.05% ± 0.10%` (independent of WK extrapolation). At $Z = 171$, the CS-pole excess drives the linearized width factor `1 + Im(SE+VP)/Im(E_D) = -2.347 < 0`, confirming it is unphysical if interpreted as a decay-width correction.

---

## Theorem 4 — Consistent Non-Uniformity Atlas & Full Voskresensky Screening Derivation

Short-range WKB barrier integrals $\int_{r_1}^\infty r^{-p}/\sqrt{r^{-1}}\,dr$ converge iff $p > 3/2$ (AMM $p=2$: $2/\sqrt{r_1}$; Lamb $p=3$: $2/(3r_1^{3/2})$; WK $p=5$: $2/(7r_1^{7/2})$; Uehling: $e^{-2r}$).

**Derivation of the full point-charge $Z \to Z - 1$ screening factor (Voskresensky Eqs. (83)/(84)/(110)):** In Voskresensky (`arXiv:2102.07182`, Eqs. (84) & (110); `m = 1, |\kappa| = 1, \zeta = Z\alpha, \rho = 1/\zeta`), the relativistic Coulomb WKB barrier exponent contains **both** the momentum term and the inner-turning-point term $-(1 - \rho^2)^{1/2}$:
$$I(Z, \Delta) = 2\pi\!\left(\frac{Z\alpha}{v(\Delta)} - \sqrt{(Z\alpha)^2 - 1}\right), \qquad v(\Delta) = \frac{\sqrt{2\Delta + \Delta^2}}{1 + \Delta}.$$
Replacing $Z \to Z - 1$ at matched physical detuning $\Delta$, SymPy verifies identically (`sp.expand == 0`):
$$\frac{W_{Z-1}(\Delta)}{W_Z(\Delta)} = \exp\!\left\{\frac{2\pi\alpha}{v(\Delta)} - 2\pi\!\left[\sqrt{(Z\alpha)^2 - 1} - \sqrt{((Z-1)\alpha)^2 - 1}\right]\right\}.$$
At $Z = 175$ ($\Delta = 0.374304$), the inner-barrier subtraction $-2\pi[\sqrt{(Z\alpha)^2 - 1} - \sqrt{((Z-1)\alpha)^2 - 1}] = -0.07406$ offsets the singular term $+2\pi\alpha/v = +0.06684$, giving a **full point-charge ratio of `-0.72%`** (ISO C++17 cross-check `6.19e-16`), revising our earlier singular-only `+6.91%` figure that omitted $-(1-\rho^2)^{1/2}$.

**Comparison with numerical finite-$1s$ WKB integration (`|\kappa| = 1`, `CubicSpline`):** Using the actual Model A critical $1s_{1/2}$ radial density $\Phi_{1s}(r)$ inside Voskresensky Eq. (83) ($p^{*2}(r) = (E - V)^2 - 1 - 1/r^2$; unscreened integral verified against analytic $I(Z_{\rm cr}, \Delta)$ to `< 1e-6`, zero `IntegrationWarning`, with fixed `tail_inv` `* dr` factor and assertion $\Phi_{1s}(r) \le 1/r$):

| $\Delta$ [$m_e c^2$] | Full Vosk. ($Z_{\rm cr}$) [%] | Finite-$1s$ WKB [%] | Diff (`1s - Vosk.`) [pp] | Singular-only $2\pi\alpha/v$ [%] |
|---:|---:|---:|---:|---:|
| `0.0100` | `+28.17` | `+28.92` | `+0.75` | `+38.63` |
| `0.0500` | `+7.46` | `+8.11` | `+0.65` | `+16.23` |
| `0.1000` | `+3.21` | `+3.87` | `+0.66` | `+11.63` |
| `0.3743` | `-1.15` | `-0.35` | `+0.81` | `+6.91` |

The full point-charge Voskresensky formula reproduces the finite-$1s$-density WKB values uniformly to **`+0.65` to `+0.81` percentage points** across all four detunings (a `~10x`–`30x` smaller residual than omitting $-(1-\rho^2)^{1/2}$). The small positive offset reflects reduced $1s$ screening inside $r_1 \sim 0.16\text{–}0.21\,\lambdabar_C$ ($\Phi_{1s}(r) < 1/r$); dynamical $e^-e^+$ ladder QED remains open.

Exact breakdown scales (80-dps Arb, Model A, 600-dpi interpolated $\delta E_{\rm rad}(Z_{\rm cr}) = -0.001965\,m_e c^2 = -1.0043\,\mathrm{keV}$, $\delta Z_{\rm cr} = -0.03172$):
- Leading singular $Z \to Z - 1$ screening scale ($2\pi\alpha/v = 1$): $\Delta_{\rm scr}^* = 2\pi^2\alpha^2 = 1.0511\times 10^{-3}\,m_e c^2 = 0.5371\,\mathrm{keV}$ (exact relativistic `0.5380 keV`; full Voskresensky $Z_{\rm cr}$ exponent `= 1` root `0.4625 keV`; CODATA 2018 vs 2022 rel diff `1.36e-9`).
- Physical fixed-$Z$ radiative shift: $\Delta_D^* = 0.03077\,m_e c^2 = 15.7229\,\mathrm{keV}$ (sensitivity across $\delta E_{\rm rad} \in [-0.5, -2.0]\,\mathrm{keV}$: `9.88` to `24.89 keV`).
- Restricted one-particle residual $Z_{\rm cr}$ shift: $\Delta_{\rm res}^* = 2\pi^2(\alpha\,\delta Z_{\rm cr})^2 = 0.5404\,\mathrm{eV}$.
- Non-Hermitian CS-pole residue artifact (absent in `[2]`/`[4]`): $\Delta_{\rm CS}^* = 85.45\,\mathrm{keV}$.

Full 10-point detuning table ($\Delta = 10^{-6}$ to $0.3\,m_e c^2$) is stored in `data/results_t4.json`.
