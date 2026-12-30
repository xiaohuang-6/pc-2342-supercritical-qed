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

## Theorem 3 — Fock-Exchange Identity & Resolution of `#8164` `revision-2`

### Part 3A: Exact Angular & Contour Identity (SymPy)

For any $j_a = 1/2$ state ($\kappa = \pm 1$), 4-component spherical-spinor integration proves:
- Crossing the $n = a$ pole across $C_F$ inserts $\Delta G_{n=a} = -2\pi i\,\delta(\omega)\sum_{m_n=\pm 1/2}|\psi_{a,m_n}\rangle\langle\psi_{a,m_n}^c|$ with prefactor $2i\alpha(-2\pi i)/(4\pi) = +\alpha$.
- $\Delta E_{\rm pole}^{(n=a)} = \alpha(I_C - \frac{2}{3} I_M^{\rm norm})$ (`-2/9` same-spin, `-4/9` spin-flip), which equals the exact **Fock exchange** self-energy of $1s_+$ with the filled $1s^2$ shell.
- By contrast, the **Hartree** direct interaction with $1s^2$ is $+2\alpha I_C$ (zero magnetic term), and the two-electron interaction energy is $E_{1\gamma}(1s^2) = \mathrm{Direct}(+,-) - \mathrm{Exchange}(+,-) = \alpha(I_C + \frac{2}{3} I_M^{\rm norm})$.
- Scaling algebra: $(1 + is) R_{\rm vac} + (1 + is)^2 R_{\rm pole}$ has imaginary part $s(R_{\rm vac} + R_{\rm pole}) + s R_{\rm pole} = s R_{\rm CS,+} + s R_{\rm pole}$.

### Part 3B: Exact Model Resolution of `#8164` `revision-2` Point 1

Both a complex-symmetric Gamow-barrier Fano–Anderson matrix model and an exact second-sheet Cauchy-subtracted analytic resolvent (matched to ISO C++17 to `4.99e-10`) establish:

| Prescription | Physical Meaning | $\mathrm{Im}\,\delta E / (s\,\mathrm{Re}\,\delta E)$ | Anomalous $-\alpha/\Delta^{3/2}$ term? |
|---|---|---:|---|
| `[2]` Charged vac ($E_F = -1$, $a$ at $-i0$) | Hole in charged vacuum $|\widetilde{0}\rangle$ | `1.0256` | No |
| `[4]` Real-axis bare vac (Hermitian BW window $P_{1s}^{\rm (real)}$) | Empty $1s$ resonance in $|0_{\rm in}\rangle$ | `0.9733` | No |
| `[3]` Complex-scaled single pole (`2409.08121v2` Eq. (4)) | Non-Hermitian $|\psi_a\rangle\langle\psi_a^c|$ kept at $+i0$ | `2.9975` | Yes ($+s\,\mathrm{Re}\,\Delta E_{\rm pole}$) |

- **Cauchy rectangle identity:** Integrating $G_{\rm 2nd} - G_{\rm 1st}$ clockwise around $[E_R - W, E_R + W] \times [-H, -10^{-9}]$ (`W = 0.01, H = 0.02`) yields `top` (real Breit–Wigner weight `0.9749548 + 1.8e-10 i`) + `wings` (`0.0092177 + 0.0028586 i`) = `Za` (`0.9841724 + 0.0028586 i`, **`|SUM - Za| = 7.744e-12`**). The missing vertical wing contours cancel $\mathrm{Im}(Z_a) = s\,\mathrm{Re}(Z_a)$ identically on the real axis.
- **Exact all-orders unitary Lang–Firsov polaron benchmark:** For $H_{\rm int} = g c_0^\dagger c_0 (b + b^\dagger)$ ($\Delta < \mu = 2.0, g = 0.1$), the exact decay width is $e^{-g^2/\mu^2}\Gamma_D(E_R + \delta E_0)$ (`0.9975031`), a purely uniform $1 + O(g^2)$ shift of $\Gamma_0$ with zero $1/\Delta^{3/2}$ residual.

### Part 3C: Complex-Scaled Gaussian Uehling, Pole, and `Z = 175` Reconciliation (`revision-2` Point 2)

Our closed-form `erfcx`/`wofz` Gaussian Uehling kernel matches direct real-axis quadrature to `max_rel = 4.895e-16` and the point-nucleus limit to `2.667e-10`. Across $\theta = 0.35, 0.45, 0.55$ at $Z = 175$:
- `Ue = -0.031971 + 1.3838e-4 i`, `-0.031971 + 1.3836e-4 i`, `-0.031971 + 1.3832e-4 i` (`R_Ue = +45.8`).
- `pole = +0.024903 - 2.0032e-4 i`, `+0.024903 - 2.0037e-4 i`, `+0.024903 - 2.0033e-4 i` (`pole/(s*Re) = 1.859`).

| $Z$ | $R_{1s}^{\rm Tab.I}$ | $\mathrm{Re}\,\Delta E_{\rm Ue}$ | $\mathrm{Im}\,\Delta E_{\rm Ue}$ | $\mathcal{R}_{\rm Ue}$ | $\mathrm{Re}\,\Delta E_{\rm pole}$ | $\mathrm{Re}\,\mathrm{WK}_{\rm quad}$ | $\mathrm{Re}\,\mathrm{SE}_{\rm inf}$ | Phys. fixed-$Z$ [%] | CS-pole excess [%] | Sum [%] | Screen. [%] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 175 | 65.3 | $-0.03197$ | $+1.384\times 10^{-4}$ | $+45.8$ | $+0.02490$ | $+0.00378$ | $+0.02423$ | $+4.14$ | $-22.35$ | $-18.21$ | $+6.91$ |
| 180 | 24.5 | $-0.03885$ | $+5.207\times 10^{-4}$ | $+18.6$ | $+0.02909$ | $+0.00512$ | $+0.02772$ | $+2.10$ | $-8.18$ | $-6.09$ | $+5.74$ |
| 185* | 13.6 | $-0.04628$ | $+8.940\times 10^{-4}$ | $+11.3$ | $+0.03364$ | $+0.00687$ | $+0.02981$ | $+1.71$ | $-4.61$ | $-2.89$ | $+5.30$ |
| 190* | 7.7 | $-0.05404$ | $+1.234\times 10^{-3}$ | $+8.2$ | $+0.03833$ | $+0.00912$ | $+0.02285$ | $+2.44$ | $-3.10$ | $-0.66$ | $+5.08$ |

*\*Above $Z_{\rm cr}(2p_{1/2}) = 182.11$, the submerged $2p_{1/2}\leftrightarrow 1s_{1/2}$ exchange pole enters `1s1/2`, explaining the dip in single-pole-inferred $\mathrm{Re}\,\mathrm{SE}_{\rm inf}$ for $Z \ge 190$.* At $Z = 175$, $\mathrm{Re}\,I_C = 4.919$, $\mathrm{Re}\,I_M = 1.506$, $E_{1\gamma}(1s^2) = +0.04689$. At $Z = 171$, the CS-pole excess drives the linearized width factor `1 + Im(SE+VP)/Im(E_D) = -2.347 < 0`, confirming it is unphysical if interpreted as a decay-width correction.

---

## Theorem 4 — Consistent Non-Uniformity Atlas

Short-range WKB barrier integrals $\int_{r_1}^\infty r^{-p}/\sqrt{r^{-1}}\,dr$ converge iff $p > 3/2$ (AMM $p=2$: $2/\sqrt{r_1}$; Lamb $p=3$: $2/(3r_1^{3/2})$; WK $p=5$: $2/(7r_1^{7/2})$; Uehling: $e^{-2r}$). Exact breakdown scales (80-dps Arb, Model A, $\delta E_{\rm rad}(Z_{\rm cr}) \approx -0.9894\,\mathrm{keV}$, $\delta Z_{\rm cr} = -0.03125$):
- Matched-$\Delta$ $e^-e^+$ screening: $\Delta_{\rm scr}^* = 2\pi^2\alpha^2 = 1.0511\times 10^{-3}\,m_e c^2 = 0.5371\,\mathrm{keV}$ (CODATA 2018 vs 2022 rel diff `1.36e-9`).
- Physical fixed-$Z$ radiative shift: $\Delta_D^* = 0.03046\,m_e c^2 = 15.5666\,\mathrm{keV}$ (sensitivity across $\delta E_{\rm rad} \in [-0.5, -2.0]\,\mathrm{keV}$: `9.88` to `24.89 keV`).
- Restricted one-particle residual $Z_{\rm cr}$ shift: $\Delta_{\rm res}^* = 2\pi^2(\alpha\,\delta Z_{\rm cr})^2 = 0.5245\,\mathrm{eV}$.
- Non-Hermitian CS-pole residue artifact (not in `[2]`/`[4]`): $\Delta_{\rm CS}^* = 85.45\,\mathrm{keV}$.

Full 10-point detuning table ($\Delta = 10^{-6}$ to $0.3\,m_e c^2$) is stored in `data/results_t4.json`.
