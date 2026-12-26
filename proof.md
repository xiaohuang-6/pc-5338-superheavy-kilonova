# PC-005338: Observational Separability of Early-Time Superheavy-Element Heating in Kilonova Light Curves

**Classification:** Partial result  
**Problem:** PC-005338 — *Observational separability of early-time superheavy-element heating in kilonova light curves*  
**Primary problem-statement sources:** Holmbeck, Sprouse & Mumpower, EPJA 59, 28 (2023), [`arXiv:2304.01850`](https://arxiv.org/abs/2304.01850); Holmbeck et al., ApJL (2023), [`arXiv:2304.02125`](https://arxiv.org/abs/2304.02125).

## 1. Executive Answer and Honest Scope

**Answer (conditional, model-bracketed):** Under a *known* ejecta mass, velocity, opacity, and 1D spherical geometry, a factor-of-two ($A_{\mathrm{SHE}} = 1.0$) early-time ($0.1\text{--}1\,\mathrm{d}$) transactinide ($Z \ge 104$) radioactive heating excess is strongly detectable ($\Delta m_{\mathrm{bol}} = -0.75257\,\mathrm{mag}$ at fixed $M,\kappa$; $\mathrm{SNR} = 10.16\sigma$, $\ln B_{10} = +47.92$ at $\sigma_m = 0.10\,\mathrm{mag}$). In realistic multi-component kilonovae with *unconstrained* ejecta mass, velocity, lanthanide-poor wind, 3D inclination/azimuth, shock-cooling emission, and nuclear-mass-model baseline uncertainty, **a generic $2\times$ excess at $0.1\text{--}1\,\mathrm{d}$ is *not* observationally separable in polar/typical viewing geometries or with $\ge 0.45\,\mathrm{d}$ start times** (polar $30^\circ$: profile detection $0.69\sigma$–$1.12\sigma$, $\ln B_{10} = -0.88$ to $-0.71$, variance inflation factor $\mathrm{VIF} = 265$–$409$; AT 2017gfo-like $t_0 = 0.45\,\mathrm{d}$: $0.72\sigma$, $\mathrm{VIF} = 583$; AT 2023vfi-like $t_0 = 1.2\,\mathrm{d}$: $0.29\sigma$, $\mathrm{VIF} = 2630$).

Separability re-emerges **only** in a narrow corner of observing/physical parameter space:
1. **Equatorial (lanthanide-curtained) sightlines** ($\theta \approx 80^\circ$) where the polar blue wind is geometrically suppressed, **paired with early cadence ($t_0 \le 0.1\text{--}0.2\,\mathrm{d}$) and $\le 0.05\,\mathrm{mag}$ multi-band photometry** ($\mathrm{SNR}_{\mathrm{marg}} = 3.57\sigma$, profile $4.58\sigma$, $\ln B_{10} = +7.81$ at $A_{\mathrm{SHE}} = 1.0$, dropping the $3\sigma$ threshold to $A_{\mathrm{SHE}} = 0.84$); or
2. **Extreme single-trajectory optimistic HFB27/HFB-14 heating** ($\ge 3.2\times$ within HFB, $A_{\mathrm{SHE}} \ge 2.2$: equatorial $4.68\sigma$, $\ln B_{10} = +9.20$; $9.8\times$ HFB vs FRDM, $A_{\mathrm{SHE}} = 8.8$: polar $4.16\sigma$, equatorial $9.37\sigma$), **provided** relativistic $Z \ge 104$ atomic opacities and shock-cooling emission do not cancel the bump; or
3. **Non-photometric channels** (prompt MeV fission $\gamma$-rays, cf. `2304.01850`, or an independent dynamical/GW ejecta-mass prior breaking the exact scaling degeneracy).

**Honest scope:** This submission is strictly a **partial result**. It does *not* provide converged ab initio Dirac–Fock/CI+MBPT line-by-line opacity tables for all $Z = 104\text{--}112$ ions across ionization stages I–XI, does *not* perform 3D GR$\nu$RMHD non-LTE Monte Carlo radiative transfer, and does *not* experimentally resolve the unmeasured nuclear masses, $\beta$-decay rates, or fission barriers of neutron-rich $A = 267\text{--}283$ nuclei. Instead, it certifies (i) exact symbolic and 80-dps Arb degeneracy/identifiability theorems, (ii) a relativistic atomic-structure and Saha-ionization audit disproving the $3d$ proxy in `2304.02125`, (iii) a quantitative multi-component Fisher/profile-likelihood/Bayes-factor phase diagram, (iv) a line-by-line Bateman and nuclear-table audit of `2304.02125` and `2611.36702`, and (v) verified primary-source errata across 2018–2026 arXiv literature.

---

## 2. Exact Symbolic Theorems and 80-dps Arb Enclosures

Computed and verified in [`submission/derive_analytic_identifiability.py`](submission/derive_analytic_identifiability.py) (`28/28` exact SymPy checks passing; `python-flint` Arb at 80 decimal digits of precision; stored in [`data/analytic_identifiability.json`](data/analytic_identifiability.json)).

### 2.1 Exact Scaling-Invariance Null Vector (`M, v, kappa, q0`)

In the homologous-expansion Arnett/Kasen–Barnes–Metzger regime with heating $\dot{q}(t) = \dot{q}_0 t^{-\delta}$ and constant gray opacity $\kappa$, the three basic peak observables are
$$t_d = \sqrt{\frac{C M \kappa}{v c}}, \qquad L_p = \dot{q}_0 t_d^{-\delta} M, \qquad T_p = \left(\frac{L_p}{4\pi \sigma_{\mathrm{SB}} (v t_d)^2}\right)^{1/4}.$$
Their logarithmic Jacobian with respect to $(\ln M, \ln v, \ln \kappa, \ln \dot{q}_0)$ is the exact $3 \times 4$ rank-3 matrix:
$$J_3 = \begin{pmatrix}
\tfrac{1}{2} & -\tfrac{1}{2} & \tfrac{1}{2} & 0 \\
1 - \tfrac{\delta}{2} & \tfrac{\delta}{2} & -\tfrac{\delta}{2} & 1 \\
-\tfrac{\delta}{8} & \tfrac{\delta}{8} - \tfrac{1}{4} & -\tfrac{\delta}{8} - \tfrac{1}{4} & \tfrac{1}{4}
\end{pmatrix}.$$
It possesses the **exact null vector**
$$\mathbf{n} = (-1, 0, +1, +1)^\top,$$
so the finite transformation $(M, v, \kappa, \dot{q}_0) \mapsto (M/A, v, A\kappa, A\dot{q}_0)$ leaves $t_d$, $L_p$, and $T_p$ (hence blackbody color) *identically invariant* for all $\delta > 0$ and $A > 0$. Fixing the ejecta velocity $v$ spectroscopically does **not** break this degeneracy (`fixed_v_3x3_still_singular = true`).

**Breaking the null vector via thermalization:** Appending the optically-thin / $\gamma$-ray thermalization timescale $t_\gamma \propto M^{1/2}/v$ yields a $4 \times 4$ Jacobian with **exact constant determinant**
$$\det(J_4) = \frac{1}{8}$$
(independent of $\delta$!), shifting $\Delta \ln t_\gamma = -\tfrac{1}{2}\ln A$ along $\mathbf{n}$. Numerically, our diffusion ODE confirms that $(M, \kappa, \dot{q}_0) \mapsto (M/2, 2\kappa, 2\dot{q}_0)$ preserves $L_{\mathrm{bol}}(0.3\,\mathrm{d})$ to $0.0017\%$ ($2.38712\times 10^{39}$ vs $2.38708\times 10^{39}\,\mathrm{erg\,s^{-1}}$), while the thermalization break grows to $10.14\%$ by $t = 5\,\mathrm{d}$.

### 2.2 Fixed-Mass Opacity-Cancellation Theorem

If $M_{\mathrm{ej}}$ and $v_{\mathrm{ej}}$ are fixed and transactinide heating boosts $\dot{q}_0 \to A\dot{q}_0$, an unmodeled opacity enhancement $\kappa \to r\kappa$ cancels the peak bolometric brightening *exactly* when
$$r = A^{2/\delta}, \qquad \frac{t_d'}{t_d} = A^{1/\delta}, \qquad \frac{T_p'}{T_p} = A^{-1/(2\delta)}.$$
Certified 80-dps Arb enclosures (with $\delta = 13/10$, arb radius $\le 9\times 10^{-79}$):

| Heating Scenario | $A = \dot{q}/\dot{q}_0$ | $\Delta m_{\mathrm{bol}}$ (fixed $M,\kappa$) | $r = A^{2/\delta}$ | $t_d'/t_d$ | $T_p'/T_p$ | $t_\gamma'/t_\gamma$ (null) |
|---|---:|---:|---:|---:|---:|---:|
| Posed PC-005338 (`2304.01850`) | `2.00000` | `-0.75257` | `2.90485` | `1.70436` | `0.76598` | `0.70711` |
| `2304.02125` 1 d $Z \ge 104$ within HFB | `3.19608` | `-1.26154` | `5.97495` | `2.44437` | `0.63961` | `0.55936` |
| `2304.02125` 1 d HFB vs FRDM (`Z=all`) | `9.80392` | `-2.47850` | `33.5143` | `5.78916` | `0.41562` | `0.31937` |
| `2611.36702` peak HFB27 vs HFB31 | `1.44507` | `-0.39972` | `1.76340` | `1.32793` | `0.86778` | `0.83187` |

In the forward 1-component ODE at fixed $M = 0.005\,M_\odot$, $A_{\mathrm{SHE}} = 1.0$ ($2\times$ pulse at $t = 0.35\,\mathrm{d}$) brightens $L_{\mathrm{bol}}$ by `1.043x, 1.434x, 1.665x, 1.462x, 1.348x` at $t = 0.2, 0.5, 1, 3, 5\,\mathrm{d}$ when $\kappa = 10\,\mathrm{cm^2\,g^{-1}}$ is held fixed, but *reverses* to `0.360x, 0.495x, 0.579x, 0.549x, 0.585x` when $\kappa$ rises to $29\,\mathrm{cm^2\,g^{-1}}$.

### 2.3 Additional Certified Symbolic and Arb Results

- **Bateman parent $\to$ daughter decay chain** ($\lambda_d = \lambda_p + \mathrm{gap} > \lambda_p$): exact ODE residuals `0`, initial condition `0`, peak time $t_{\max} = \ln(\lambda_d/\lambda_p)/(\lambda_d - \lambda_p)$, transient-equilibrium abundance ratio $N_d/N_p \to \lambda_p/(\lambda_d - \lambda_p)$, and activity ratio $(\lambda_d N_d)/(\lambda_p N_p) \to \lambda_d/(\lambda_d - \lambda_p)$.
- **Effective power-law slope** of background + exponential pulse: $\delta_{\mathrm{eff}}(t_p) = (\delta + f)/(1+f)$ (flattening during rise/peak) and $\delta_{\mathrm{eff}}(2t_p) = (\delta + 2f)/(1+f)$ (steepening above $\delta$ on the post-bump tail).
- **Barnes (2016) thermalization efficiency** $f_p(x) = \ln(1+x)/x$: exact limits, monotonicity, and 80-dps table across $M \in \{0.005, 0.05\}\,M_\odot$, $v/c \in \{0.1, 0.15, 0.2\}$, $t \in [0.1, 60]\,\mathrm{d}$. At $M = 0.005\,M_\odot$, $v = 0.1c$, the Eq. (32) fit gives $f_{\mathrm{tot}}(0.1, 1, 10\,\mathrm{d}) = (0.68287, 0.46528, 0.17306)$.
- **Hotokezaka & Nakar (2020) analytic scaling coefficients** (`1909.02581` Eqs. 7–8): exact $\alpha$ coefficient $3.3502\times 10^8\,\mathrm{erg\,g^{-1}\,s^{-1}}$ (paper rounds to `4e8`), exact SF coefficient $2.2335\times 10^8\,\mathrm{erg\,g^{-1}\,s^{-1}}$ (paper rounds to `3e8`).
- **Fisher Schur-complement inflation:** $\sigma_{\mathrm{marg}}/\sigma_{\mathrm{fixed}} = (1-\rho^2)^{-1/2}$ (exact SymPy proof; equals `3.20x` at $\rho=0.95$, `7.09x` at $\rho=0.99$, `10.01x` at $\rho=0.995$).
- **Corrected $n=3$ density & optical depth** (fixing `2010.03668` Eq. 278): exact mass-conserving $\rho(v,t) = \frac{M_{\mathrm{ej}}}{4\pi v_0^3 t^3 \ln(v_{\max}/v_0)}(v/v_0)^{-3}$, giving $\tau(v_0) = \frac{\kappa M_{\mathrm{ej}}(1 - v_0^2/v_{\max}^2)}{8\pi v_0^2 t^2 \ln(v_{\max}/v_0)}$.
- **Corrected $\gamma$-ray timescale exponent** (fixing `2503.15084` Eq. 215): $d\ln t_0 / d\ln \kappa_\gamma = +1/2$ (not $-1/2$).

---

## 3. Relativistic Atomic Structure and Opacity Audit ($Z = 104\text{--}109$)

Computed in [`submission/relativistic_she_opacity_analysis.py`](submission/relativistic_she_opacity_analysis.py) ([`data/relativistic_she_opacity.json`](data/relativistic_she_opacity.json)) from verbatim CI+SD (`2109.13716`) and CIPT (`1804.08244`, `1902.06819`) tables.

### 3.1 Breakdown of the $3d$ Proxy Assumption in `2304.02125`

In `2304.02125` (line 239), elements $104 \le Z \le 112$ are evenly substituted by $3d$-block elements $21 \le Z \le 28$. Relativistic $7s_{1/2}$ contraction/stabilization and $6d$ destabilization invert level orderings and shift electric-dipole ($6d \to 7p$) excitations **deep into the optical and near-IR** relative to their $5d$ (and hence $3d$) homologues:

| SHE Ion | $E_{\mathrm{odd,1}}^{\mathrm{SHE}}$ ($\mathrm{cm}^{-1}$) | $\lambda_{\mathrm{odd,1}}^{\mathrm{SHE}}$ (nm) | $5d$ Homologue | $E_{\mathrm{odd,1}}^{5d}$ ($\mathrm{cm}^{-1}$) | Redshift $E_{5d}/E_{\mathrm{SHE}}$ | Source |
|---|---:|---:|---|---:|---:|---|
| Rf I | `2,737` | `3,653.6` | Hf I | `10,508.88` | **`3.840x`** | `2109.13716` Tables I–II |
| Rf II | `19,050` | `524.9` | Hf II | `28,068.79` | **`1.473x`** | `2109.13716` Tables I–II |
| Rf IV | `50,770` | `197.0` | Hf IV | `67,039` | **`1.320x`** | `2109.13716` Tables I–II |
| Db I | `6,591` | `1,517.2` | Ta I | `17,385` | **`2.638x`** | `1804.08244` Tables I–II |
| Sg I | `14,717` | `679.5` | W I | (6s$\to$6p) | — | `1902.06819` Table I |
| Bh I | `12,792` | `781.7` | Re I | `18,950` | **`1.481x`** | `1902.06819` Table I & line 344 |
| Hs I | `13,093` | `763.8` | Os I | `22,615.69` | **`1.727x`** | `1902.06819` Table II & line 352 |
| Mt I | `21,879` | `457.1` | Ir I | — | — | `1902.06819` Table II |

Fine-structure spin–orbit and ground-state inversion ratios (`2109.13716`):
- **Rf II / Hf II** $d$-shell SO splitting: `7,026 / 3,050.88 = 2.303x`.
- **Rf IV / Hf IV** $d$-shell SO splitting: `9,667 / 4,692 = 2.060x`.
- **Rf IV / Hf IV** $p$-shell SO splitting: `24,949 / 9,575 = 2.606x` (`3.093 eV` vs `1.187 eV`).
- **Rf IV ground-state inversion:** $5f^{14}7s_{1/2}$ lies `3,892 cm^-1` below $6d_{3/2}$, versus Hf IV where $5d_{3/2}$ lies `18,380 cm^-1` below $6s_{1/2}$ — a net **`22,272 cm^-1` (`-2.7614 eV`) relativistic inversion**.
- **Homologous actinide opacity gap:** Even for $5f$ actinides vs $4f$ lanthanides, `2302.01780` (line 790) finds $\kappa_{\mathrm{U}}/\kappa_{\mathrm{Nd}} = 1.35$ (HFR), $2.0$ (FAC), and $4.0$ (LANL), directly contradicting `2304.02125` line 236 (1:1 lanthanide proxy for actinides).

### 3.2 Early-Time ($0.1\text{--}1\,\mathrm{d}$) Ionization Stages and Opacity-Mixing Nonlinearity

Using verbatim IPs for Rf III (`23.8505 eV`) and Rf IV (`31.9130 eV`, `2109.13716` line 510; Db I `7.034 eV`, `1804.08244` line 245) with illustrative Rf I/II estimates (`6.0, 14.4 eV`, flagged non-verbatim in JSON), LTE Saha balance along $M = 0.005\,M_\odot$, $v = 0.1c$ gives mean Rf charge **`3.058`** at $(0.1\,\mathrm{d}, 15{,}000\,\mathrm{K})$ and **`3.298`** at $(0.1\,\mathrm{d}, 20{,}000\,\mathrm{K})$, dropping to **`1.008`** at $(1.0\,\mathrm{d}, 5{,}000\,\mathrm{K})$. Thus $0.1\text{--}0.5\,\mathrm{d}$ transport requires **IV–XI** atomic data (analogous to `2304.05810`, which stops at Ra, $Z = 88$), whereas `2412.16688` stops at Lr ($Z = 103$, stages I–IV).

Furthermore, in `2412.16688` (line 315), naive abundance-weighted averaging of single-element Planck mean expansion opacities gives `0.11 cm^2 g^-1` versus the true mixture HFR value `1.13 cm^2 g^-1` (**`10.27x` underestimate**) because of Sobolev saturation ($1 - e^{-\tau_l}$). In a lanthanide/actinide-saturated baseline ($\kappa_{\mathrm{base}} = 10\,\mathrm{cm^2\,g^{-1}}$) with $X_{Z\ge 104} = 0.030$, linear-mixing $\kappa_{\mathrm{SHE}} \in [0.5, 30]\,\mathrm{cm^2\,g^{-1}}$ shifts $\kappa_{\mathrm{eff}}$ only by `-2.85%` to `+6.00%` (`9.72` to `10.60 cm^2 g^-1`); the larger artificial blue shift in `2304.02125` Fig. 4 arises from *mass renormalization* that redistributes ejecta out of $f$-block elements into $3d$ proxies.

Additionally, `2605.26613` (lines 575–577) shows that the **work per ion pair** agrees to within `<50%` across $\beta$-electrons, $\alpha$-particles, and fission fragments, indicating that late-time non-thermal ionization states alone also depend only weakly on which decay channel dominates.

---

## 4. Multi-Component Radiative-Diffusion, Fisher-Information, and Bayesian Identifiability Results

Computed on a single-core CPU compute node in [`submission/kilonova_rt_fisher_bayesian.py`](submission/kilonova_rt_fisher_bayesian.py) ([`data/rt_fisher_bayesian.json`](data/rt_fisher_bayesian.json)). The forward model couples a 2-component (equatorial red + polar blue) Metzger/Arnett implicit backward-Euler diffusion ODE with Barnes (2016) channel-specific thermalization ($f_{\beta,e}, f_\alpha, f_{\mathrm{ff}}, f_\gamma$), opacity-dependent UV/optical line blanketing, Korobkin (2021) / Kawaguchi (2024) viewing-angle modulation ($\theta$, $\phi_{\mathrm{3D}}$), and Piro & Kollmeier (2018) shock cooling. All Fisher correlation matrices are strictly positive definite (`min_eig > 0`), centered finite-difference steps pass convergence verification (`fd_step_rel_diff <= 1.9e-8` in control), and all `least_squares` profile optimizers converge.

### 4.1 Separability Phase Diagram at $A_{\mathrm{SHE}} = 1.0$ ($2\times$ Heating at $0.1\text{--}1\,\mathrm{d}$)

| Scenario | Free Params / Priors | $\mathrm{SNR}_{\mathrm{fixed}}$ | $\mathrm{SNR}_{\mathrm{marg}}$ | VIF | Profile $\sigma$ | $\ln B_{10}$ | Min $A_{\mathrm{SHE}}$ ($3\sigma$) |
|---|---|---:|---:|---:|---:|---:|---:|
| `A_fixed_M_v_k_1D_bol` | Fixed $M,v,\kappa$, 1D bol | `10.161` | `10.161` | `1.00` | **`10.161`** | `+47.921` | `0.295` |
| `B1_free_Mvk_1D_bol` | Free $(M_r,v_r,\kappa_r)$, 1D bol | `10.161` | `5.551` | `3.35` | **`7.026`** | `+21.587` | `0.540` |
| `B2_free_Mvk_1D_grizJHK` | Free $(M_r,v_r,\kappa_r)$, 1D `grizJHK` | `44.593` | `14.184` | `9.88` | **`18.356`** | `+164.437` | `0.212` |
| `C1_2comp_early_0p1d` | 2-comp free, $\theta=30^\circ$, $t_0=0.1\,\mathrm{d}$ | `15.523` | `0.953` | `265.3` | **`1.122`** | `-0.706` | `3.148` |
| `C2_2comp_AT2017gfo` | 2-comp free, $\theta=30^\circ$, $t_0=0.45\,\mathrm{d}$ | `15.522` | `0.643` | `583.5` | **`0.724`** | `-0.679` | `4.669` |
| `C3_2comp_AT2023vfi` | 2-comp free, $\theta=30^\circ$, $t_0=1.2\,\mathrm{d}$ | `13.557` | `0.264` | `2629.9` | **`0.292`** | `-0.011` | `11.349` |
| `C4_2comp_equatorial_80deg` | 2-comp free, $\theta=80^\circ$, $t_0=0.1\,\mathrm{d}$ | `19.960` | `2.307` | `74.9` | **`2.779`** | `+1.641` | `1.301` |
| `D1_full_3D_shock_opacity` | +shock, $\theta$, $\phi_{3D}$, $\kappa_{\mathrm{SHE}}$, $0.10\,\mathrm{mag}$ | `15.523` | `0.768` | `408.6` | **`0.687`** | `-0.884` | `3.906` |
| `D2_full_3D_0p20mag_floor` | Same + `0.20 mag` nuclear floor | `7.761` | `0.427` | `331.0` | **`0.343`** | `-0.473` | `7.032` |
| `D3_equatorial_0p05mag` | $\theta=80^\circ$ + full + `0.05 mag` | `39.921` | `3.565` | `125.4` | **`4.575`** | `+7.812` | `0.841` |

**Direct confirmation of the symbolic null vector:** In `C1–C3`, the marginalized posterior correlations lock almost exactly onto $\mathbf{n} = (-1, 0, +1, +1)^\top$: $\rho(A_{\mathrm{SHE}}, M_r) = -0.9816$ (`C1`), `-0.9911` (`C2`), `-0.9978` (`C3`), and $\rho(A_{\mathrm{SHE}}, \kappa_r) = +0.9920$ (`C1`), `+0.9964` (`C2`), `+0.9993` (`C3`). Correspondingly, the actinide-only best fit in `C1` shifts $M_r$ upward ($0.020 \to 0.02382\,M_\odot$) and $\kappa_r$ downward ($10.0 \to 8.319\,\mathrm{cm^2\,g^{-1}}$), absorbing the $2\times$ bump. (In `D1–D3`, `corr(A_she, k_she_shift) = 0.0` exactly because `k_she_shift` is strictly collinear with $\ln \kappa_r$ once $\kappa_r$ is unconstrained.)

### 4.2 Heating-Ratio Sweep Across Literature Models (Full Nuisance, $0.1\text{--}45\,\mathrm{d}$, $0.10\,\mathrm{mag}$)

| Literature Benchmark | $A_{\mathrm{SHE}}$ | Polar $30^\circ$ ($\sigma$ / $\ln B_{10}$) | Equatorial $80^\circ$ ($\sigma$ / $\ln B_{10}$) |
|---|---:|---:|---:|
| `2611.36702` ensemble (`+35%`) | `0.35` | `0.263` / `-1.222` | `0.806` / `-1.905` |
| Posed PC-005338 (`2x`) | `1.00` | `0.687` / `-0.884` | `2.288` / `+0.542` |
| `2304.02125` HFB `Z=all/Z<104` (`3.2x`) | `2.20` | `1.297` / `-0.124` | `4.678` / `+9.198` |
| `2304.02125` HFB/FRDM (`9.8x`) | `8.80` | `4.156` / `+8.636` | `9.367` / `+43.604` |

Note that `2611.36702` (30-tracer GR$\nu$RMHD disk ensemble, $\langle Y_e \rangle = 0.247$) reports only a `1.4451x` max-to-min peak bolometric spread across 7 mass models (`HFB27 = 1.552e40`, `HFB31 = 1.074e40 erg s^-1`), sharply below single-trajectory extremes (`2304.02125`).

---

## 5. Nuclear-Table Audit and Primary-Source Errata (`E1`–`E12`)

Computed in [`submission/audit_she_nuclear_tables.py`](submission/audit_she_nuclear_tables.py) ([`data/nuclear_table_audit.json`](data/nuclear_table_audit.json)). All lines checked verbatim against opened open-access arXiv LaTeX sources (zero `.tex` redistributed).

1. **E1 (`2304.02125` Table sums & `line 148` verified, `Z >= 107` negligible):** At 7.5 h, $\sum X^{\mathrm{HFB}} = 0.02947$ (matches `3.0e-2`), $\sum X^{\mathrm{FRDM}} = 1.589\times 10^{-5}$ (matches `1.6e-5`), with `>99.9999%` of HFB $Z \ge 104$ mass concentrated in $Z = 104\text{--}106$ (`X_{Z>=107} = 6.69e-10`). Total SHE heating is `7.845e42 erg s^-1` (HFB, `99.992%` fission) vs `3.681e39 erg s^-1` (FRDM) — a **`2,131x`** ratio at 7.5 h (`396.3x` at 1 d, `586.5x` at 1 w, `22,646x` at 1 mo).
2. **E2 (`2304.02125` line 200 vs Tables 1–2, $^{275}\mathrm{Rf}\to{}^{275}\mathrm{Db}$ secular equilibrium):** Text quotes $t_{1/2}(^{275}\mathrm{Rf}) = 7.1\,\mathrm{h}$, while $X(^{275}\mathrm{Rf})$, $X(^{275}\mathrm{Db})$, and $X(^{275}\mathrm{Sg})$ *all* decay between 7.5 h and 1 d with $t_{1/2,\mathrm{eff}} = 3.331, 3.329, 3.356\,\mathrm{h}$, keeping $X(^{275}\mathrm{Db})/X(^{275}\mathrm{Rf}) = 0.01847$ (7.5 h) and $0.01844$ (1 d) and $\dot{Q}(^{275}\mathrm{Db})/\dot{Q}(^{275}\mathrm{Rf}) = 1.660\text{--}1.663$. If $7.1\,\mathrm{h}$ is the partial SF half-life, competing $\beta$-decay at $1.66\times$ gives $t_{1/2,\mathrm{tot}} \approx 2.67\,\mathrm{h}$ (consistent with the $3.33\,\mathrm{h}$ decay and $Q_{\mathrm{sf}} \approx 260\text{--}278\,\mathrm{MeV}$). Also $^{269}\mathrm{Rf}$ decays with $t_{1/2,\mathrm{eff}} = 74.5\text{--}75.0\,\mathrm{d}$ (`15x` shorter than `KZ` `3.07 yr` in `2611.36702`), and $^{268}\mathrm{Rf}(\alpha)$ / $^{278}\mathrm{Db}(\mathrm{f})$ show `16.9x` / `7.47x` specific-$\dot{q}$ discrepancies between HFB and FRDM.
3. **E3 (`2304.02125` line 275 mass renormalization):** Equalizing 1-day heating to FRDM `0.005 M_sun` yields `0.00051` (HFB `Z=all`), `0.00163` (HFB `Z<104`), `0.00541 M_sun` (HFB `Z<90`) — i.e., `Z >= 104` supplies `68.71%` of HFB 1-day heating (`3.196x` over `Z < 104`), and HFB `Z=all` is `9.804x` FRDM `Z=all` (vs the `~2x` figure in `2304.01850`).
4. **E4 (`2304.02125` typos):** Caption line 175 writes $10^{-1.3}$ instead of $t^{-1.3}$; line 221 writes `alpha-day`; line 291 writes `ejecta es`; line 319 writes `meterorites`; `data_1month.tex` line 2 specifies `{c c r c c r c}` (7 columns for a 5-column table).
5. **E5 (`2304.01850` line 991):** Writes `neuron-rich` for `neutron-rich` and cites `Arnould2006` (BRUSLIB) for HFB-14 barriers (primary barrier paper is Goriely, Samyn & Pearson 2007, `Goriely2007`).
6. **E6 (`2503.15084` taxonomy & epoch mismatch):** Calls $^{222}\mathrm{Rn}$ ($Z=86$), $^{223,224}\mathrm{Ra}$ ($Z=88$), and $^{225}\mathrm{Ac}$ ($Z=89$) "superheavy elements," and its earliest AT 2023vfi data point is `1.2 d` — placing **no** constraint on $Z \ge 104$ early-time ($0.1\text{--}1\,\mathrm{d}$) heating.
7. **E7 (`2503.15084` Eq. 195, Eq. 215, line 146, line 140):** Eq. (195) writes $\exp(+t/\tau_i)$ (missing minus sign); Eq. (215) writes $(\kappa_{\gamma,\mathrm{eff}}/0.07)^{-0.5}$ (should be $+0.5$; `4x` error at $4\times$ opacity); line 146 writes $\tau \approx cRe/(3v_R)$ (putting $c$ in the numerator instead of $R e/(3v_R)$ with $v_R$ in $\mathrm{cm\,s^{-1}}$; corrected formula matches Table 2 to `0.01 ms`: `6.08, 7.87, 3.82, 7.87, 8.36 ms`); line 140 writes `phbabs*zphbabs` for `phabs*zphabs`.
8. **E8 (`2503.15084` line 311 `100x` U/$^{225}\mathrm{Ac}$ mismatch):** Text quotes $Y_{\mathrm{U}}/Y_{^{225}\mathrm{Ac}} \sim 0.13$ and $Y_{^{225}\mathrm{Ac}} \sim 10^{-5}$ yet obtains $X_{\mathrm{U}} \sim 3.1\times 10^{-2}$ ($M_{\mathrm{U}} \sim 6.2\times 10^{-4}\,M_\odot$). Exact arithmetic gives $0.13 \times 10^{-5} \times 238 = 3.094\times 10^{-4}$ (**`100.2x` discrepancy**; requires ratio $\sim 13$).
9. **E9 (`2611.36702` Table 3 & Table `tab:lcstats` & line 178):** Table `tab:lcstats` `peak diff.` for HFB27 is `+31.64%` vs `1.552/1.210 - 1 = +28.26%` (3.38 pct-pt offset, consistent with evaluation at $t_{\mathrm{peak}}^{\mathrm{FRDM}} = 4.36\,\mathrm{d}$ rather than each model's own peak); `HFB27/HFB31 = 1.4451` matches quoted `1.45`; line 178 omits CGS units (`g s cm^-3`) on $b_{\mathrm{ff}}=2.0\times 10^{-12}, b_\alpha=1.2\times 10^{-11}, b_\beta=1.3\times 10^{-11}$ (verified to reproduce Barnes 2016 $t_{\mathrm{ineff}}$ to `-0.9%`, `-2.6%`, `+10.1%`). For $^{267}\mathrm{Rf}$, `2611.36702` Table 3 lists `150 min` (`489.9 MeV` implied $Q_{\mathrm{sf}} f$ in `2304.02125` vs `254.7 MeV` at `78 min`).
10. **E10 (`2412.16688` density units & block label):** Lines 174, 235, 242, 249, 256, 287, 294, 380 write $\rho$ in `cm^-3` or `cm^-1` instead of `g cm^-3`; line 229 calls `Re I` ($Z = 75$) a `4d element` (it is `5d`).
11. **E11 (`2010.03668` Eq. 278 density profile):** Writes $\rho(v,t) = \frac{3}{4\pi}\frac{M_{\mathrm{ej}}}{v^3 t^3}(v/v_0)^{-3}$, yielding $v^{-6}$ and a factor $3\ln 4 = 4.1589\times$ normalization error at $v_0 = 0.1c$ ($v_{\max}=0.4c$).
12. **E12 (`1804.08244` line 239 & `1902.06819` lines 346–356):** `1804.08244` Db I level (34) lists `E_NC = 29,669, Δ_B = -45, Δ_R = +103, Total E = 29,669` (`58 cm^-1` arithmetic error; sum is `29,727`). `1902.06819` line 352 quotes Hs I lowest odd state as `13,949 cm^-1` vs Table II line 378 `13,093 cm^-1` (`856 cm^-1` mismatch), line 350 copies Bh I `6d^5 7s^2` configs into Hs I, lists `7d^6 7p` typo for `6d^6 7p`, and swaps RMS radius labels on lines 346/356.

---

## 6. Verification and Reproducibility

Run `./verify.sh` (deterministic, zero RNG, `PYTHONDONTWRITEBYTECODE=1`, single-core CPU):
- Recomputes all four JSON data bundles in `data/`.
- Runs `submission/tamper_suite.py` (**`18/18`** synthetic corruptions rejected).
- Verifies SHA-256 hashes and byte counts of every tracked file against `manifest.json`.
- Confirms `PYC_COUNT=0`.
