# PC-005338: Observational Separability of Early-Time Superheavy-Element Heating in Kilonova Light Curves

**Classification:** Partial result  
**Problem:** PC-005338 — *Observational separability of early-time superheavy-element heating in kilonova light curves*  
**Primary problem-statement sources:** Holmbeck, Sprouse & Mumpower, EPJA 59, 28 (2023), [`arXiv:2304.01850`](https://arxiv.org/abs/2304.01850); Holmbeck et al., ApJL (2023), [`arXiv:2304.02125`](https://arxiv.org/abs/2304.02125).

## 1. Executive Answer and Honest Scope

**Answer (conditional, model-bracketed; revision 1):** Under a *known* ejecta mass, velocity, opacity, background heating $(\dot{q}_0, \delta)$, and 1D spherical geometry, a factor-of-two ($A_{\mathrm{SHE}} = 1.0$) early-time ($0.1\text{--}1\,\mathrm{d}$) transactinide ($Z \ge 104$) radioactive heating excess is strongly detectable: for the smoothed sustained $2\times$ plateau over $0.1\text{--}1.0\,\mathrm{d}$, $\mathrm{SNR} = 11.936\sigma$ ($\ln B_{10} = +67.371$ at $\sigma_m = 0.10\,\mathrm{mag}$); for the original v1 lognormal pulse peaking near $0.35\,\mathrm{d}$, $\mathrm{SNR} = 10.161\sigma$ ($\ln B_{10} = +47.921$).

In realistic multi-component kilonovae with *unconstrained* ejecta mass, velocity, lanthanide-poor wind, 3D inclination/azimuth, shock-cooling emission, **consistent Gaussian priors in both Fisher and profile-likelihood/Bayes-factor analyses**, and **uncertain background heating ($\dot{q}_0$ prior $0.3$, $\delta$ prior $0.1$)**, **a generic factor-of-two ($A_{\mathrm{SHE}} = 1.0$) excess at $0.1\text{--}1\,\mathrm{d}$ is *not* separable at $\ge 3\sigma$ in *any* tested viewing geometry — including equatorial ($80^\circ$) sightlines with early ($t_0 = 0.1\,\mathrm{d}$), high-precision (`0.05 mag`) photometry**:

- **Sustained smoothed $2\times$ excess over $0.1\text{--}1.0\,\mathrm{d}$ (matching the posed PC-005338 excess):**
  - Polar $30^\circ$, 2-component (`C1`, `0.10 mag`): profile $0.642\sigma$, $\mathrm{SNR}_{\mathrm{marg}} = 0.546$, $\mathrm{VIF} = 726.5$, $\ln B_{10} = -0.572$.
  - AT 2017gfo-like $t_0 = 0.45\,\mathrm{d}$ (`C2`): $0.439\sigma$, $\mathrm{VIF} = 1334.7$, $\ln B_{10} = -0.376$.
  - AT 2023vfi-like $t_0 = 1.2\,\mathrm{d}$ (`C3`): $0.268\sigma$, $\mathrm{VIF} = 2895.7$, $\ln B_{10} = +0.036$.
  - Polar $30^\circ$, full 3D + shock + opacity + background-heating nuisance (`D1`, `0.10 mag`): $0.542\sigma$, $\mathrm{SNR}_{\mathrm{marg}} = 0.465$, $\mathrm{VIF} = 998.8$, $\ln B_{10} = -0.472$ (`D2` with `0.20 mag` nuclear floor: $0.322\sigma$, $\ln B_{10} = -0.063$).
  - Equatorial $80^\circ$, full nuisance, `0.05 mag` (`D3`): **only $2.218\sigma$** ($\mathrm{SNR}_{\mathrm{marg}} = 1.834$, $\mathrm{VIF} = 436.4$, $\ln B_{10} = +0.470$, $3\sigma$ Fisher threshold $A_{\mathrm{SHE}} = 1.636$).
- **Original v1 lognormal pulse** (peaking at $t_{\mathrm{SHE}} = 0.35\,\mathrm{d}$, total-heating ratio `1.014, 1.278, 2.000, 2.283, 1.665` at `0.1, 0.2, 0.35, 0.6, 1.0 d` — *not* a flat $2\times$ plateau): yields slightly higher but still sub-$3\sigma$ values under consistent priors and free $(\dot{q}_0, \delta)$ (`D1`: $0.666\sigma$, $\ln B_{10} = -0.591$; `D3`: **$2.734\sigma$**, $\mathrm{SNR}_{\mathrm{marg}} = 2.263$, $\ln B_{10} = +1.536$, $3\sigma$ threshold $A_{\mathrm{SHE}} = 1.326$).

Separability at $\ge 3\sigma$ for a **$Z \ge 104$-only** heating boost re-emerges **only** for:
1. **Stronger-than-$2\times$ $Z \ge 104$ heating on equatorial ($80^\circ$) lanthanide-curtained sightlines with early ($t_0 = 0.1\,\mathrm{d}$) high-precision (`0.05 mag`) photometry** — e.g., the single-trajectory `2304.02125` HFB $Z=\text{all}/Z<104$ boost of `3.20x` ($A_{\mathrm{SHE}} = 2.20$, `0.00163 / 0.00051 M_sun`): equatorial `0.05 mag` gives $4.552\sigma$ ($\ln B_{10} = +8.549$ sustained; $5.287\sigma$, $+12.026$ lognormal), whereas equatorial `0.10 mag` is marginal ($2.721\sigma$ sustained, $3.023\sigma$ lognormal) and **polar $30^\circ$ (`0.10 mag`) is only $1.161\sigma$ (`+0.138`) / $1.376\sigma$ (`+0.273`) — a non-detection** — **provided** relativistic $Z \ge 104$ opacities and shock cooling do not cancel the bump; or
2. **Non-photometric / external-prior channels** (prompt MeV fission $\gamma$-rays, cf. `2304.01850`, or tighter independent constraints on ejecta mass $M_{\mathrm{ej}}$ and the r-process background-heating normalization/slope $(\dot{q}_0, \delta)$).

*(Revision-2 note on `9.8x` and `+35%`: From the `2304.02125` 1-day equal-heating masses `0.00051`, `0.00163`, and `0.005 M_sun`, the `9.804x` HFB-vs-FRDM ratio factorizes as `3.196x` ($Z \ge 104$: `0.00163/0.00051`) $\times$ `3.067x` (HFB vs FRDM already present *below* $Z = 104$: `0.005/0.00163`). Accordingly, we **withdraw** `9.8x` as evidence for polar-view detection of a $Z \ge 104$ excess and retain it in Section 4.2 strictly as a **combined nuclear-model + SHE stress test**. Likewise, the `A_SHE = 0.35` row is strictly an illustrative `+35%` sub-$2\times$ sensitivity point, not a superheavy-element excess from `2611.36702`, which reports a `1.4451x` spread in peak bolometric luminosity across 7 nuclear mass models.)*

*(Revision-1 note: The earlier submission reported `D3 = 4.575σ` because its profile likelihood omitted the Gaussian priors applied in the Fisher matrix, held $(\dot{q}_0, \delta)$ fixed, used a single optimizer start, and modeled a lognormal pulse rather than a sustained `2x` `0.1–1 d` excess. Correcting all four withdraws the `4.58σ` equatorial-recovery claim for $A_{\mathrm{SHE}} = 1.0$; full ablation is in Table 4.1c.)*

**Honest scope:** This submission is strictly a **partial result**. It does *not* provide converged ab initio Dirac–Fock/CI+MBPT line-by-line opacity tables for all $Z = 104\text{--}112$ ions, does *not* directly tabulate or compare against $3d$-block ($Z = 21\text{--}28$) atomic levels or opacities, does *not* perform 3D GR$\nu$RMHD non-LTE Monte Carlo radiative transfer, and does *not* experimentally resolve the unmeasured nuclear masses, $\beta$-decay rates, or fission barriers of neutron-rich $A = 267\text{--}283$ nuclei. Instead, it certifies (i) exact symbolic and 80-dps Arb degeneracy/identifiability theorems, (ii) a relativistic $Z = 104\text{--}109$ vs $5d$-homologue atomic-structure and illustrative 5-bin Saha-ionization audit, (iii) a quantitative multi-component Fisher/profile-likelihood/Bayes-factor phase diagram comparing both heating-excess shapes with consistent priors and free background heating, (iv) a line-by-line Bateman and nuclear-table audit of `2304.02125` and `2611.36702`, and (v) verified primary-source errata across 2018–2026 arXiv literature.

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
| `2304.02125` 1 d HFB $Z=\text{all}$ / FRDM $Z=\text{all}$ (combined: `3.196x` $Z \ge 104$ $\times$ `3.067x` HFB/FRDM $Z<104$) | `9.80392` | `-2.47850` | `33.5143` | `5.78916` | `0.41562` | `0.31937` |
| `2611.36702` peak-luminosity spread (HFB27 vs HFB31 across 7 mass models; not SHE-only) | `1.44507` | `-0.39972` | `1.76190` | `1.32736` | `0.86797` | `0.83187` |

*(Revision-1 fix: corrected `2611.36702` row from stale rounded `1.76340 / 1.32793 / 0.86778` to exact 80-dps Arb values `1.76190 / 1.32736 / 0.86797` matching `data/analytic_identifiability.json`.)*

In the forward 1-component ODE at fixed $M = 0.005\,M_\odot$, $A_{\mathrm{SHE}} = 1.0$ brightens $L_{\mathrm{bol}}$ at $t = 0.2, 0.5, 1, 3, 5\,\mathrm{d}$ when $\kappa = 10\,\mathrm{cm^2\,g^{-1}}$ is held fixed, and *reverses* below baseline when $\kappa$ rises to $29\,\mathrm{cm^2\,g^{-1}}$:
- **Sustained smoothed $2\times$ (`0.1–1.0 d`):** `1.3752x, 1.6589x, 1.7467x, 1.4299x, 1.3234x` ($\kappa = 10$) vs `0.4744x, 0.5732x, 0.6076x, 0.5375x, 0.5745x` ($\kappa = 29$).
- **Original lognormal pulse ($t_{\mathrm{SHE}} = 0.35\,\mathrm{d}$):** `1.0426x, 1.4339x, 1.6646x, 1.4617x, 1.3483x` ($\kappa = 10$) vs `0.3596x, 0.4954x, 0.5789x, 0.5490x, 0.5850x` ($\kappa = 29$).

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

### 3.1 Relativistic Shifts vs $5d$ Homologues (Scope of Comparison vs the `2304.02125` $3d$ Proxy)

In `2304.02125` (line 239), elements $104 \le Z \le 112$ are substituted by $3d$-block elements $21 \le Z \le 28$. **Scope correction (revision 2):** Our atomic audit compares $Z = 104\text{--}109$ verbatim energy levels **only against their $5d$ periodic-group homologues** (Hf–Os), *not* directly against $3d$-element ($Z = 21\text{--}28$) level or opacity data. Accordingly, we **withdraw** our earlier statement that these data disprove the $3d$-block proxy; doing so would require a direct $Z = 21\text{--}28$ level/opacity comparison not performed here.

What the verbatim CI+SD/CIPT tables *do* establish is a large relativistic departure from the $5d$ homologues driven by $7s_{1/2}$ contraction/stabilization and $6d$ destabilization, shifting the lowest odd-parity ($6d \to 7p$) level downward by `1.32x–3.84x` into **wavelength bands that depend on the ion stage** — **mid-IR** for `Rf I` (`3,653.6 nm`), **near-IR** for neutral `Db I`, `Bh I`, and `Hs I` (`763.8–1,517.2 nm`), **optical** for `Rf II`, `Sg I`, and `Mt I` (`457.1–679.5 nm`), and **ultraviolet** for `Rf IV` (`197.0 nm`, which dominates at `0.1–0.2 d` in Table 3.2):

| SHE Ion | $E_{\mathrm{odd,1}}^{\mathrm{SHE}}$ ($\mathrm{cm}^{-1}$) | $\lambda_{\mathrm{odd,1}}^{\mathrm{SHE}}$ (nm, band) | $5d$ Homologue | $E_{\mathrm{odd,1}}^{5d}$ ($\mathrm{cm}^{-1}$) | Redshift $E_{5d}/E_{\mathrm{SHE}}$ | Source |
|---|---:|---:|---|---:|---:|---|
| Rf I | `2,737` | `3,653.6` (mid-IR) | Hf I | `10,508.88` | **`3.840x`** | `2109.13716` Tables I–II |
| Rf II | `19,050` | `524.9` (optical) | Hf II | `28,068.79` | **`1.473x`** | `2109.13716` Tables I–II |
| Rf IV | `50,770` | `197.0` (UV) | Hf IV | `67,039` | **`1.320x`** | `2109.13716` Tables I–II |
| Db I | `6,591` | `1,517.2` (near-IR) | Ta I | `17,385` | **`2.638x`** | `1804.08244` Tables I–II |
| Sg I | `14,717` | `679.5` (optical) | W I | (6s$\to$6p) | — | `1902.06819` Table I |
| Bh I | `12,792` | `781.7` (near-IR) | Re I | `18,950` | **`1.481x`** | `1902.06819` Table I & line 344 |
| Hs I | `13,093` | `763.8` (near-IR) | Os I | `22,615.69` | **`1.727x`** | `1902.06819` Table II & line 352 |
| Mt I | `21,879` | `457.1` (optical) | Ir I | — | — | `1902.06819` Table II |

Fine-structure spin–orbit and ground-state inversion ratios (`2109.13716`):
- **Rf II / Hf II** $d$-shell SO splitting: `7,026 / 3,050.88 = 2.303x`.
- **Rf IV / Hf IV** $d$-shell SO splitting: `9,667 / 4,692 = 2.060x`.
- **Rf IV / Hf IV** $p$-shell SO splitting: `24,949 / 9,575 = 2.606x` (`3.093 eV` vs `1.187 eV`).
- **Rf IV ground-state inversion:** $5f^{14}7s_{1/2}$ lies `3,892 cm^-1` below $6d_{3/2}$, versus Hf IV where $5d_{3/2}$ lies `18,380 cm^-1` below $6s_{1/2}$ — a net **`22,272 cm^-1` (`-2.7614 eV`) relativistic inversion**.
- **Homologous actinide opacity gap:** Even for $5f$ actinides vs $4f$ lanthanides, `2302.01780` (line 790) finds $\kappa_{\mathrm{U}}/\kappa_{\mathrm{Nd}} = 1.35$ (HFR), $2.0$ (FAC), and $4.0$ (LANL), directly contradicting `2304.02125` line 236 (1:1 lanthanide proxy for actinides).

### 3.2 Early-Time ($0.1\text{--}1\,\mathrm{d}$) Ionization Stages and Opacity-Mixing Nonlinearity

Using verbatim IPs for Rf III (`23.8505 eV`) and Rf IV (`31.9130 eV`, `2109.13716` line 510; Db I `7.034 eV`, `1804.08244` line 245) with illustrative Rf I/II estimates (`6.0, 14.4 eV`, flagged non-verbatim in JSON), we compute an illustrative **5-bin LTE Saha balance** (explicit stages I–IV plus a single lumped `V+` bin with charge weight `4`) along $M = 0.005\,M_\odot$, $v = 0.1c$:

| $t$ (d) | $T$ (K) | $\rho$ ($\mathrm{g\,cm^{-3}}$) | Rf I | Rf II | Rf III | Rf IV | Rf `V+` (lumped) | Mean charge |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.1` | `20,000` | `1.366e-10` | `0.0000` | `0.0000` | `0.0000` | `0.0199` | **`0.9801`** | **`>= 3.980`** (lower bound) |
| `0.1` | `15,000` | `1.366e-10` | `0.0000` | `0.0000` | `0.0203` | **`0.9014`** | `0.0783` | `3.058` |
| `0.2` | `12,000` | `1.707e-11` | `0.0000` | `0.0000` | `0.2616` | **`0.7375`** | `0.0009` | `2.739` |
| `0.3` | `10,000` | `5.059e-12` | `0.0000` | `0.0002` | **`0.9137`** | `0.0862` | `0.0000` | `2.086` |
| `0.5` | `7,500` | `1.093e-12` | `0.0000` | `0.0150` | **`0.9850`** | `0.0000` | `0.0000` | `1.985` |
| `1.0` | `5,000` | `1.366e-13` | `0.0000` | **`0.9919`** | `0.0081` | `0.0000` | `0.0000` | `1.008` |

*(Revision-1 correction: fixed stale `3.298` typo in v1 prose to `3.980` matching `data/relativistic_she_opacity.json`, and **withdrew** the earlier claim that `0.1–0.5 d` transport requires ion stages `IV–XI`.)* Specifically, in this illustrative trajectory:
- At `0.3 d (10,000 K)` and `0.5 d (7,500 K)`, Rf is **predominantly in stage III** (`91.4%` and `98.5%`, respectively).
- At `0.1 d (15,000 K)` and `0.2 d (12,000 K)`, Rf is **predominantly in stage IV** (`90.1%` and `73.8%`, respectively).
- Only at the hottest early point `(0.1 d, 20,000 K)` does population spill into the lumped **`V+` bin (`98.0%`)**, making `mean_stage_charge = 3.98` a *lower bound*. Because this 5-bin Saha calculation truncates at `V+` (no Rf ionization potentials above Rf IV are included), it **cannot** determine how `V+` distributes among stage V and higher stages (and cannot show a need up to XI). It shows only that `2412.16688` (which stops at Lr, stages I–IV) lacks both $Z \ge 104$ elements and the $\ge \mathrm{V}$ ions populated at `(0.1 d, 20,000 K)`. For context, `2304.05810` computes higher stages (up to XI) only for $Z \le 88$ (stopping at Ra).

Furthermore, in `2412.16688` (line 315), naive abundance-weighted averaging of single-element Planck mean expansion opacities gives `0.11 cm^2 g^-1` versus the true mixture HFR value `1.13 cm^2 g^-1` (**`10.27x` underestimate**) because of Sobolev saturation ($1 - e^{-\tau_l}$). In a lanthanide/actinide-saturated baseline ($\kappa_{\mathrm{base}} = 10\,\mathrm{cm^2\,g^{-1}}$) with $X_{Z\ge 104} = 0.030$, linear-mixing $\kappa_{\mathrm{SHE}} \in [0.5, 30]\,\mathrm{cm^2\,g^{-1}}$ shifts $\kappa_{\mathrm{eff}}$ only by `-2.85%` to `+6.00%` (`9.72` to `10.60 cm^2 g^-1`); the larger artificial blue shift in `2304.02125` Fig. 4 arises from *mass renormalization* that redistributes ejecta out of $f$-block elements into $3d$ proxies.

Additionally, `2605.26613` (lines 575–577) shows that the **work per ion pair** agrees to within `<50%` across $\beta$-electrons, $\alpha$-particles, and fission fragments, indicating that late-time non-thermal ionization states alone also depend only weakly on which decay channel dominates.

---

## 4. Multi-Component Radiative-Diffusion, Fisher-Information, and Bayesian Identifiability Results

Computed on a single-core CPU compute node in [`submission/kilonova_rt_fisher_bayesian.py`](submission/kilonova_rt_fisher_bayesian.py) ([`data/rt_fisher_bayesian.json`](data/rt_fisher_bayesian.json), schema `pc-5338-rt-fisher-bayesian/2`). The forward model couples a 2-component (equatorial red + polar blue) Metzger/Arnett implicit backward-Euler diffusion ODE with Barnes (2016) channel-specific thermalization ($f_{\beta,e}, f_\alpha, f_{\mathrm{ff}}, f_\gamma$), opacity-dependent UV/optical line blanketing, Korobkin (2021) / Kawaguchi (2024) viewing-angle modulation ($\theta$, $\phi_{\mathrm{3D}}$), and Piro & Kollmeier (2018) shock cooling.

**Consistency upgrades in revision 1:**
1. **Identical Gaussian priors in Fisher and profile likelihood:** Every prior used in `fisher_analysis` — $\sigma(\theta) = 15^\circ$, $\sigma(\phi_{\mathrm{3D}}) = 0.35$, $\sigma(\ln\kappa_{\mathrm{SHE}}) = 0.35$ (fixed to `0` under $H_0$ since $A_{\mathrm{SHE}}=0$, and collinear with $\ln\kappa_r$ in $H_1$ leaving $\sigma_{A,\mathrm{marg}}$ unchanged), $\sigma(E_{\mathrm{shock}}) = 3\times 10^{47}\,\mathrm{erg}$, $\sigma(\dot{q}_0) = 0.3$, $\sigma(\delta) = 0.1$ — is now included directly in the MAP profile-likelihood objective $\Delta\chi^2 = \chi^2_{\mathrm{data}} + \chi^2_{\mathrm{prior}}$ (prior means equal `true_params`, so $\chi^2_{H_1} = 0$ identically).
2. **Free background heating $(\dot{q}_0, \delta)$:** Added across `B1`–`D3` and the full sweep (`q0` prior `0.3`, `delta` prior `0.1`; Control `A` intentionally fixes all parameters including `q0, delta`).
3. **Deterministic 7-start optimization:** Eliminates false local-minimum inflation (e.g., at $A_{\mathrm{SHE}} = 8.8$ polar, single-start stalled at `12.535σ` while multi-start found `5.370σ`; in `D3` `with_priors_fixed_q0_delta`, single-start gave `5.402σ` lognormal / `4.651σ` sustained while multi-start found deeper `E_shock > 0` minima at `4.720σ` / `3.615σ`).
4. **Both heating-excess shapes evaluated:** Table below compares the **original v1 `lognormal` pulse** (amplitude scaled by constant $\dot{q}_{\mathrm{base}}(0.35\,\mathrm{d})$) against a **smoothed sustained `2x` plateau (`sustained_box`)** over `[0.1, 1.0] d` using $w(t) = \sigma(\ln(t/0.1)/\epsilon)\sigma(\ln(1.0/t)/\epsilon)$ with $\epsilon = 0.08$, scaled by $\dot{q}_{\mathrm{base}}(t)$ and weighted by $f_{\mathrm{ff}}(t)$ ($\ge 0.9998$ across $0.1\text{--}1.0\,\mathrm{d}$).

Total-heating ratio $\dot{q}_{\mathrm{tot}}(t)/\dot{q}_{\mathrm{base}}(t)$ at $A_{\mathrm{SHE}} = 1.0$ ($M_r = 0.02\,M_\odot$, $v_r = 0.12c$, $\dot{q}_0 = 1.0$, $\delta = 1.3$):

| Profile | `0.05 d` | `0.10 d` | `0.20 d` | `0.35 d` | `0.60 d` | `1.00 d` | `2.00 d` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `sustained_box` (posed `0.1–1 d` `2x`) | `1.0002` | `1.5000` | `1.9998` | `2.0000` | `1.9982` | `1.4999` | `1.0002` |
| `lognormal` (original v1 pulse) | `1.0001` | `1.0135` | `1.2782` | `2.0001` | `2.2829` | `1.6648` | `1.0751` |

All Fisher correlation matrices are strictly positive definite (`min_eig >= 1.434e-4`), centered finite-difference steps pass convergence verification (`fd_step_rel_diff <= 2.502e-6`; control `A` `4.625e-8` sustained / `3.940e-8` lognormal), and all `least_squares` profile optimizers converge (`all_conv = True`).

### 4.1a Primary Phase Diagram: Smoothed Sustained $2\times$ Excess (`0.1–1.0 d`, Consistent Priors + Free $\dot{q}_0, \delta$)

| Scenario | Free Params / Priors | $\mathrm{SNR}_{\mathrm{fixed}}$ | $\mathrm{SNR}_{\mathrm{marg}}$ | VIF | Profile $\sigma$ | $\ln B_{10}$ | Min $A_{\mathrm{SHE}}$ ($3\sigma$) |
|---|---|---:|---:|---:|---:|---:|---:|
| `A_fixed_M_v_k_1D_bol` | Fixed $M,v,\kappa,\dot{q}_0,\delta$, 1D bol | `11.936` | `11.936` | `1.0` | **`11.936`** | `+67.371` | `0.251` |
| `B1_free_Mvk_1D_bol` | Free $(M_r,v_r,\kappa_r,\dot{q}_0,\delta)$, 1D bol | `11.936` | `2.466` | `23.4` | **`3.754`** | `+4.761` | `1.216` |
| `B2_free_Mvk_1D_grizJHK` | Free $(M_r,v_r,\kappa_r,\dot{q}_0,\delta)$, 1D `grizJHK` | `45.938` | `7.775` | `34.9` | **`13.055`** | `+81.777` | `0.386` |
| `C1_2comp_early_0p1d` | 2-comp + $(\dot{q}_0,\delta)$, $\theta=30^\circ$, $t_0=0.1\,\mathrm{d}$ | `14.705` | `0.546` | `726.5` | **`0.642`** | `-0.572` | `5.499` |
| `C2_2comp_AT2017gfo` | 2-comp + $(\dot{q}_0,\delta)$, $\theta=30^\circ$, $t_0=0.45\,\mathrm{d}$ | `14.688` | `0.402` | `1334.7` | **`0.439`** | `-0.376` | `7.462` |
| `C3_2comp_AT2023vfi` | 2-comp + $(\dot{q}_0,\delta)$, $\theta=30^\circ$, $t_0=1.2\,\mathrm{d}$ | `12.825` | `0.238` | `2895.7` | **`0.268`** | `+0.036` | `12.588` |
| `C4_2comp_equatorial_80deg` | 2-comp + $(\dot{q}_0,\delta)$, $\theta=80^\circ$, $t_0=0.1\,\mathrm{d}$ | `19.152` | `1.250` | `234.7` | **`1.434`** | `-0.578` | `2.400` |
| `D1_full_3D_shock_opacity` | +shock, $\theta$, $\phi_{3D}$, $\kappa_{\mathrm{SHE}}$, $\dot{q}_0$, $\delta$, `0.10 mag` | `14.705` | `0.465` | `998.8` | **`0.542`** | `-0.472` | `6.447` |
| `D2_full_3D_0p20mag_floor` | Same + `0.20 mag` nuclear floor | `7.353` | `0.281` | `683.2` | **`0.322`** | `-0.063` | `10.665` |
| `D3_equatorial_0p05mag` | $\theta=80^\circ$ + full + $\dot{q}_0$, $\delta$ + `0.05 mag` | `38.305` | `1.834` | `436.4` | **`2.218`** | `+0.470` | `1.636` |

*(Accounting for truncation of the flat prior $A_{\mathrm{SHE}} \in [0, 10]$ at $A \ge 0$ lowers `ln B10` slightly where $\sigma_{A,\mathrm{marg}}$ is large — e.g., `C1: -0.918`, `C3: -0.461`, `D1: -0.859`, `D2: -0.566`, `D3: +0.436`; all stored in `laplace_ln_B10_truncated_A_0_10`.)*

### 4.1b Parallel Phase Diagram: Original Lognormal Pulse ($t_{\mathrm{SHE}} = 0.35\,\mathrm{d}$, Consistent Priors + Free $\dot{q}_0, \delta$)

| Scenario | $\mathrm{SNR}_{\mathrm{fixed}}$ | $\mathrm{SNR}_{\mathrm{marg}}$ | VIF | Profile $\sigma$ | $\ln B_{10}$ | Min $A_{\mathrm{SHE}}$ ($3\sigma$) |
|---|---:|---:|---:|---:|---:|---:|
| `A_fixed_M_v_k_1D_bol` | `10.161` | `10.161` | `1.0` | **`10.161`** | `+47.921` | `0.295` |
| `B1_free_Mvk_1D_bol` | `10.161` | `2.253` | `20.3` | **`3.389`** | `+3.546` | `1.332` |
| `B2_free_Mvk_1D_grizJHK` | `44.593` | `8.079` | `30.5` | **`15.054`** | `+109.833` | `0.371` |
| `C1_2comp_early_0p1d` | `15.523` | `0.606` | `656.1` | **`0.715`** | `-0.627` | `4.950` |
| `C2_2comp_AT2017gfo` | `15.522` | `0.431` | `1299.2` | **`0.475`** | `-0.428` | `6.967` |
| `C3_2comp_AT2023vfi` | `13.557` | `0.244` | `3084.2` | **`0.272`** | `+0.037` | `12.290` |
| `C4_2comp_equatorial_80deg` | `19.960` | `1.364` | `214.0` | **`1.563`** | `-0.473` | `2.199` |
| `D1_full_3D_shock_opacity` | `15.523` | `0.565` | `754.7` | **`0.666`** | `-0.591` | `5.309` |
| `D2_full_3D_0p20mag_floor` | `7.761` | `0.329` | `557.2` | **`0.381`** | `-0.199` | `9.124` |
| `D3_equatorial_0p05mag` | `39.921` | `2.263` | `311.3` | **`2.734`** | `+1.536` | `1.326` |

**Direct confirmation of the symbolic null vector and background-heating degeneracy:** In `C1–C3`, posterior correlations remain tightly coupled to both the exact null direction $(M_r, \kappa_r, \dot{q}_0)$ and the decay slope $\delta$:
- `sustained_box`: $\rho(A_{\mathrm{SHE}}, M_r) = -0.771$ (`C1`), `-0.845` (`C2`), `-0.944` (`C3`); $\rho(A_{\mathrm{SHE}}, \kappa_r) = +0.779$, `+0.851`, `+0.946`; $\rho(A_{\mathrm{SHE}}, \delta) = +0.737$, `+0.705`, `+0.055`; $\rho(A_{\mathrm{SHE}}, \dot{q}_0) = -0.325$ to $-0.381$. In `D3`, $\rho(A_{\mathrm{SHE}}, \delta) = +0.680$ and $\rho(A_{\mathrm{SHE}}, E_{\mathrm{shock}}) = -0.495$ dominate the loss from $3.615\sigma \to 2.218\sigma$ when $(\dot{q}_0, \delta)$ are freed (`q0: 1.0 -> 1.115`, `delta: 1.3 -> 1.252`, `E_shock: 0 -> 1.85e46 erg`, `M_r: 0.020 -> 0.0243`, `k_r: 10.0 -> 8.952`, `theta: 80.0 -> 85.8 deg`).
- `lognormal`: $\rho(A_{\mathrm{SHE}}, M_r) = -0.760$ (`C1`), `-0.840` (`C2`), `-0.948` (`C3`); $\rho(A_{\mathrm{SHE}}, \kappa_r) = +0.764$, `+0.845`, `+0.949`; $\rho(A_{\mathrm{SHE}}, \delta) = +0.750$, `+0.736`, `+0.047`; `D3` shifts `q0: 1.0 -> 1.114`, `delta: 1.3 -> 1.235`, `E_shock: 0 -> 7.38e45 erg`, `theta: 80.0 -> 84.9 deg`.
- In `D1–D3`, `corr(A_she, k_she_shift) = 0.0` exactly because `k_she_shift` is strictly collinear with $\ln\kappa_r$ once $\kappa_r$ is unconstrained.

### 4.1c Ablation: Isolating Priors, Free $(\dot{q}_0, \delta)$, and Heating-Excess Shape ($A_{\mathrm{SHE}} = 1.0$)

All entries below use deterministic 7-start optimization (`ablation_priors_q0_delta_and_shape` in JSON):

| Shape | Case | No priors, fixed $\dot{q}_0,\delta$ ($\sigma$ / $\ln B_{10}$) | With priors, fixed $\dot{q}_0,\delta$ ($\sigma$ / $\ln B_{10}$) | With priors + free $\dot{q}_0,\delta$ ($\sigma$ / $\ln B_{10}$) |
|---|---|---:|---:|---:|
| `lognormal` | `C1` polar `0.10 mag` | `1.122` / `-0.706` | `1.122` / `-0.706` | `0.715` / `-0.627` |
| `lognormal` | `C4` eq `0.10 mag` | `2.779` / `+1.641` | `2.779` / `+1.641` | `1.563` / `-0.473` |
| `lognormal` | `D1` polar `0.10 mag` | `0.687` / `-0.884` | `0.903` / `-0.712` | `0.666` / `-0.591` |
| `lognormal` | `D2` polar `0.20 mag` | `0.343` / `-0.473` | `0.499` / `-0.407` | `0.381` / `-0.199` |
| `lognormal` | `D3` eq `0.05 mag` | `4.575` / `+7.812` | `4.720` / `+8.483` | **`2.734` / `+1.536`** |
| `sustained_box` | `C1` polar `0.10 mag` | `0.993` / `-0.720` | `0.993` / `-0.720` | `0.642` / `-0.572` |
| `sustained_box` | `C4` eq `0.10 mag` | `2.410` / `+0.823` | `2.410` / `+0.823` | `1.434` / `-0.578` |
| `sustained_box` | `D1` polar `0.10 mag` | `0.494` / `-0.786` | `0.721` / `-0.648` | `0.542` / `-0.472` |
| `sustained_box` | `D2` polar `0.20 mag` | `0.247` / `-0.336` | `0.419` / `-0.279` | `0.322` / `-0.063` |
| `sustained_box` | `D3` eq `0.05 mag` | `3.383` / `+3.328` | `3.615` / `+4.139` | **`2.218` / `+0.470`** |

*(Comparison with single-start reviewer rerun: single-start from `p0_base` reproduces `D1 = 1.039σ`, `D3 = 5.402σ` [`lognormal`, with priors] and `D3 = 4.651σ` [`sustained_box`, with priors, `eps = 0.08`]; deterministic 7-start optimization finds slightly deeper `E_shock > 0` minima at `D1 = 0.903σ`, `D3 = 4.720σ` [`lognormal`] and `D3 = 3.615σ` [`sustained_box`].)*

### 4.2 Heating-Ratio Sweep and Combined Nuclear-Model Stress Test (Full Nuisance + Free $\dot{q}_0, \delta$, $0.1\text{--}45\,\mathrm{d}$)

**Primary: `sustained_box` (`0.1–1.0 d` smoothed plateau)**

| Heating Benchmark | $A_{\mathrm{SHE}}$ | Polar $30^\circ$, `0.10 mag` ($\sigma$ / $\ln B_{10}$) | Eq $80^\circ$, `0.10 mag` ($\sigma$ / $\ln B_{10}$) | Eq $80^\circ$, `0.05 mag` ($\sigma$ / $\ln B_{10}$) |
|---|---:|---:|---:|---:|
| Illustrative `+35%` sub-$2\times$ sensitivity\* | `0.35` | `0.204` / `-0.760` | `0.470` / `-1.504` | `0.862` / `-1.833` |
| Posed PC-005338 (`2x`) | `1.00` | `0.542` / `-0.472` | `1.255` / `-0.694` | `2.218` / `+0.470` |
| `2304.02125` HFB `Z=all/Z<104` (`3.20x`, $Z \ge 104$ only) | `2.20` | `1.161` / `+0.138` | `2.721` / `+2.331` | **`4.552` / `+8.549`** |
| Combined HFB/FRDM stress test (`9.80x`, **not** SHE-only†) | `8.80` | `4.917` / `+12.089` | `6.485` / `+20.997` | `11.239` / `+62.713` |

**Parallel: original `lognormal` pulse ($t_{\mathrm{SHE}} = 0.35\,\mathrm{d}$)**

| Heating Benchmark | $A_{\mathrm{SHE}}$ | Polar $30^\circ$, `0.10 mag` ($\sigma$ / $\ln B_{10}$) | Eq $80^\circ$, `0.10 mag` ($\sigma$ / $\ln B_{10}$) | Eq $80^\circ$, `0.05 mag` ($\sigma$ / $\ln B_{10}$) |
|---|---:|---:|---:|---:|
| Illustrative `+35%` sub-$2\times$ sensitivity\* | `0.35` | `0.253` / `-0.962` | `0.580` / `-1.659` | `1.074` / `-1.856` |
| Posed PC-005338 (`2x`) | `1.00` | `0.666` / `-0.591` | `1.508` / `-0.515` | `2.734` / `+1.536` |
| `2304.02125` HFB `Z=all/Z<104` (`3.20x`, $Z \ge 104$ only) | `2.20` | `1.376` / `+0.273` | **`3.023` / `+3.086`** | **`5.287` / `+12.026`** |
| Combined HFB/FRDM stress test (`9.80x`, **not** SHE-only†) | `8.80` | `5.370` / `+14.417` | `8.799` / `+38.543` | `15.990` / `+127.235` |

\*Generic sub-$2\times$ early-heating sensitivity point — **not** presented as a superheavy-element excess from `2611.36702`. That paper (30-tracer GR$\nu$RMHD disk ensemble, $\langle Y_e \rangle = 0.247$) reports a `1.4451x` (`~1.45x`) max-to-min spread in *peak bolometric luminosity* across 7 nuclear mass models (`HFB27 = 1.552e40`, `HFB31 = 1.074e40 erg s^-1`; `HFB27` vs `FRDM2012 = 1.210e40` is `+28.26%` own-peak / `+31.64%` in `tab:lcstats`), not an isolated $Z \ge 104$ heating excess.  
†From the `2304.02125` 1-day equal-heating masses (`0.00051`, `0.00163`, and `0.005 M_sun`), `0.005 / 0.00051 = 9.804x` factorizes into **`3.196x`** from $Z \ge 104$ nuclei (`0.00163 / 0.00051`) $\times$ **`3.067x`** from an HFB-vs-FRDM difference **already present below $Z = 104$** (`0.005 / 0.00163`). Thus the `9.80x` row **cannot** support polar-view detection of a pure $Z \ge 104$ excess; the $Z \ge 104$-only `3.20x` row yields only **`1.161σ` (sustained) / `1.376σ` (lognormal)** in polar view (`0.10 mag`).

---

## 5. Nuclear-Table Audit and Primary-Source Errata (`E1`–`E12`)

Computed in [`submission/audit_she_nuclear_tables.py`](submission/audit_she_nuclear_tables.py) ([`data/nuclear_table_audit.json`](data/nuclear_table_audit.json)). All lines checked verbatim against opened open-access arXiv LaTeX sources (zero `.tex` redistributed).

1. **E1 (`2304.02125` Table sums & `line 148` verified, `Z >= 107` negligible):** At 7.5 h, $\sum X^{\mathrm{HFB}} = 0.02947$ (matches `3.0e-2`), $\sum X^{\mathrm{FRDM}} = 1.589\times 10^{-5}$ (matches `1.6e-5`), with `>99.9999%` of HFB $Z \ge 104$ mass concentrated in $Z = 104\text{--}106$ (`X_{Z>=107} = 6.69e-10`). Total SHE heating is `7.845e42 erg s^-1` (HFB, `99.992%` fission) vs `3.681e39 erg s^-1` (FRDM) — a **`2,131x`** ratio at 7.5 h (`396.3x` at 1 d, `586.5x` at 1 w, `22,646x` at 1 mo).
2. **E2 (`2304.02125` line 200 vs Tables 1–2, $^{275}\mathrm{Rf}\to{}^{275}\mathrm{Db}$ secular equilibrium):** Text quotes $t_{1/2}(^{275}\mathrm{Rf}) = 7.1\,\mathrm{h}$, while $X(^{275}\mathrm{Rf})$, $X(^{275}\mathrm{Db})$, and $X(^{275}\mathrm{Sg})$ *all* decay between 7.5 h and 1 d with $t_{1/2,\mathrm{eff}} = 3.331, 3.329, 3.356\,\mathrm{h}$, keeping $X(^{275}\mathrm{Db})/X(^{275}\mathrm{Rf}) = 0.01847$ (7.5 h) and $0.01844$ (1 d) and $\dot{Q}(^{275}\mathrm{Db})/\dot{Q}(^{275}\mathrm{Rf}) = 1.660\text{--}1.663$. If $7.1\,\mathrm{h}$ is the partial SF half-life, competing $\beta$-decay at $1.66\times$ gives $t_{1/2,\mathrm{tot}} \approx 2.67\,\mathrm{h}$ (consistent with the $3.33\,\mathrm{h}$ decay and $Q_{\mathrm{sf}} \approx 260\text{--}278\,\mathrm{MeV}$). Also $^{269}\mathrm{Rf}$ decays with $t_{1/2,\mathrm{eff}} = 74.5\text{--}75.0\,\mathrm{d}$ (`15x` shorter than `KZ` `3.07 yr` in `2611.36702`), and $^{268}\mathrm{Rf}(\alpha)$ / $^{278}\mathrm{Db}(\mathrm{f})$ show `16.9x` / `7.47x` specific-$\dot{q}$ discrepancies between HFB and FRDM.
3. **E3 (`2304.02125` line 275 mass renormalization):** Equalizing 1-day heating to FRDM `0.005 M_sun` yields `0.00051` (HFB `Z=all`), `0.00163` (HFB `Z<104`), `0.00541 M_sun` (HFB `Z<90`) — i.e., `Z >= 104` supplies `68.71%` of HFB 1-day heating (`3.196x` over `Z < 104`: `0.00163/0.00051`), while the remaining `3.067x` (`0.005/0.00163`) of the combined `9.804x` HFB-vs-FRDM ratio (`0.005/0.00051 = 3.196 × 3.067`) is already present below $Z = 104$ (vs the `~2x` figure in `2304.01850`).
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
- Runs `submission/tamper_suite.py` (**`21/21`** synthetic corruptions rejected, including three revision-1 regression checks for Saha `3.98` lower-bound/truncation, `sustained_box` `2x` plateau, and `q0` prior inclusion in the profile likelihood).
- Verifies SHA-256 hashes and byte counts of every tracked file against `manifest.json`.
- Confirms `PYC_COUNT=0`.
