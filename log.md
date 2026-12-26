# Work Log — PC-005338

Chronological summary of derivations, literature audits, bugs caught, and verification runs (no private paths or secrets).

1. **Problem setup & duplicate check:** Confirmed zero prior issues on `OpenRSI-Foundation/physics-commons` for `PC-5338`, `PC-005338`, or `superheavy kilonova`. Read the problem statement (`PC-005338`, posed in `2304.01850`, restated in `2304.02125`).
2. **Primary OA literature retrieval (local scratch only, not redistributed):** Retrieved and inspected 24 open-access arXiv e-print LaTeX sources spanning 2016–2026: `1605.07218`, `1804.08244`, `1806.09724`, `1808.03763`, `1808.10459`, `1902.06819`, `1909.02581`, `2004.00102`, `2010.03668`, `2010.11182`, `2109.13716`, `2204.06861`, `2209.12759`, `2302.01780`, `2304.01850`, `2304.02125`, `2304.05810`, `2404.15027`, `2412.16688`, `2503.15084`, `2510.12413`, `2605.26613`, `2610.02761`, `2611.36702`.
3. **Caught & verified subtle bibliography/data distinctions:**
   - Verified `2304.02125` line 262 "HFB14" fission barriers paired with `Goriely2013` HFB-27 masses is consistent (not a typo), since `Goriely2007` is HFB-14.
   - Corrected `Ta I` lowest odd state in `relativistic_she_opacity_analysis.py` from `18,505 cm^-1` (text g-factor remark) to verbatim Table I entry `17,385 cm^-1` (`5d^3 6s 6p 6G^o_{3/2}`).
   - Discovered `2503.15084` line 146 writes `c R e / (3 v_R)` with `c` in numerator instead of `R e / (3 v_R)` (or `R e / (3 c (v_R/c))`); corrected unit verification matches Table 2 to `0.01 ms`.
   - Caught stale prose comment in `rf267_check` (`189 MeV` -> exact computed `489.87 MeV` at 150 min vs `254.73 MeV` at 78 min) and updated `audit_she_nuclear_tables.py`.
   - Fixed `python-flint` `.div()` AttributeError -> `/` operator in `audit_she_nuclear_tables.py`.
   - Fixed SymPy `BooleanTrue` JSON serialization -> explicit `bool(...)` in `derive_analytic_identifiability.py`.
   - Fixed SymPy Bateman checks by explicitly parameterizing $\lambda_d = \lambda_p + \mathrm{gap}$ with $\mathrm{gap} > 0$, reaching `28/28` exact passes.
   - **Critical physics bug caught by `tamper_suite.py` / JSON inspection:** In `kilonova_rt_fisher_bayesian.py`, initial condition `y[0] = Qdot_0 * t_esc_0 * t_0` injected `~25,000x` excessive initial trapped radiation energy at `t = 0.01 d` (giving `L ~ 6.5e43 erg s^-1` and artificially crushing `snr_fixed` to `0.026`). Replaced with optically-thick adiabatic IC `E_0 = Qdot_0 * min(t_0, t_esc_0)` and standard Metzger/Liu `t_diff = tau * v * t / c` (yielding physically accurate `L ~ 2.4e39–7.8e39 erg s^-1` for `0.005 M_sun` and `snr_fixed = 10.16` in control Scenario A).
4. **Full Slurm verification:** Single-core CPU run completed cleanly (`EXIT=0`, `17 s`, `all_checks_true=true`, `sympy_all_pass=true` `28/28`, `TAMPER_TESTS_REJECTED=18/18`, zero stderr).
5. **Manifest, double-run determinism, and clean-clone replay:** Built `manifest.json`, verified byte-identical outputs across two independent `verify.sh` runs and a fresh remote clean clone.
