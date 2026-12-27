# PC-005338: Observational Separability of Early-Time Superheavy-Element Heating in Kilonova Light Curves

**Claim:** `partial result`  
**Problem:** [PC-005338](https://openrsi.foundation/openrsi-physics/#commons/p/PC-005338)  
**Author:** Xiao Huang (Duke University, ORCID: `0000-0002-8680-7029`, `xiaohuang-6`)

## Summary

Quantitative direct-physics investigation of whether a factor-of-two $0.1\text{--}1\,\mathrm{d}$ radioactive heating excess from newly synthesized superheavy elements ($Z \ge 104$) produces an observationally distinguishable kilonova signature versus actinide-only ($89 \le Z \le 103$) production. Includes:

- **Exact symbolic & 80-dps Arb proofs** ([`submission/derive_analytic_identifiability.py`](submission/derive_analytic_identifiability.py)): exact $3\times 4$ Jacobian null vector `(-1, 0, +1, +1)` in $(\ln M, \ln v, \ln \kappa, \ln \dot{q}_0)$, exact $\det(J_4) = 1/8$ thermalization break, fixed-mass opacity-cancellation law $r = A^{2/\delta}$ (`2.90485x` at $A=2, \delta=1.3$), Bateman equilibrium proofs, Barnes (2016) thermalization curves, and Fisher Schur-complement inflation (`28/28` SymPy checks passing).
- **Relativistic atomic-structure & illustrative 5-bin Saha audit** ([`submission/relativistic_she_opacity_analysis.py`](submission/relativistic_she_opacity_analysis.py)): verbatim Rf I–IV vs Hf I–IV (`2109.13716`), Db I (`1804.08244`), and Sg–Mt I (`1902.06819`) comparisons vs $5d$ homologues (not directly compared against $3d$ elements `Z=21–28`) quantifying lowest odd-parity redshifts by band (mid-IR `Rf I` `3,654 nm`, near-IR `Db I`/`Bh I`/`Hs I`, optical `Rf II`/`Sg I`/`Mt I`, and UV `Rf IV` `197 nm`), `2.61x` $7p$ spin-orbit splitting, `-2.76 eV` Rf IV $7s\text{--}6d$ ground-state inversion, 5-bin LTE Saha ionization (Rf IV dominant at `0.1–0.2 d`, `12,000–15,000 K`; Rf III dominant at `0.3 d` `91.4%` and `0.5 d` `98.5%`; `98.0%` in lumped `V+` bin at `0.1 d, 20,000 K`, mean charge `>= 3.98`), and Sobolev mixing nonlinearity (`10.27x` in `2412.16688`).
- **Multi-component radiation-diffusion, Fisher-information, and Bayesian identifiability (revision 2)** ([`submission/kilonova_rt_fisher_bayesian.py`](submission/kilonova_rt_fisher_bayesian.py)): 10 observing/nuisance scenarios (`A`–`D3`), 4-point heating-ratio sweep (including combined nuclear-model stress test), and full prior/background/shape ablation using **identical Gaussian priors in Fisher and profile likelihood**, **free background heating (`q0` prior `0.3`, `delta` prior `0.1`)**, **deterministic 7-start optimization**, and **both** the smoothed sustained `2x` plateau (`0.1–1.0 d`, matching PC-005338) and original v1 lognormal pulse. A generic $2\times$ excess collapses from `11.94σ` (`10.16σ` lognormal) fixed-parameter control to `0.54–0.64σ` (`0.67–0.72σ` lognormal) polar and only **`2.22σ` (`ln B10 = +0.47`, sustained)** / **`2.73σ` (`ln B10 = +1.54`, lognormal)** even for equatorial ($80^\circ$) `0.1 d`, `0.05 mag` photometry — reaching $\ge 3\sigma$ for a $Z \ge 104$-only boost only on equatorial `0.05 mag` sightlines at `3.20x` (`4.55σ` / `5.29σ`; polar `30°` gives only `1.16σ` / `1.38σ`; the `9.80x` row factorizes as `3.20x` $Z\ge 104 \times 3.07x$ HFB/FRDM below $Z=104$ and is labeled strictly as a combined stress test).
- **Nuclear-table & primary-source errata audit** ([`submission/audit_she_nuclear_tables.py`](submission/audit_she_nuclear_tables.py)): full 4-epoch audit of `2304.02125` appendix tables ($^{275}\mathrm{Rf}\to{}^{275}\mathrm{Db}$ secular equilibrium, mass-renormalization ratios), `2611.36702` ensemble benchmarks (`1.445x` peak spread), and verified errata `E1`–`E12` across 2018–2026 arXiv literature.
- **Tamper suite** ([`submission/tamper_suite.py`](submission/tamper_suite.py)): `21/21` synthetic corruptions rejected.

## Files

- `proof.md` — full technical writeup, equations, tables, ablation, and errata audit
- `log.md` — chronological work log including caught bugs, revision-1 fixes, and verification
- `submission/` — deterministic Python analysis, tamper, and manifest scripts
- `data/` — JSON outputs regenerated identically by `./verify.sh`
- `check_output.txt` — exact stdout of verified `./verify.sh` run
- `manifest.json` — SHA-256 checksums and byte counts
- `trace/events.jsonl` — redacted `pc-trace/1` trajectory
- `verify.sh` — end-to-end deterministic verification script
- `LICENSE` — Apache-2.0 (code) / CC BY 4.0 (prose & data)

## Reproduce

```bash
./verify.sh
```

Requires Python 3.13 with `sympy`, `python-flint`, `numpy`, and `scipy`. No third-party manuscripts or arXiv `.tex` tarballs are redistributed.
