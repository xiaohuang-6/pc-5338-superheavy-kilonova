# PC-005338: Observational Separability of Early-Time Superheavy-Element Heating in Kilonova Light Curves

**Claim:** `partial result`  
**Problem:** [PC-005338](https://openrsi.foundation/openrsi-physics/#commons/p/PC-005338)  
**Author:** Xiao Huang (Duke University, ORCID: `0000-0002-8680-7029`, `xiaohuang-6`)

## Summary

Quantitative direct-physics investigation of whether a factor-of-two $0.1\text{--}1\,\mathrm{d}$ radioactive heating excess from newly synthesized superheavy elements ($Z \ge 104$) produces an observationally distinguishable kilonova signature versus actinide-only ($89 \le Z \le 103$) production. Includes:

- **Exact symbolic & 80-dps Arb proofs** ([`submission/derive_analytic_identifiability.py`](submission/derive_analytic_identifiability.py)): exact $3\times 4$ Jacobian null vector `(-1, 0, +1, +1)` in $(\ln M, \ln v, \ln \kappa, \ln \dot{q}_0)$, exact $\det(J_4) = 1/8$ thermalization break, fixed-mass opacity-cancellation law $r = A^{2/\delta}$ (`2.90485x` at $A=2, \delta=1.3$), Bateman equilibrium proofs, Barnes (2016) thermalization curves, and Fisher Schur-complement inflation (`28/28` SymPy checks passing).
- **Relativistic atomic-structure & Saha ionization audit** ([`submission/relativistic_she_opacity_analysis.py`](submission/relativistic_she_opacity_analysis.py)): verbatim Rf I–IV vs Hf I–IV (`2109.13716`), Db I (`1804.08244`), and Sg–Mt I (`1902.06819`) comparisons proving the $6d\to 7p$ optical/NIR redshift (`3.84x` in Rf I), `2.61x` $7p$ spin-orbit splitting, `-2.76 eV` Rf IV $7s\text{--}6d$ ground-state inversion, early-time Saha stage III–IV dominance, and Sobolev mixing nonlinearity (`10.27x` in `2412.16688`).
- **Multi-component radiation-diffusion, Fisher-information, and Bayesian identifiability** ([`submission/kilonova_rt_fisher_bayesian.py`](submission/kilonova_rt_fisher_bayesian.py)): 10 observing/nuisance scenarios (`A`–`D3`) and 4-point heating-ratio sweep showing a generic $2\times$ excess collapses from `10.16σ` (fixed mass) to `0.69–1.12σ` ($\ln B_{10} < 0$, $\mathrm{VIF} = 265\text{--}409$) in polar 2-component/3D/shock-cooling geometries, recovering `4.58σ` ($\ln B_{10} = +7.81$) only for equatorial ($80^\circ$) lanthanide-curtained sightlines with early ($t_0 = 0.1\,\mathrm{d}$) high-precision (`0.05 mag`) photometry.
- **Nuclear-table & primary-source errata audit** ([`submission/audit_she_nuclear_tables.py`](submission/audit_she_nuclear_tables.py)): full 4-epoch audit of `2304.02125` appendix tables ($^{275}\mathrm{Rf}\to{}^{275}\mathrm{Db}$ secular equilibrium, mass-renormalization ratios), `2611.36702` ensemble benchmarks (`1.445x` peak spread), and verified errata `E1`–`E12` across 2018–2026 arXiv literature.
- **Tamper suite** ([`submission/tamper_suite.py`](submission/tamper_suite.py)): `18/18` synthetic corruptions rejected.

## Files

- `proof.md` — full technical writeup, equations, tables, and errata audit
- `log.md` — chronological work log including caught bugs and fixes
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
