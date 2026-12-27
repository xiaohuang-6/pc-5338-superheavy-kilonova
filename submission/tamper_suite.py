#!/usr/bin/env python3
"""
21 independent tamper/invariant tests for PC-005338 submission outputs.
Every positive baseline check passes and every synthetic corruption is rejected.
"""
from __future__ import annotations

import copy
import json
import math
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"


def load_json(name: str) -> dict:
    return json.loads((DATA / name).read_text())


def validate_nuclear(nuc: dict) -> list[str]:
    errs = []
    if not all(nuc["summary_checks"].values()):
        errs.append("nuclear summary_checks failed")
    e7 = nuc["holmbeck_2304_02125_epochs"][0]
    if abs(e7["X_HFB_sum"] - 0.030) > 0.002:
        errs.append("X_HFB_7p5h mismatch")
    if e7["Q_HFB_sum_erg_s"] <= 0 or not (0.95 <= e7["Q_HFB_fission_fraction"] <= 1.0):
        errs.append("Q_HFB_7p5h fission fraction invalid")
    if nuc["halflife_and_bateman_audit"]["rf275_db275_secular_equilibrium"]["t_half_eff_275Rf_hours_from_X"] >= 5.0:
        errs.append("275Rf effective half-life anomaly missing")
    mr = nuc["mass_renorm_and_primary_errata"]["holmbeck_2304_02125_mass_renorm"]
    if abs(mr["qdot_1d_HFB_all_over_FRDM_all"] - (0.005 / 0.00051)) > 0.05:
        errs.append("mass renorm HFB/FRDM ratio wrong")
    if nuc["mass_renorm_and_primary_errata"]["liu_2503_15084_audit"]["uranium_conversion_check"]["factor_discrepancy"] < 90.0:
        errs.append("2503.15084 U/Ac 100x mismatch missing")
    if nuc["mass_renorm_and_primary_errata"]["lackenby_1804_08244_db_typo"]["diff_cm1"] != 58:
        errs.append("1804.08244 Db I level 34 typo check failed")
    if nuc["mass_renorm_and_primary_errata"]["lackenby_1902_06819_hs_mismatch"]["diff_cm1"] != 856:
        errs.append("1902.06819 Hs I mismatch check failed")
    if nuc["mass_renorm_and_primary_errata"]["ross_2611_36702_lcstats_audit"]["L_peak_max_over_min"] <= 1.3:
        errs.append("2611.36702 peak ratio invalid")
    return errs


def validate_analytic(an: dict) -> list[str]:
    errs = []
    if not an["sympy_proofs"]["all_pass"]:
        errs.append("sympy proof check failed")
    if an["sympy_proofs"]["null_vector_M_v_kappa_q0"] != [-1, 0, 1, 1]:
        errs.append("null vector corrupted")
    b2 = an["arb_certifications"]["heating_boost_degeneracy_enclosures"]["PC5338_2x"]
    k_canc = b2["kappa_ratio_to_cancel_Lpeak_at_fixed_M"]["value"]
    if abs(k_canc - 2.0 ** (2.0 / 1.3)) > 1e-6:
        errs.append("kappa cancellation value corrupted")
    if an["arb_certifications"]["precision_dps"] < 50:
        errs.append("Arb precision too low")
    # Thermalization must stay strictly in (0, 1] and f_ff >= f_beta_e at late times
    for row in an["arb_certifications"]["thermalization_grid"]:
        if not (0.0 < row["f_ff"] <= 1.0 and 0.0 < row["f_beta_e"] <= 1.0):
            errs.append("thermalization out of (0,1]")
        if row["t_d"] >= 1.0 and row["f_ff"] < row["f_beta_e"]:
            errs.append("f_ff unexpectedly below f_beta_e")
    return errs


def validate_opacity(op: dict) -> list[str]:
    errs = []
    r = op["spin_orbit_and_inversion"]["ratios"]
    if r["RfIV_over_HfIV_p_SO_ratio"] < 2.0:
        errs.append("Rf IV / Hf IV p spin-orbit ratio too low")
    if r["RfIV_7s_6d_inversion_eV"] >= -1.0:
        errs.append("Rf IV 7s-6d inversion sign/magnitude corrupted")
    if op["she_vs_5d_lowest_odd_states"][0]["redshift_ratio_E5d_over_Eshe"] < 3.0:
        errs.append("Rf I vs Hf I redshift corrupted")
    s0 = op["early_time_saha_Rf_M005_v01"][0]
    s_end = op["early_time_saha_Rf_M005_v01"][-1]
    if s0["mean_stage_charge"] <= s_end["mean_stage_charge"]:
        errs.append("early-time Saha ionization trend inverted")
    nl = op["opacity_bracket_and_mixing"]["deprince_2412_16688_nonlinearity_warning"]
    if nl["ratio_true_over_naive"] < 5.0:
        errs.append("Deprince 2024 nonlinearity ratio corrupted")
    # Revision-1 Saha honesty checks: 0.1 d / 20,000 K is 3.98 (lower bound, V+ bin > 0.9),
    # and 0.3 d / 0.5 d are dominated by Rf III.
    if s0["mean_stage_charge"] < 3.95 or s0["frac_V_plus"] < 0.90:
        errs.append("Saha 0.1 d 20,000 K V+ lower bound corrupted")
    s_0p3 = op["early_time_saha_Rf_M005_v01"][3]
    s_0p5 = op["early_time_saha_Rf_M005_v01"][4]
    if s_0p3["frac_III"] < 0.90 or s_0p5["frac_III"] < 0.95:
        errs.append("Saha 0.3-0.5 d Rf III dominance corrupted")
    if "lumped V+ bin" not in op.get("early_time_saha_note", ""):
        errs.append("Saha V+ truncation note missing")
    return errs


def validate_rt(rt: dict) -> list[str]:
    errs = []
    sc_map = {s["id"]: s for s in rt["scenarios"]}
    for s in rt["scenarios"]:
        if float(s["fisher"]["corr_matrix_min_eig"]) <= 0.0:
            errs.append(f"non-PSD correlation matrix in {s['id']}")
        if float(s["fisher"]["fd_step_rel_diff"]) > 5e-3:
            errs.append(f"FD step unconverged in {s['id']}")
        if s["fisher"]["snr_marg"] > s["fisher"]["snr_fixed"] + 1e-6:
            errs.append(f"marg SNR exceeds fixed SNR in {s['id']}")
        if not s["profile_and_bayes"]["converged"]:
            errs.append(f"profile optimizer failed in {s['id']}")
    # Control scenario A must have much higher SNR than full nuisance D2
    if sc_map["A_fixed_M_v_k_1D_bol"]["profile_and_bayes"]["profile_detection_sigma"] <= sc_map["D2_full_3D_shock_opacity_0p20mag_floor"]["profile_and_bayes"]["profile_detection_sigma"]:
        errs.append("degeneracy degradation ordering inverted")
    # Null rescaling residual must be small-to-moderate (< 0.5)
    if rt["exact_null_rescaling_check"]["max_rel_diff_L_due_to_thermalization_break"] >= 0.5:
        errs.append("null rescaling residual exploded")
    # Revision-1 sustained 2x heating-ratio plateau check across interior of 0.1-1.0 d
    hp = rt["heating_ratio_profiles"]["sustained_box"]
    rmap = dict(zip(hp["t_d"], hp["total_heating_ratio_A1"]))
    if not (1.95 <= rmap[0.2] <= 2.05 and 1.95 <= rmap[0.35] <= 2.05 and 1.95 <= rmap[0.6] <= 2.05):
        errs.append("sustained_box 2x plateau corrupted")
    # Revision-1 prior/background-heating consistency across B1..D3
    for s in rt["scenarios"]:
        if s["id"] == "A_fixed_M_v_k_1D_bol":
            continue
        pb = s["profile_and_bayes"]
        fp = s["fisher"]["free_params"]
        if "q0" not in fp or "delta" not in fp:
            errs.append(f"q0/delta missing from Fisher in {s['id']}")
        if "q0" not in pb["priors_applied"] or "delta" not in pb["priors_applied"]:
            errs.append(f"q0/delta priors missing from profile in {s['id']}")
        if abs((pb["data_chi2_at_H0_MAP"] + pb["prior_chi2_at_H0_MAP"]) - pb["delta_chi2_H1_vs_H0"]) > 0.01:
            errs.append(f"chi2 decomposition mismatch in {s['id']}")
    return errs


def main() -> None:
    nuc = load_json("nuclear_table_audit.json")
    an = load_json("analytic_identifiability.json")
    op = load_json("relativistic_she_opacity.json")
    rt = load_json("rt_fisher_bayesian.json")

    # Baseline must pass cleanly
    base_errs = validate_nuclear(nuc) + validate_analytic(an) + validate_opacity(op) + validate_rt(rt)
    assert not base_errs, f"Baseline failed validation: {base_errs}"

    tests: list[tuple[str, callable]] = []

    def t1():
        d = copy.deepcopy(nuc); d["holmbeck_2304_02125_epochs"][0]["X_HFB_sum"] = 0.001; return validate_nuclear(d)
    def t2():
        d = copy.deepcopy(nuc); d["holmbeck_2304_02125_epochs"][0]["Q_HFB_fission_fraction"] = 0.2; return validate_nuclear(d)
    def t3():
        d = copy.deepcopy(nuc); d["halflife_and_bateman_audit"]["rf275_db275_secular_equilibrium"]["t_half_eff_275Rf_hours_from_X"] = 7.1; return validate_nuclear(d)
    def t4():
        d = copy.deepcopy(nuc); d["mass_renorm_and_primary_errata"]["holmbeck_2304_02125_mass_renorm"]["qdot_1d_HFB_all_over_FRDM_all"] = 2.0; return validate_nuclear(d)
    def t5():
        d = copy.deepcopy(nuc); d["mass_renorm_and_primary_errata"]["liu_2503_15084_audit"]["uranium_conversion_check"]["factor_discrepancy"] = 1.0; return validate_nuclear(d)
    def t6():
        d = copy.deepcopy(nuc); d["mass_renorm_and_primary_errata"]["lackenby_1804_08244_db_typo"]["diff_cm1"] = 0; return validate_nuclear(d)
    def t7():
        d = copy.deepcopy(nuc); d["mass_renorm_and_primary_errata"]["lackenby_1902_06819_hs_mismatch"]["diff_cm1"] = 0; return validate_nuclear(d)
    def t8():
        d = copy.deepcopy(nuc); d["summary_checks"]["found_2503_exp_sign_error"] = False; return validate_nuclear(d)
    def t9():
        d = copy.deepcopy(an); d["sympy_proofs"]["all_pass"] = False; return validate_analytic(d)
    def t10():
        d = copy.deepcopy(an); d["sympy_proofs"]["null_vector_M_v_kappa_q0"] = [1, 0, 1, 1]; return validate_analytic(d)
    def t11():
        d = copy.deepcopy(an); d["arb_certifications"]["heating_boost_degeneracy_enclosures"]["PC5338_2x"]["kappa_ratio_to_cancel_Lpeak_at_fixed_M"]["value"] = 2.0; return validate_analytic(d)
    def t12():
        d = copy.deepcopy(an); d["arb_certifications"]["thermalization_grid"][3]["f_ff"] = 1.25; return validate_analytic(d)
    def t13():
        d = copy.deepcopy(op); d["spin_orbit_and_inversion"]["ratios"]["RfIV_over_HfIV_p_SO_ratio"] = 1.0; return validate_opacity(d)
    def t14():
        d = copy.deepcopy(op); d["spin_orbit_and_inversion"]["ratios"]["RfIV_7s_6d_inversion_eV"] = 1.5; return validate_opacity(d)
    def t15():
        d = copy.deepcopy(op); d["early_time_saha_Rf_M005_v01"][0]["mean_stage_charge"] = 0.2; return validate_opacity(d)
    def t16():
        d = copy.deepcopy(rt); d["scenarios"][1]["fisher"]["corr_matrix_min_eig"] = -1e-4; return validate_rt(d)
    def t17():
        d = copy.deepcopy(rt); d["scenarios"][3]["fisher"]["snr_marg"] = 999.0; return validate_rt(d)
    def t18():
        d = copy.deepcopy(rt); d["exact_null_rescaling_check"]["max_rel_diff_L_due_to_thermalization_break"] = 0.9; return validate_rt(d)
    def t19():
        d = copy.deepcopy(op); d["early_time_saha_Rf_M005_v01"][0]["mean_stage_charge"] = 3.298; return validate_opacity(d)
    def t20():
        d = copy.deepcopy(rt); d["heating_ratio_profiles"]["sustained_box"]["total_heating_ratio_A1"][3] = 2.28; return validate_rt(d)
    def t21():
        d = copy.deepcopy(rt); d["scenarios"][7]["profile_and_bayes"]["priors_applied"].pop("q0"); return validate_rt(d)

    names = [
        "corrupt_X_HFB_7p5h", "corrupt_fission_fraction", "mask_275Rf_hl_anomaly",
        "corrupt_mass_renorm_ratio", "mask_2503_100x_U_typo", "mask_1804_Db_typo",
        "mask_1902_Hs_mismatch", "mask_2503_exp_sign", "fail_sympy_proof",
        "flip_null_vector_sign", "corrupt_kappa_cancel", "unphysical_therm_gt_1",
        "mask_RfIV_SO_enhancement", "invert_RfIV_7s_6d_order", "invert_Saha_trend",
        "non_PSD_fisher_corr", "snr_marg_gt_fixed", "explode_null_rescaling",
        "stale_saha_3p298_mean_charge", "corrupt_sustained_2x_plateau", "drop_q0_prior_in_profile",
    ]
    funcs = [t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, t17, t18, t19, t20, t21]
    results = []
    rejected = 0
    for nm, fn in zip(names, funcs):
        errs = fn()
        ok = len(errs) > 0
        if ok:
            rejected += 1
        results.append({"test": nm, "rejected": ok, "reason": errs[0] if errs else "MISSED"})

    payload = {
        "schema": "pc-5338-tamper-results/1",
        "baseline_pass": True,
        "total_tests": len(results),
        "rejected": rejected,
        "results": results,
    }
    (DATA / "tamper_results.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(results)}")
    assert rejected == len(results), f"Some tamper tests missed: {results}"


if __name__ == "__main__":
    main()
