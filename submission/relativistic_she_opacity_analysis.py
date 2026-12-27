#!/usr/bin/env python3
"""
Relativistic atomic-structure and LTE Saha ionization analysis for transactinide
elements (Z = 104-109: Rf, Db, Sg, Bh, Hs, Mt) versus 5d homologues (Hf-Ir)
and comparison notes versus the 3d proxy (Z=21-28, not directly tabulated here)
used in Holmbeck et al. (2023, arXiv:2304.02125).

All energy levels and ionization potentials are transcribed verbatim from:
  - 2109.13716 (Allehabi, Dzuba & Flambaum 2021; Tables I-II, line 510)
  - 1804.08244 (Lackenby, Dzuba & Flambaum 2018; Table II)
  - 1902.06819 (Lackenby, Dzuba & Flambaum 2019; Tables I-II & text)
  - 2412.16688 (Deprince et al. 2024; Ca-Lr HFR opacity summary)
  - 2304.05810 (Banerjee et al. 2023; early-time t < 1 d ionization states up to XI for Z <= 88)
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from flint import arb, ctx

ctx.dps = 80

CM1_TO_EV = arb("1.2398419843320026e-4")
CM1_TO_NM = lambda e_cm1: arb("1e7") / arb(str(e_cm1))
K_B_EV = 8.617333262e-5
H_CGS = 6.62607015e-27
M_E_G = 9.1093837015e-28
K_B_CGS = 1.380649e-16
M_U_G = 1.66053906660e-24
M_SUN_G = 1.98847e33
C_CM_S = 2.99792458e10
EV_TO_ERG = 1.602176634e-12

# Verbatim lowest odd-parity energies (cm^-1) and comparison with 5d homologues
SHE_VS_5D = [
    {
        "Z_she": 104, "el_she": "Rf I", "E_odd1_she_cm1": 2737, "config_she": "7s^2 7p 6d 3F^o_2",
        "Z_5d": 72, "el_5d": "Hf I", "E_odd1_5d_cm1": 10508.88, "config_5d": "5d 6s^2 6p 1D^o_2",
        "source": "2109.13716 Tables I-II",
    },
    {
        "Z_she": 104, "el_she": "Rf II", "E_odd1_she_cm1": 19050, "config_she": "7s^2 7p 2P^o_{1/2}",
        "Z_5d": 72, "el_5d": "Hf II", "E_odd1_5d_cm1": 28068.79, "config_5d": "5d 6s 6p 4F^o_{3/2}",
        "source": "2109.13716 Tables I-II",
    },
    {
        "Z_she": 104, "el_she": "Rf IV", "E_odd1_she_cm1": 50770, "config_she": "5f^14 7p 2P^o_{1/2}",
        "Z_5d": 72, "el_5d": "Hf IV", "E_odd1_5d_cm1": 67039, "config_5d": "4f^14 6p 2P^o_{1/2}",
        "source": "2109.13716 Tables I-II",
    },
    {
        "Z_she": 105, "el_she": "Db I", "E_odd1_she_cm1": 6591, "config_she": "6d^2 7s^2 7p 2F^o_{5/2}",
        "Z_5d": 73, "el_5d": "Ta I", "E_odd1_5d_cm1": 17385, "config_5d": "5d^3 6s 6p 6G^o_{3/2}",
        "source": "1804.08244 Tables I-II",
    },
    {
        "Z_she": 106, "el_she": "Sg I", "E_odd1_she_cm1": 14717, "config_she": "6d^3 7s^2 7p 1_2^o",
        "Z_5d": 74, "el_5d": "W I", "E_odd1_5d_cm1": None, "config_5d": "6s->6p dominated (text)",
        "source": "1902.06819 Table I",
    },
    {
        "Z_she": 107, "el_she": "Bh I", "E_odd1_she_cm1": 12792, "config_she": "6d^4 7s^2 7p 2S^o_{1/2}",
        "Z_5d": 75, "el_5d": "Re I", "E_odd1_5d_cm1": 18950, "config_5d": "5d->6p (NIST, line 344)",
        "source": "1902.06819 Table I & line 344",
    },
    {
        "Z_she": 108, "el_she": "Hs I", "E_odd1_she_cm1": 13093, "config_she": "6d^5 7s^2 7p 1_2^o",
        "Z_5d": 76, "el_5d": "Os I", "E_odd1_5d_cm1": 22615.69, "config_5d": "5d->6p (NIST, line 352)",
        "source": "1902.06819 Table II & line 352",
    },
    {
        "Z_she": 109, "el_she": "Mt I", "E_odd1_she_cm1": 21879, "config_she": "6d^6 7s^2 7p 1_{7/2}^o",
        "Z_5d": 77, "el_5d": "Ir I", "E_odd1_5d_cm1": None, "config_5d": "5d->6p/6s->6p",
        "source": "1902.06819 Table II",
    },
]

# Verbatim fine-structure spin-orbit splittings (cm^-1) from 2109.13716 Tables I-II
SO_SPLITTINGS = {
    "RfII_6d_2D": 7026,
    "HfII_5d_2D": 3050.88,
    "RfII_7p_2P": 33621 - 19050,
    "RfIV_6d_2D": 13559 - 3892,
    "HfIV_5d_2D": 4692,
    "RfIV_7p_2P": 75719 - 50770,
    "HfIV_6p_2P": 76614 - 67039,
    "RfIV_7s_minus_6d32_cm1": -3892,   # Ground-state inversion: 7s_1/2 below 6d_3/2!
    "HfIV_6s_minus_5d32_cm1": 18380,   # Normal ordering: 5d_3/2 below 6s_1/2!
}

# Verbatim ionization potentials for Rf/Db from 2109.13716 line 510 & 1804.08244 line 245
# Rf I ~ 6.01 eV (Johnson/Dzuba standard; only Rf III & IV verbatim in 2109.13716 line 510)
# Using verbatim 2109.13716: Rf III IP = 192367 cm^-1 (23.85 eV), Rf IV IP = 257396 cm^-1 (31.91 eV)
# and 1804.08244: Db I IP = 56733 cm^-1 (7.034 eV)
# For Rf I/II we explicitly flag standard literature/analog values (6.0 eV, 14.4 eV) solely for
# illustrative Saha stage estimation at T=3000-25000 K.
RF_IPS_EV = [
    (6.0, "estimate_non_verbatim_RfI"),
    (14.4, "estimate_non_verbatim_RfII"),
    (float(arb("192367") * CM1_TO_EV), "verbatim_2109_13716_RfIII_CI+SD"),
    (float(arb("257396") * CM1_TO_EV), "verbatim_2109_13716_RfIV_CI+SD"),
]


def saha_stages(T_K: float, rho_g_cm3: float, mean_A: float = 130.0) -> dict:
    """Solve LTE Saha balance for Rf using explicit stages I-IV and a single lumped V+ bin (charge weight 4).

    Because all stages >= V are lumped into frac_V_plus with weight 4, mean_stage_charge
    is a lower bound whenever frac_V_plus is appreciably nonzero; this calculation cannot
    resolve how V+ distributes among stages V, VI, ..., XI without higher Rf ionization potentials.
    """
    # Bulk electron density approximation: n_e ~ <Z_ion> * rho / (mean_A * m_u)
    n_ion_tot = rho_g_cm3 / (mean_A * M_U_G)
    lam_db = H_CGS / math.sqrt(2.0 * math.pi * M_E_G * K_B_CGS * T_K)
    pref = 2.0 / (lam_db ** 3)
    # Approximate partition-function ratios ~ 1 (order-of-magnitude stage check;
    # full U_i(T) requires complete excited-state spectrum missing for Z>=104).
    ips = [x[0] for x in RF_IPS_EV]
    # Fixed-point iteration for mean charge <q>
    q_mean = 1.0
    fracs = [1.0, 0.0, 0.0, 0.0, 0.0]
    for _ in range(40):
        n_e = max(q_mean, 1e-6) * n_ion_tot
        ratios = [1.0]
        for chi in ips:
            r = (pref / n_e) * math.exp(-chi / (K_B_EV * T_K))
            ratios.append(ratios[-1] * min(r, 1e30))
        s = sum(ratios)
        fracs = [x / s for x in ratios]
        q_new = sum(i * f for i, f in enumerate(fracs))
        if abs(q_new - q_mean) < 1e-9:
            q_mean = q_new
            break
        q_mean = 0.5 * (q_mean + q_new)
    return {
        "T_K": T_K,
        "rho_g_cm3": float(f"{rho_g_cm3:.3e}"),
        "mean_stage_charge": round(q_mean, 3),
        "frac_I": round(fracs[0], 4),
        "frac_II": round(fracs[1], 4),
        "frac_III": round(fracs[2], 4),
        "frac_IV": round(fracs[3], 4),
        "frac_V_plus": round(fracs[4], 4),
    }


def opacity_bracket_analysis() -> dict:
    # Weighted linear-proxy vs nonlinear Sobolev warning (2412.16688 line 315)
    # Baseline ejecta mixture: red lanthanide/actinide (kappa_base = 10 cm^2/g)
    # and blue wind (kappa_blue = 0.5 cm^2/g).
    # HFB at 7.5 h from 2304.02125 line 148: X_lan = 0.10, X_act = 0.18, X_SHE = 0.030
    # Diluted GRMHD ensemble estimate: X_SHE ~ 1e-3 (2611.36702: HFB31 ~ 1e-4, HFB27 ~ 30x higher)
    rows = []
    for scenario, x_she, k_base in [
        ("HFB_single_traj_7p5h_2304", 0.030, 10.0),
        ("HFB27_GRMHD_ensemble_2611", 0.003, 5.0),
        ("HFB31_GRMHD_ensemble_2611", 0.0001, 5.0),
    ]:
        for proxy_name, k_she in [
            ("3d_proxy_2304_02125", 0.5),
            ("heavy_5d_Deprince2024", 3.0),
            ("mod_rel_6d_bracket", 10.0),
            ("actinide_like_upper", 30.0),
        ]:
            # Additive line-binned bound (upper bound on SHE contribution if non-overlapping lines)
            k_eff_add = (1.0 - x_she) * k_base + x_she * k_she
            rows.append({
                "scenario": scenario,
                "X_SHE": x_she,
                "proxy": proxy_name,
                "kappa_SHE_cm2_g": k_she,
                "kappa_base_cm2_g": k_base,
                "kappa_eff_linear_cm2_g": round(k_eff_add, 4),
                "delta_kappa_over_base_pct": round(100.0 * (k_eff_add / k_base - 1.0), 3),
                "delta_td_pct": round(100.0 * (math.sqrt(k_eff_add / k_base) - 1.0), 3),
            })
    return {
        "linear_mixing_bracket": rows,
        "deprince_2412_16688_nonlinearity_warning": {
            "full_ejecta_true_HFR_Planck_cm2_g": 1.13,
            "full_ejecta_mass_weighted_single_el_cm2_g": 0.11,
            "ratio_true_over_naive": round(1.13 / 0.11, 2),
            "dyn_ejecta_HFR_cm2_g": 5.42,
            "dyn_ejecta_Just22a_param_cm2_g": 2.87,
            "ratio_dyn_HFR_over_param": round(5.42 / 2.87, 3),
            "note": "In Sobolev expansion opacity (1 - exp(-tau_l)), summing single-element Planck means underestimates mixture opacity by ~10.3x; line-binned opacities are linear in n_l but ignore overlapping saturation.",
        },
        "physical_conclusion": (
            "Even at X_SHE = 0.030 (optimistic single trajectory), changing kappa_SHE across the full "
            "0.5-30 cm^2/g bracket moves linear-mixed kappa_eff only from 9.72 to 10.60 cm^2/g (+9.1%) "
            "in a lanthanide/actinide-saturated baseline (kappa_base = 10 cm^2/g), because the lanthanides "
            "(X=0.10) and actinides (X=0.18) dominate opacity. HOWEVER, if mass is redistributed "
            "OUT of lanthanides/actinides into a low-opacity proxy (as in 2304.02125 Fig. 4 renormalization "
            "with kappa_proxy = 0.5 cm^2/g), that proxy lowers kappa_eff strongly; confirming whether the "
            "specific 3d elements (Z=21-28) underestimate Z>=104 opacity requires a direct Z=21-28 "
            "level/opacity comparison not performed here."
        ),
    }


def main() -> None:
    # Build detailed Rf vs Hf / Db / Sg-Mt comparison table with exact wavelengths (nm)
    comp = []
    for row in SHE_VS_5D:
        e_she = arb(str(row["E_odd1_she_cm1"]))
        lam_she_nm = float(CM1_TO_NM(e_she).str(6, radius=False))
        e_she_ev = float((e_she * CM1_TO_EV).str(6, radius=False))
        entry = {
            **row,
            "E_odd1_she_eV": e_she_ev,
            "lambda_odd1_she_nm": lam_she_nm,
        }
        if row["E_odd1_5d_cm1"] is not None:
            e_5d = arb(str(row["E_odd1_5d_cm1"]))
            entry["E_odd1_5d_eV"] = float((e_5d * CM1_TO_EV).str(6, radius=False))
            entry["lambda_odd1_5d_nm"] = float(CM1_TO_NM(e_5d).str(6, radius=False))
            entry["redshift_ratio_E5d_over_Eshe"] = float((e_5d / e_she).str(6, radius=False))
        comp.append(entry)

    so_ratios = {
        "RfII_over_HfII_d_SO_ratio": round(SO_SPLITTINGS["RfII_6d_2D"] / SO_SPLITTINGS["HfII_5d_2D"], 4),
        "RfIV_over_HfIV_d_SO_ratio": round(SO_SPLITTINGS["RfIV_6d_2D"] / SO_SPLITTINGS["HfIV_5d_2D"], 4),
        "RfIV_over_HfIV_p_SO_ratio": round(SO_SPLITTINGS["RfIV_7p_2P"] / SO_SPLITTINGS["HfIV_6p_2P"], 4),
        "RfIV_7p_SO_eV": round(SO_SPLITTINGS["RfIV_7p_2P"] * float(CM1_TO_EV), 4),
        "HfIV_6p_SO_eV": round(SO_SPLITTINGS["HfIV_6p_2P"] * float(CM1_TO_EV), 4),
        "RfIV_7s_6d_inversion_cm1": SO_SPLITTINGS["RfIV_7s_minus_6d32_cm1"] - SO_SPLITTINGS["HfIV_6s_minus_5d32_cm1"],
        "RfIV_7s_6d_inversion_eV": round(
            (SO_SPLITTINGS["RfIV_7s_minus_6d32_cm1"] - SO_SPLITTINGS["HfIV_6s_minus_5d32_cm1"]) * float(CM1_TO_EV), 4
        ),
    }

    # Saha balance along typical early-time photospheric trajectory (M=0.005 M_sun, v=0.1c)
    saha_rows = []
    for t_d, T_K in [(0.1, 20000.0), (0.1, 15000.0), (0.2, 12000.0), (0.3, 10000.0), (0.5, 7500.0), (1.0, 5000.0)]:
        rho = 3.0 * (0.005 * M_SUN_G) / (4.0 * math.pi * (0.1 * C_CM_S * t_d * 86400.0) ** 3)
        row = saha_stages(T_K, rho)
        row["t_d"] = t_d
        saha_rows.append(row)

    # Also test exact verbatim IP values from 2109.13716
    rf3_ip_ev = float((arb("192367") * CM1_TO_EV).str(8, radius=False))
    rf4_ip_ev = float((arb("257396") * CM1_TO_EV).str(8, radius=False))
    db1_ip_ev = float((arb("56733") * CM1_TO_EV).str(8, radius=False))

    payload = {
        "schema": "pc-5338-relativistic-she-opacity/1",
        "she_vs_5d_lowest_odd_states": comp,
        "spin_orbit_and_inversion": {
            "splittings_cm1": SO_SPLITTINGS,
            "ratios": so_ratios,
        },
        "verbatim_ips_eV": {
            "Rf_III_2109_13716_CI+SD": rf3_ip_ev,
            "Rf_IV_2109_13716_CI+SD": rf4_ip_ev,
            "Db_I_1804_08244_CIPT": db1_ip_ev,
        },
        "early_time_saha_Rf_M005_v01": saha_rows,
        "early_time_saha_note": (
            "Illustrative 5-bin LTE Saha balance (explicit I-IV plus a single lumped V+ bin of charge weight 4; "
            "verbatim Rf III/IV IPs from 2109.13716 and non-verbatim Rf I/II estimates 6.0 and 14.4 eV). "
            "Rf III dominates at 0.3 d (10,000 K: 91.4%) and 0.5 d (7,500 K: 98.5%); Rf IV dominates at "
            "0.2 d (12,000 K: 73.8%) and 0.1 d (15,000 K: 90.1%); at (0.1 d, 20,000 K), 98.0% lies in the "
            "lumped V+ bin, so mean_stage_charge = 3.98 is a lower bound and cannot resolve stages above V "
            "(e.g., up to XI) without higher Rf ionization potentials."
        ),
        "opacity_bracket_and_mixing": opacity_bracket_analysis(),
    }

    out_path = Path(__file__).resolve().parent.parent / "data" / "relativistic_she_opacity.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print("RELATIVISTIC_OPACITY_SUMMARY:", json.dumps({
        "RfI_vs_HfI_redshift": comp[0]["redshift_ratio_E5d_over_Eshe"],
        "RfII_vs_HfII_redshift": comp[1]["redshift_ratio_E5d_over_Eshe"],
        "RfIV_d_SO_ratio": so_ratios["RfIV_over_HfIV_d_SO_ratio"],
        "RfIV_p_SO_ratio": so_ratios["RfIV_over_HfIV_p_SO_ratio"],
        "RfIV_7s_6d_inversion_eV": so_ratios["RfIV_7s_6d_inversion_eV"],
        "Rf_mean_charge_0p1d_15000K": saha_rows[1]["mean_stage_charge"],
        "Rf_mean_charge_1p0d_5000K": saha_rows[-1]["mean_stage_charge"],
        "deprince_ratio_true_over_naive": payload["opacity_bracket_and_mixing"]["deprince_2412_16688_nonlinearity_warning"]["ratio_true_over_naive"],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
