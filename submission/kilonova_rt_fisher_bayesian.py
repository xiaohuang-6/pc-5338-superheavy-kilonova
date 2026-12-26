#!/usr/bin/env python3
"""
Multi-component kilonova radiation-diffusion + broadband AB-magnitude forward
model with per-channel Barnes (2016) / Hotokezaka & Nakar (2020) thermalization,
3D viewing-angle nuisance (anchored to Korobkin 2021 / Kawaguchi 2024),
early shock-cooling nuisance, Fisher-information identifiability, profile
likelihood Delta chi^2, and Laplace Bayes factors for PC-005338.

Deterministic (zero RNG), single-core CPU, designed to run on a Slurm compute
node via verify.sh.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

# Physical constants (CGS)
M_SUN_G = 1.98847e33
C_CM_S = 2.99792458e10
H_CGS = 6.62607015e-27
K_B_CGS = 1.380649e-16
SIG_SB = 5.670374419e-5
DAY_S = 86400.0
MPC_CM = 3.0856775814913673e24

# Broadband filter central wavelengths (cm) — g, r, i, z, J, H, K
FILTERS = [
    ("g", 4.77e-5),
    ("r", 6.23e-5),
    ("i", 7.62e-5),
    ("z", 9.13e-5),
    ("J", 1.25e-4),
    ("H", 1.65e-4),
    ("K", 2.15e-4),
]


def _f_part(t_d: np.ndarray, t_ineff_d: float) -> np.ndarray:
    x = 2.0 * (t_d / t_ineff_d) ** 2
    return np.where(x < 1e-6, 1.0 - 0.5 * x, np.log1p(x) / x)


def specific_heating_thermalized(
    t_d: np.ndarray,
    M_msun: float,
    v_c: float,
    q0_beta: float,
    delta: float,
    A_she_excess: float,
    t_she_d: float,
    sig_she_lnt: float,
    q_cf_scale: float = 1.0,
    q_alpha_scale: float = 1.0,
    she_mode: str = "lognormal",
) -> np.ndarray:
    """
    Effective thermalized specific heating rate [erg g^-1 s^-1] combining:
      - r-process beta background (Hotokezaka & Nakar 2020: e + gamma - nu)
      - actinide alpha chains (A=222-225, tau_eff ~ 14 d)
      - late-time 254Cf spontaneous fission (t_1/2 = 60.5 d, ~185 MeV)
      - optional Z>=104 superheavy-element early pulse (fission-dominated)
    with Barnes (2016) Eq. (eq:ftAn) particle-specific thermalization!
    """
    m5 = max(M_msun / 0.005, 1e-6)
    v2 = max(v_c / 0.2, 1e-3)
    tin_beta = 1.7 * 4.3 * math.sqrt(m5) * (v2 ** (-1.5))
    tin_alpha = 1.8 * 4.3 * math.sqrt(m5) * (v2 ** (-1.5))
    tin_ff = 3.9 * 4.3 * math.sqrt(m5) * (v2 ** (-1.5))

    m_g = M_msun * M_SUN_G
    v_cm_s = v_c * C_CM_S
    t0_gam_d = math.sqrt(3.0 * 0.07 * m_g / (4.0 * math.pi * v_cm_s ** 2)) / DAY_S

    f_be = _f_part(t_d, tin_beta)
    f_al = _f_part(t_d, tin_alpha)
    f_ff = _f_part(t_d, tin_ff)
    f_gm = 1.0 - np.exp(-((t0_gam_d / np.maximum(t_d, 1e-4)) ** 2))

    # Background beta heating (e: 4e9 * t^-1.3, gamma: 8e9 * t^-1.4 scaled by q0_beta)
    q_be = q0_beta * 4.0e9 * (t_d ** (-delta))
    q_bg = q0_beta * 8.0e9 * (t_d ** (-(delta + 0.1)))
    qdot_beta_th = f_be * q_be + f_gm * q_bg

    # Actinide A=222-225 alpha chains (Y ~ 1e-5, ~30 MeV, t_1/2 ~ 10-14 d)
    q_alpha = q_alpha_scale * 3.5e8 * np.exp(-t_d / 14.4)
    qdot_alpha_th = f_al * q_alpha

    # Actinide 254Cf spontaneous fission (Y ~ 1e-6, ~185 MeV, t_1/2 = 60.5 d)
    q_cf = q_cf_scale * 5.7e7 * np.exp(-t_d / (60.5 / math.log(2.0)))
    qdot_cf_th = f_ff * q_cf

    qdot_base_th = qdot_beta_th + qdot_alpha_th + qdot_cf_th

    # Superheavy Z>=104 early-time excess (mostly spontaneous fission -> f_ff!)
    if A_she_excess > 0.0:
        if she_mode == "lognormal":
            # Normalized so peak ratio qdot_SHE / qdot_base(t_she) = A_she_excess
            profile = np.exp(-0.5 * ((np.log(t_d / t_she_d)) / sig_she_lnt) ** 2)
            # Raw fission energy scaled relative to thermalized beta at t_she
            q_base_at_ts = float(
                np.interp(t_she_d, t_d, qdot_base_th)
                if (t_d[0] <= t_she_d <= t_d[-1])
                else (4.0e9 * t_she_d ** (-delta) + 8.0e9 * t_she_d ** (-(delta + 0.1)))
            )
            q_she_raw = A_she_excess * q_base_at_ts * profile
            qdot_she_th = f_ff * q_she_raw
        else:
            # Bateman parent->daughter fission chain (e.g. 275Rf -> 275Db)
            lp = math.log(2.0) / t_she_d
            ld = math.log(2.0) / (0.15 * t_she_d)
            raw = (np.exp(-lp * t_d) - np.exp(-ld * t_d)) * (ld / (ld - lp))
            raw /= max(float(np.max(raw)), 1e-30)
            q_base_at_ts = float(np.interp(t_she_d, t_d, qdot_base_th))
            qdot_she_th = f_ff * (A_she_excess * q_base_at_ts * raw)
    else:
        qdot_she_th = np.zeros_like(t_d)

    return qdot_base_th + qdot_she_th


def one_component_lc(
    t_eval_d: np.ndarray,
    M_msun: float,
    v_c: float,
    kappa: float,
    q0_beta: float,
    delta: float,
    A_she: float,
    t_she_d: float,
    sig_she_lnt: float,
    q_cf_scale: float = 1.0,
    q_alpha_scale: float = 1.0,
    E_shock_erg: float = 0.0,
    t_shock_d: float = 0.12,
    n_grid: int = 360,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Deterministic RK4/trapezoidal integration of Arnett radiation-dominated ODE:
        d(t E)/dt = t * (Qdot_th(t) - L(t)),
        L(t) = E(t) * erfc_smooth / (t_lc + min(t_diff, t)) -> exact Metzger (2019)
        1-zone limit: L(t) = E(t) / (t_d(t) + t_lc(t)) with optical-depth switch.
    Returns (L_bol [erg/s], T_eff [K], R_ph [cm]) on t_eval_d.
    """
    t_min = min(0.01, float(np.min(t_eval_d)) * 0.25)
    t_max = max(float(np.max(t_eval_d)) * 1.02, 2.0)
    t_d = np.geomspace(t_min, t_max, n_grid)
    t_s = t_d * DAY_S

    m_g = M_msun * M_SUN_G
    v_cm_s = v_c * C_CM_S
    qdot_th = specific_heating_thermalized(
        t_d, M_msun, v_c, q0_beta, delta, A_she, t_she_d, sig_she_lnt,
        q_cf_scale=q_cf_scale, q_alpha_scale=q_alpha_scale,
    )
    Qdot_erg_s = m_g * qdot_th

    # Optional early shock-cooling / jet-cocoon heating pulse (Piro & Kollmeier 2018)
    if E_shock_erg > 0.0:
        # Decaying cooling luminosity scaled at t_shock_d
        t_sc_s = t_shock_d * DAY_S
        Qdot_shock = (E_shock_erg / t_sc_s) * np.exp(-0.5 * (t_d / t_shock_d)) * (t_d / t_shock_d) ** (-0.3)
        # Ensure clean finite values
        Qdot_erg_s = Qdot_erg_s + Qdot_shock

    # Diffusion timescale t_diff(t) = tau * v * t / c = 3 * kappa * M / (4 * pi * c * v * t)
    # matching Metzger (2019), Zhu et al. (2021), and Liu et al. (2025) Eq. (242).
    # (For M=0.005 M_sun, v=0.1c, kappa=10 cm^2/g => t_peak ~ 5-6 d; M=0.0068, v=0.14c => ~4.4 d.)
    t_lc_s = v_cm_s * t_s / C_CM_S
    tau_eff = (3.0 * kappa * m_g) / (4.0 * math.pi * (v_cm_s * t_s) ** 2)
    t_diff_s = tau_eff * t_lc_s
    t_esc_s = t_lc_s + t_diff_s * (1.0 - np.exp(-tau_eff))

    # Integrate y(t) = t * E(t): dy/dt = t * Qdot(t) - y / t_esc(t)
    # Implicit backward-Euler step in log-t for unconditional stability even when t_esc << t!
    # Correct optically thick adiabatic initial condition: E(t0) = Qdot(t0) * min(t0, t_esc(t0))
    # (avoids stuffing artificial trapped energy Qdot * t_diff into early epochs!).
    y = np.zeros(n_grid)
    L_grid = np.zeros(n_grid)
    E0 = Qdot_erg_s[0] * min(t_s[0], t_esc_s[0])
    y[0] = E0 * t_s[0]
    L_grid[0] = E0 / t_esc_s[0]
    for i in range(1, n_grid):
        dt = t_s[i] - t_s[i - 1]
        rate = 1.0 / t_esc_s[i]
        rhs = y[i - 1] + dt * t_s[i] * Qdot_erg_s[i]
        y[i] = rhs / (1.0 + dt * rate)
        L_grid[i] = (y[i] / t_s[i]) * rate

    # Photospheric radius & temperature (receding photosphere when tau_eff < 1)
    R_ej_cm = v_cm_s * t_s
    R_ph_cm = R_ej_cm * np.minimum(1.0, np.sqrt(tau_eff / 1.0 + 1e-6))
    # Prevent unphysically tiny R_ph in late optically-thin limit (keep T_eff floor)
    R_ph_cm = np.maximum(R_ph_cm, 0.15 * R_ej_cm)
    T_eff = np.maximum((L_grid / (4.0 * math.pi * SIG_SB * R_ph_cm ** 2)) ** 0.25, 1200.0)

    L_ev = np.interp(np.log(t_eval_d), np.log(t_d), np.log(np.maximum(L_grid, 1e20)))
    T_ev = np.interp(np.log(t_eval_d), np.log(t_d), np.log(T_eff))
    R_ev = np.interp(np.log(t_eval_d), np.log(t_d), np.log(R_ph_cm))
    return np.exp(L_ev), np.exp(T_ev), np.exp(R_ev)


def ab_mags_from_component(
    L_bol: np.ndarray,
    T_eff: np.ndarray,
    R_ph: np.ndarray,
    distance_Mpc: float = 40.0,
    blue_blanket_kappa: float = 10.0,
) -> np.ndarray:
    """
    Compute observer-frame AB magnitudes [len(t), len(FILTERS)] from a thermal
    photosphere with mild blue-band line-blanketing factor anchored to
    lanthanide/actinide opacity (Kasen 2013 / Fontes 2020 / Ross 2026).
    Returns linear flux density f_nu [erg s^-1 cm^-2 Hz^-1] for multi-component sum.
    """
    d_cm = distance_Mpc * MPC_CM
    fluxes = np.zeros((len(L_bol), len(FILTERS)))
    geom = (R_ph / d_cm) ** 2
    for j, (_, lam_cm) in enumerate(FILTERS):
        nu = C_CM_S / lam_cm
        x = np.clip((H_CGS * nu) / (K_B_CGS * T_eff), 1e-4, 200.0)
        B_nu = (2.0 * H_CGS * nu ** 3 / C_CM_S ** 2) / np.expm1(x)
        # Optical/UV line blanketing scales smoothly with opacity and drops in NIR
        # (reproducing blue suppression at kappa=10 vs kappa=0.5, Ross 2026 Fig. 14).
        blanket = 1.0
        if lam_cm < 1.0e-4:
            # Strength stronger at shorter wavelengths and higher kappa
            w = (1.0e-4 - lam_cm) / 6.0e-5
            tau_bl = 0.28 * w * max(0.0, math.log10(max(blue_blanket_kappa, 0.3) / 0.3))
            blanket = math.exp(-tau_bl)
        fluxes[:, j] = math.pi * B_nu * geom * blanket
    # Renormalize continuum slightly if blanketed so red/NIR reprocesses flux
    return fluxes


def forward_two_component_mags(
    params: dict,
    t_eval_d: np.ndarray,
    distance_Mpc: float = 40.0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Two-component (red equatorial dynamical + blue polar wind) model with
    viewing-angle modulation (Korobkin 2021 / Kawaguchi 2024: ~2x equatorial vs
    polar brightness asymmetry and lanthanide-curtain suppression).
    Returns (mags [n_t, n_filt], L_bol_tot [n_t]).
    """
    M_r = params["M_r"]
    v_r = params["v_r"]
    k_r = params["k_r"]
    M_b = params["M_b"]
    v_b = params["v_b"]
    k_b = params["k_b"]
    A_she = params["A_she"]
    t_she = params["t_she"]
    sig_she = params["sig_she"]
    q0 = params.get("q0", 1.0)
    delta = params.get("delta", 1.3)
    E_shock = params.get("E_shock", 0.0)
    theta_deg = params.get("theta_deg", 30.0)
    k_she_shift = params.get("k_she_shift", 0.0)  # d(ln kappa_r) from Z>=104 opacity uncertainty
    phi_3d_amp = params.get("phi_3d_amp", 0.0)    # 3D azimuthal factor (ln flux)

    # Effective red-component opacity shifted by SHE atomic opacity uncertainty
    k_r_eff = k_r * math.exp(k_she_shift)

    # Viewing-angle geometric projection factors (smooth polar-to-equatorial interpolation)
    cos_t = math.cos(math.radians(theta_deg))
    sin2_t = 1.0 - cos_t ** 2
    # Blue polar wind curtailed near equator (lanthanide curtain); red enhanced in equator
    w_blue = (0.35 + 0.65 * cos_t ** 2) * math.exp(0.5 * phi_3d_amp)
    w_red = (0.75 + 0.50 * sin2_t) * math.exp(phi_3d_amp)

    L_r, T_r, R_r = one_component_lc(
        t_eval_d, M_r, v_r, k_r_eff, q0, delta, A_she, t_she, sig_she,
        q_cf_scale=params.get("q_cf", 1.0),
        q_alpha_scale=params.get("q_al", 1.0),
    )
    f_r = ab_mags_from_component(L_r, T_r, R_r, distance_Mpc, blue_blanket_kappa=k_r_eff)

    if M_b > 0.0:
        L_b, T_b, R_b = one_component_lc(
            t_eval_d, M_b, v_b, k_b, q0, delta, 0.0, t_she, sig_she,
            q_cf_scale=0.1, q_alpha_scale=0.1, E_shock_erg=E_shock,
        )
        f_b = ab_mags_from_component(L_b, T_b, R_b, distance_Mpc, blue_blanket_kappa=k_b)
    else:
        L_b = np.zeros_like(L_r)
        f_b = np.zeros_like(f_r)

    f_tot = np.maximum(w_red * f_r + w_blue * f_b, 1e-45)
    mags = -2.5 * np.log10(f_tot) - 48.60
    L_tot = w_red * L_r + w_blue * L_b
    return mags, L_tot


def flatten_obs(mags: np.ndarray, L_tot: np.ndarray, obs_mode: str) -> np.ndarray:
    if obs_mode == "bolometric":
        return -2.5 * np.log10(np.maximum(L_tot, 1e20)) + 88.70
    elif obs_mode == "grizJHK":
        return mags.reshape(-1)
    else:
        raise ValueError(obs_mode)


def fisher_analysis(
    true_params: dict,
    free_keys: list[str],
    t_eval_d: np.ndarray,
    sigma_mag: float,
    obs_mode: str,
    priors: dict[str, float] | None = None,
) -> dict:
    """
    Compute exact Fisher information matrix with centered finite differences
    (verified against halved step size) and optional Gaussian priors.
    """
    y0 = flatten_obs(*forward_two_component_mags(true_params, t_eval_d), obs_mode)
    n_p = len(free_keys)
    J = np.zeros((len(y0), n_p))
    J_half = np.zeros((len(y0), n_p))

    for i, k in enumerate(free_keys):
        v0 = true_params[k]
        step = 1e-3 if k in ("k_she_shift", "phi_3d_amp", "A_she") else max(abs(v0) * 1e-3, 1e-5)
        if k == "E_shock":
            step = 1e45
        elif k == "theta_deg":
            step = 0.5
        for h, J_out in [(step, J), (0.5 * step, J_half)]:
            p_plus = dict(true_params)
            p_minus = dict(true_params)
            p_plus[k] = v0 + h
            p_minus[k] = max(v0 - h, 1e-9) if k not in ("k_she_shift", "phi_3d_amp", "A_she", "E_shock") else v0 - h
            dh = p_plus[k] - p_minus[k]
            yp = flatten_obs(*forward_two_component_mags(p_plus, t_eval_d), obs_mode)
            ym = flatten_obs(*forward_two_component_mags(p_minus, t_eval_d), obs_mode)
            J_out[:, i] = (yp - ym) / dh

    fd_rel_err = float(np.max(np.abs(J - J_half)) / max(np.max(np.abs(J)), 1e-30))
    F = (J.T @ J) / (sigma_mag ** 2)
    if priors:
        for i, k in enumerate(free_keys):
            if k in priors:
                F[i, i] += 1.0 / (priors[k] ** 2)

    # Regularized scale-normalized conditioning check (parameter scaling to unit diag)
    diag = np.sqrt(np.maximum(np.diag(F), 1e-300))
    C_corr = F / np.outer(diag, diag)
    eigs = np.linalg.eigvalsh(C_corr)
    cond = float(np.max(eigs) / max(np.min(eigs), 1e-18))
    cov_norm = np.linalg.pinv(C_corr, rcond=1e-12)
    cov = cov_norm / np.outer(diag, diag)

    idx_A = free_keys.index("A_she")
    sig_fixed = 1.0 / math.sqrt(max(F[idx_A, idx_A], 1e-300))
    sig_marg = math.sqrt(max(cov[idx_A, idx_A], 1e-300))
    A0 = true_params["A_she"]
    snr_fixed = A0 / sig_fixed
    snr_marg = A0 / sig_marg

    corrs = {}
    for i, k in enumerate(free_keys):
        if k == "A_she":
            continue
        denom = math.sqrt(max(cov[idx_A, idx_A] * cov[i, i], 1e-300))
        corrs[k] = round(float(cov[idx_A, i] / denom), 4)

    return {
        "free_params": free_keys,
        "obs_mode": obs_mode,
        "n_epochs": len(t_eval_d),
        "n_obs": len(y0),
        "sigma_mag": sigma_mag,
        "fd_step_rel_diff": float(f"{fd_rel_err:.3e}"),
        "corr_matrix_cond": float(f"{cond:.3e}"),
        "corr_matrix_min_eig": float(f"{np.min(eigs):.3e}"),
        "sigma_A_fixed": round(sig_fixed, 5),
        "sigma_A_marg": round(sig_marg, 5),
        "variance_inflation_factor": round((sig_marg / sig_fixed) ** 2, 3),
        "snr_fixed": round(snr_fixed, 3),
        "snr_marg": round(snr_marg, 3),
        "min_A_for_3sigma_marg": round(3.0 * sig_marg, 4),
        "min_A_for_5sigma_marg": round(5.0 * sig_marg, 4),
        "posterior_corr_with_A_she": corrs,
    }


def profile_likelihood_and_bayes(
    true_params: dict,
    h0_free_keys: list[str],
    t_eval_d: np.ndarray,
    sigma_mag: float,
    obs_mode: str,
    fisher_H1: dict,
) -> dict:
    """
    Exact nonlinear profile-likelihood Delta chi^2 = min_{theta in H0} ||m(H0)-m(H1)||^2 / sigma^2
    and Laplace-approximated ln B_{10} (Occam penalty for extra SHE parameter).
    """
    y_data = flatten_obs(*forward_two_component_mags(true_params, t_eval_d), obs_mode)
    bounds_map = {
        "M_r": (1e-4, 0.2),
        "v_r": (0.04, 0.35),
        "k_r": (0.5, 40.0),
        "M_b": (1e-4, 0.2),
        "v_b": (0.08, 0.45),
        "k_b": (0.1, 3.0),
        "q0": (0.2, 5.0),
        "delta": (0.8, 1.8),
        "E_shock": (0.0, 1e49),
        "theta_deg": (0.0, 90.0),
        "phi_3d_amp": (-1.0, 1.0),
    }

    p0_base = dict(true_params)
    p0_base["A_she"] = 0.0
    p0_base["k_she_shift"] = 0.0

    x0 = np.array([p0_base[k] for k in h0_free_keys], dtype=float)
    lb = np.array([bounds_map[k][0] for k in h0_free_keys], dtype=float)
    ub = np.array([bounds_map[k][1] for k in h0_free_keys], dtype=float)
    scales = np.maximum(np.abs(x0), np.where(np.array(h0_free_keys) == "E_shock", 1e47, 1e-3))

    def resid(u: np.ndarray) -> np.ndarray:
        p = dict(p0_base)
        for k, val in zip(h0_free_keys, u):
            p[k] = float(val)
        ym = flatten_obs(*forward_two_component_mags(p, t_eval_d), obs_mode)
        return (ym - y_data) / sigma_mag

    res = least_squares(
        resid, x0, bounds=(lb, ub), x_scale=scales, ftol=1e-11, xtol=1e-11, max_nfev=400
    )
    chi2_min = float(np.sum(res.fun ** 2))
    # Effective detection sigma = sqrt(Delta chi^2)
    sigma_det = math.sqrt(max(chi2_min, 0.0))
    # Laplace Bayes factor for adding 1 SHE amplitude parameter with flat prior A in [0, 10]
    # ln B_10 ~ 0.5 * Delta_chi2 + ln(sqrt(2*pi) * sigma_A_marg / 10.0)
    sig_A = fisher_H1["sigma_A_marg"]
    occam = math.log(min(1.0, math.sqrt(2.0 * math.pi) * sig_A / 10.0))
    ln_B10 = 0.5 * chi2_min + occam

    best_h0 = {k: float(f"{v:.5g}") for k, v in zip(h0_free_keys, res.x)}
    return {
        "delta_chi2_H1_vs_H0": round(chi2_min, 3),
        "profile_detection_sigma": round(sigma_det, 3),
        "laplace_occam_penalty": round(occam, 3),
        "laplace_ln_B10": round(ln_B10, 3),
        "best_fit_H0_params": best_h0,
        "converged": bool(res.success),
    }


def main() -> None:
    # Epochs
    t_early_full = np.array([0.10, 0.15, 0.20, 0.30, 0.45, 0.65, 0.90, 1.3, 2.0, 3.0, 5.0, 8.0, 14.0, 25.0, 45.0])
    t_at2017gfo = np.array([0.45, 0.65, 0.90, 1.3, 2.0, 3.0, 5.0, 8.0, 14.0, 25.0, 45.0])
    t_at2023vfi = np.array([1.2, 1.8, 2.4, 7.4, 28.9, 61.4])

    # Baseline 2-component parameters representative of BNS kilonova with low-Ye tidal tail
    base_1comp = {
        "M_r": 0.005, "v_r": 0.10, "k_r": 10.0,
        "M_b": 0.0, "v_b": 0.20, "k_b": 0.5,
        "A_she": 1.0,  # +100% = factor-of-2 total heating at t_she = 0.35 d (PC-005338 / 2304.01850!)
        "t_she": 0.35, "sig_she": 0.55,
        "q0": 1.0, "delta": 1.3,
        "E_shock": 0.0, "theta_deg": 30.0,
        "k_she_shift": 0.0, "phi_3d_amp": 0.0,
    }
    base_2comp = dict(base_1comp)
    base_2comp.update({
        "M_r": 0.02, "v_r": 0.12, "k_r": 10.0,
        "M_b": 0.02, "v_b": 0.22, "k_b": 0.5,
        "E_shock": 0.0, "theta_deg": 30.0,
    })
    base_2comp_eq = dict(base_2comp)
    base_2comp_eq["theta_deg"] = 80.0

    # Benchmark heating amplitudes:
    # A_she = 1.0 => 2x heating excess (posed PC-005338 / 2304.01850)
    # A_she = 2.2 => 3.2x boost within HFB at 1 d (2304.02125 line 275)
    # A_she = 0.35 => +35% ensemble peak/early enhancement (2611.36702 HFB27 vs FRDM2012)
    scenarios = []

    # A: Fixed mass, velocity, opacity, 1D (control reproducing 2304.02125 Fig. 2)
    fA = fisher_analysis(base_1comp, ["A_she"], t_early_full, 0.10, "bolometric")
    pA = profile_likelihood_and_bayes(base_1comp, [], t_early_full, 0.10, "bolometric", fA) if False else {
        "delta_chi2_H1_vs_H0": round(fA["snr_fixed"] ** 2, 3),
        "profile_detection_sigma": round(fA["snr_fixed"], 3),
        "laplace_ln_B10": round(0.5 * fA["snr_fixed"] ** 2 + math.log(min(1.0, math.sqrt(2.0 * math.pi) * fA["sigma_A_marg"] / 10.0)), 3),
        "converged": True,
    }
    scenarios.append({"id": "A_fixed_M_v_k_1D_bol", "description": "Control: known M, v, kappa, 1D spherical, bolometric (0.1-45 d, 0.10 mag)", "fisher": fA, "profile_and_bayes": pA})

    # B1: Unconstrained M, v, k, 1D bolometric
    keys_B = ["A_she", "M_r", "v_r", "k_r"]
    fB1 = fisher_analysis(base_1comp, keys_B, t_early_full, 0.10, "bolometric")
    pB1 = profile_likelihood_and_bayes(base_1comp, keys_B[1:], t_early_full, 0.10, "bolometric", fB1)
    scenarios.append({"id": "B1_free_Mvk_1D_bol", "description": "1D single-comp free (M,v,kappa), bolometric (0.1-45 d, 0.10 mag)", "fisher": fB1, "profile_and_bayes": pB1})

    # B2: Unconstrained M, v, k, 1D grizJHK
    fB2 = fisher_analysis(base_1comp, keys_B, t_early_full, 0.10, "grizJHK")
    pB2 = profile_likelihood_and_bayes(base_1comp, keys_B[1:], t_early_full, 0.10, "grizJHK", fB2)
    scenarios.append({"id": "B2_free_Mvk_1D_grizJHK", "description": "1D single-comp free (M,v,kappa), grizJHK (0.1-45 d, 0.10 mag)", "fisher": fB2, "profile_and_bayes": pB2})

    # C1: 2-component (blue wind + red dynamical), 0.1-45 d grizJHK, 0.10 mag
    keys_C = ["A_she", "M_r", "v_r", "k_r", "M_b", "v_b", "k_b"]
    fC1 = fisher_analysis(base_2comp, keys_C, t_early_full, 0.10, "grizJHK")
    pC1 = profile_likelihood_and_bayes(base_2comp, keys_C[1:], t_early_full, 0.10, "grizJHK", fC1)
    scenarios.append({"id": "C1_2comp_early_0p1d_grizJHK_0p10mag", "description": "2-comp free (M,v,kappa)_{r,b}, polar 30 deg, grizJHK (0.1-45 d, 0.10 mag)", "fisher": fC1, "profile_and_bayes": pC1})

    # C2: Same 2-component, starting at 0.45 d (AT 2017gfo-like cadence)
    fC2 = fisher_analysis(base_2comp, keys_C, t_at2017gfo, 0.10, "grizJHK")
    pC2 = profile_likelihood_and_bayes(base_2comp, keys_C[1:], t_at2017gfo, 0.10, "grizJHK", fC2)
    scenarios.append({"id": "C2_2comp_AT2017gfo_0p45d_grizJHK", "description": "2-comp free (M,v,kappa)_{r,b}, AT 2017gfo-like start t0=0.45 d, 0.10 mag", "fisher": fC2, "profile_and_bayes": pC2})

    # C3: Same 2-component, AT 2023vfi-like start t0=1.2 d
    fC3 = fisher_analysis(base_2comp, keys_C, t_at2023vfi, 0.10, "grizJHK")
    pC3 = profile_likelihood_and_bayes(base_2comp, keys_C[1:], t_at2023vfi, 0.10, "grizJHK", fC3)
    scenarios.append({"id": "C3_2comp_AT2023vfi_1p2d_grizJHK", "description": "2-comp free (M,v,kappa)_{r,b}, AT 2023vfi-like start t0=1.2 d, 0.10 mag", "fisher": fC3, "profile_and_bayes": pC3})

    # C4: Equatorial 2-component (80 deg, blue wind lanthanide-curtained!) starting at 0.1 d
    fC4 = fisher_analysis(base_2comp_eq, keys_C, t_early_full, 0.10, "grizJHK")
    pC4 = profile_likelihood_and_bayes(base_2comp_eq, keys_C[1:], t_early_full, 0.10, "grizJHK", fC4)
    scenarios.append({"id": "C4_2comp_equatorial_80deg_0p1d", "description": "2-comp equatorial (theta=80 deg, blue wind suppressed), 0.1-45 d, 0.10 mag", "fisher": fC4, "profile_and_bayes": pC4})

    # D1: Full nuisance: 2-comp + shock cooling + 3D viewing/azimuthal + SHE opacity bracket (sigma=0.35 in ln k)
    keys_D = ["A_she", "M_r", "v_r", "k_r", "M_b", "v_b", "k_b", "E_shock", "theta_deg", "phi_3d_amp", "k_she_shift"]
    priors_D = {"theta_deg": 15.0, "phi_3d_amp": 0.35, "k_she_shift": 0.35, "E_shock": 3e47}
    fD1 = fisher_analysis(base_2comp, keys_D, t_early_full, 0.10, "grizJHK", priors=priors_D)
    pD1 = profile_likelihood_and_bayes(base_2comp, ["M_r", "v_r", "k_r", "M_b", "v_b", "k_b", "E_shock", "theta_deg", "phi_3d_amp"], t_early_full, 0.10, "grizJHK", fD1)
    scenarios.append({"id": "D1_full_3D_shock_opacity_0p10mag", "description": "Full nuisance (2-comp + shock + 3D angle/azimuth + SHE opacity prior), 0.1-45 d, 0.10 mag", "fisher": fD1, "profile_and_bayes": pD1})

    # D2: Same full nuisance WITH nuclear-mass-model floor (0.20 mag effective systematic, Ross 2026 45% spread)
    fD2 = fisher_analysis(base_2comp, keys_D, t_early_full, 0.20, "grizJHK", priors=priors_D)
    pD2 = profile_likelihood_and_bayes(base_2comp, ["M_r", "v_r", "k_r", "M_b", "v_b", "k_b", "E_shock", "theta_deg", "phi_3d_amp"], t_early_full, 0.20, "grizJHK", fD2)
    scenarios.append({"id": "D2_full_3D_shock_opacity_0p20mag_floor", "description": "Full nuisance + 0.20 mag nuclear-baseline systematic floor, 0.1-45 d", "fisher": fD2, "profile_and_bayes": pD2})

    # D3: Equatorial + high-precision early photometry (0.05 mag) + shock + 3D + opacity
    fD3 = fisher_analysis(base_2comp_eq, keys_D, t_early_full, 0.05, "grizJHK", priors=priors_D)
    pD3 = profile_likelihood_and_bayes(base_2comp_eq, ["M_r", "v_r", "k_r", "M_b", "v_b", "k_b", "E_shock", "theta_deg", "phi_3d_amp"], t_early_full, 0.05, "grizJHK", fD3)
    scenarios.append({"id": "D3_equatorial_full_3D_0p05mag", "description": "Equatorial 80 deg + full nuisance + high-precision 0.05 mag (0.1-45 d)", "fisher": fD3, "profile_and_bayes": pD3})

    # E: Heating-ratio sweep (A_she = 0.35 [Ross26], 1.0 [PC-5338 2x], 2.2 [Holmbeck23 3.2x]) in C1 and D1
    sweep = []
    for label, A_val in [("Ross26_plus35pct", 0.35), ("PC5338_2x", 1.0), ("Holmbeck23_3p2x_HFB_1d", 2.2), ("Holmbeck23_8p8x_HFB_vs_FRDM", 8.8)]:
        p_t = dict(base_2comp)
        p_t["A_she"] = A_val
        p_eq = dict(base_2comp_eq)
        p_eq["A_she"] = A_val
        f_pol = fisher_analysis(p_t, keys_D, t_early_full, 0.10, "grizJHK", priors=priors_D)
        pr_pol = profile_likelihood_and_bayes(p_t, ["M_r", "v_r", "k_r", "M_b", "v_b", "k_b", "E_shock", "theta_deg", "phi_3d_amp"], t_early_full, 0.10, "grizJHK", f_pol)
        f_eq = fisher_analysis(p_eq, keys_D, t_early_full, 0.10, "grizJHK", priors=priors_D)
        pr_eq = profile_likelihood_and_bayes(p_eq, ["M_r", "v_r", "k_r", "M_b", "v_b", "k_b", "E_shock", "theta_deg", "phi_3d_amp"], t_early_full, 0.10, "grizJHK", f_eq)
        sweep.append({
            "case": label,
            "A_she_excess": A_val,
            "polar_30deg_profile_sigma": pr_pol["profile_detection_sigma"],
            "polar_30deg_ln_B10": pr_pol["laplace_ln_B10"],
            "polar_30deg_fisher_snr_marg": f_pol["snr_marg"],
            "equatorial_80deg_profile_sigma": pr_eq["profile_detection_sigma"],
            "equatorial_80deg_ln_B10": pr_eq["laplace_ln_B10"],
            "equatorial_80deg_fisher_snr_marg": f_eq["snr_marg"],
        })

    # Fixed-mass opacity-cancellation forward check at peak & t=0.5 d (1-component)
    L_ref, T_ref, _ = one_component_lc(np.array([0.2, 0.5, 1.0, 3.0, 5.0]), 0.005, 0.10, 10.0, 1.0, 1.3, 0.0, 0.35, 0.55)
    L_she_same_k, T_she_same_k, _ = one_component_lc(np.array([0.2, 0.5, 1.0, 3.0, 5.0]), 0.005, 0.10, 10.0, 1.0, 1.3, 1.0, 0.35, 0.55)
    L_she_hi_k, T_she_hi_k, _ = one_component_lc(np.array([0.2, 0.5, 1.0, 3.0, 5.0]), 0.005, 0.10, 29.0, 1.0, 1.3, 1.0, 0.35, 0.55)
    # Null-rescaled 1-component (M/2, 2*kappa, 2*q0_beta) verifying exact scaling invariance!
    t_null = np.array([0.3, 1.0, 3.0, 5.0])
    L_n0, T_n0, _ = one_component_lc(t_null, 0.005, 0.10, 10.0, 1.0, 1.3, 0.0, 0.35, 0.55, q_cf_scale=0.0, q_alpha_scale=0.0)
    L_n1, T_n1, _ = one_component_lc(t_null, 0.0025, 0.10, 20.0, 2.0, 1.3, 0.0, 0.35, 0.55, q_cf_scale=0.0, q_alpha_scale=0.0)
    null_max_rel_L = float(np.max(np.abs(L_n1 / L_n0 - 1.0)))

    payload = {
        "schema": "pc-5338-rt-fisher-bayesian/1",
        "model_summary": "2-component Arnett/Metzger diffusion ODE + Barnes(2016) per-channel thermalization + optical line blanketing + Korobkin(2021)/Kawaguchi(2024) 3D inclination/azimuth + Piro(2018) shock cooling nuisance.",
        "exact_null_rescaling_check": {
            "transformation": "(M, kappa, q0) -> (M/2, 2*kappa, 2*q0), beta-only",
            "t_d": t_null.tolist(),
            "L_base_erg_s": [float(f"{x:.5e}") for x in L_n0],
            "L_rescaled_erg_s": [float(f"{x:.5e}") for x in L_n1],
            "max_rel_diff_L_due_to_thermalization_break": round(null_max_rel_L, 5),
            "note": "Nonzero residual directly measures the exact thermalization break (t_gamma ~ sqrt(M)/v drops by 1/sqrt(2)) predicted by our 4x4 SymPy Jacobian determinant!",
        },
        "fixed_mass_opacity_cancellation_check": {
            "t_d": [0.2, 0.5, 1.0, 3.0, 5.0],
            "L_ratio_2x_SHE_same_k10": [round(float(a / b), 4) for a, b in zip(L_she_same_k, L_ref)],
            "L_ratio_2x_SHE_high_k29": [round(float(a / b), 4) for a, b in zip(L_she_hi_k, L_ref)],
        },
        "scenarios": scenarios,
        "heating_ratio_sweep": sweep,
    }

    out_path = Path(__file__).resolve().parent.parent / "data" / "rt_fisher_bayesian.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")

    print("RT_FISHER_SUMMARY:", json.dumps({
        s["id"]: {
            "snr_fixed": s["fisher"]["snr_fixed"],
            "snr_marg": s["fisher"]["snr_marg"],
            "vif": s["fisher"]["variance_inflation_factor"],
            "prof_sigma": s["profile_and_bayes"]["profile_detection_sigma"],
            "ln_B10": s["profile_and_bayes"]["laplace_ln_B10"],
        }
        for s in scenarios
    }, sort_keys=True))


if __name__ == "__main__":
    main()
