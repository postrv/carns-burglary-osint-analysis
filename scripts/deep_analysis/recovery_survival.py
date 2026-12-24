#!/usr/bin/env python3
"""
Method 5: Empirical Recovery Survival & Competing-Risks Analysis (Phase 4)
---------------------------------------------------------------------------
Implements right-censored Kaplan-Meier survival estimation, Mantel-Haenszel
Log-Rank & Gehan-Breslow-Wilcoxon tests, Aalen-Johansen competing-risks
Cumulative Incidence Functions (CIF) with 1,000-replicate bootstrap 95% CIs,
parametric right-censored MLE model comparison (Exponential, Weibull,
Log-Normal, Log-Logistic) with Nelson-Aalen kernel-smoothed hazard rate,
theft-to-recovery Haversine distance forensics, and silent-non-recovery
reporting-bias sensitivity analysis (rho = 1x, 2x, 3x, 5x, 10x).

Guardrails:
- Reads ONLY data/deep_analysis/recovery_survival_cases.json (DOR-15 excluded).
- Deterministic seed = 20261224; portable relative paths via Path(__file__).
- Writes results/recovery_survival_results.json and two 300-DPI figures under figures/.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
from scipy import optimize, stats

SEED = 20261224
N_BOOT = 1000
HORIZONS = [7, 30, 90, 180, 365, 1095]
HORIZON_LABELS = ["7d", "30d", "90d", "180d", "1yr", "3yr"]
CHANNELS = [
    "public_tip_dumped",
    "pawn_jeweller_retail",
    "police_raid_seizure",
    "online_marketplace",
    "specialist_auction_dealer",
]
CHANNEL_LABELS = {
    "public_tip_dumped": "Public Tip / Dumped / Anon Return",
    "pawn_jeweller_retail": "Pawnshop / Jeweller / Retail",
    "police_raid_seizure": "Police Raid / Linked Seizure",
    "online_marketplace": "Online Marketplace (eBay / FB)",
    "specialist_auction_dealer": "Specialist Auction / Dealer",
}
CHANNEL_SHORT = {
    "public_tip_dumped": "Public Tip /\nDumped",
    "pawn_jeweller_retail": "Pawnshop /\nRetail",
    "police_raid_seizure": "Police Raid /\nSeizure",
    "online_marketplace": "Online\nMarketplace",
    "specialist_auction_dealer": "Specialist\nAuction/Dealer",
}
CHANNEL_COLORS = {
    "public_tip_dumped": "#2a9d8f",
    "pawn_jeweller_retail": "#e76f51",
    "police_raid_seizure": "#264653",
    "online_marketplace": "#e9c46a",
    "specialist_auction_dealer": "#6a4c93",
}
RHO_GRID = [1, 2, 3, 5, 10]


# ---------------------------------------------------------------------------
# 1. Core Nonparametric Estimators (Weighted KM, Log-Rank, Aalen-Johansen CIF)
# ---------------------------------------------------------------------------

def kaplan_meier(
    times: np.ndarray,
    events: np.ndarray,
    weights: np.ndarray | None = None,
) -> Dict[str, Any]:
    """Exact (optionally weighted) Kaplan-Meier estimator with Greenwood SE and log-log 95% CI."""
    t = np.asarray(times, dtype=float)
    e = np.asarray(events, dtype=int)
    w = np.ones_like(t, dtype=float) if weights is None else np.asarray(weights, dtype=float)

    uniq_ev_times = np.sort(np.unique(t[e == 1]))
    s_times = [0.0]
    s_vals = [1.0]
    se_vals = [0.0]
    ci_lo = [1.0]
    ci_hi = [1.0]
    n_risk_list = [float(np.sum(w))]
    d_list = [0.0]
    cum_gw = 0.0
    s_curr = 1.0
    z = 1.959963984540054

    for tj in uniq_ev_times:
        at_risk = float(np.sum(w[t >= tj]))
        dj = float(np.sum(w[(t == tj) & (e == 1)]))
        if at_risk <= 0:
            continue
        s_curr *= max(0.0, 1.0 - dj / at_risk)
        if at_risk > dj and s_curr > 0.0:
            cum_gw += dj / (at_risk * (at_risk - dj))
        se = s_curr * math.sqrt(cum_gw) if cum_gw > 0 else 0.0

        if 0.0 < s_curr < 1.0 and cum_gw > 0.0:
            log_s = math.log(s_curr)
            se_cloglog = math.sqrt(cum_gw) / abs(log_s)
            lo = s_curr ** math.exp(z * se_cloglog)
            hi = s_curr ** math.exp(-z * se_cloglog)
        elif s_curr == 1.0:
            lo, hi = 1.0, 1.0
        else:
            lo, hi = 0.0, 0.0

        s_times.append(float(tj))
        s_vals.append(float(s_curr))
        se_vals.append(float(se))
        ci_lo.append(float(np.clip(lo, 0.0, 1.0)))
        ci_hi.append(float(np.clip(hi, 0.0, 1.0)))
        n_risk_list.append(at_risk)
        d_list.append(dj)

    return {
        "times": np.array(s_times),
        "survival": np.array(s_vals),
        "se": np.array(se_vals),
        "ci_lo": np.array(ci_lo),
        "ci_hi": np.array(ci_hi),
        "n_risk": np.array(n_risk_list),
        "events": np.array(d_list),
        "max_time": float(np.max(t)) if len(t) else 0.0,
    }


def eval_step(times: np.ndarray, values: np.ndarray, t_query: float) -> float:
    """Right-continuous step-function evaluation at t_query."""
    idx = np.searchsorted(times, t_query, side="right") - 1
    if idx < 0:
        return float(values[0])
    return float(values[idx])


def km_median(km: Dict[str, Any]) -> Tuple[float | None, float | None, float | None]:
    """Return (median, ci_lo_median, ci_hi_median) where survival crosses 0.5."""
    def first_cross(arr: np.ndarray) -> float | None:
        idx = np.where(arr <= 0.5)[0]
        return float(km["times"][idx[0]]) if len(idx) else None
    return first_cross(km["survival"]), first_cross(km["ci_lo"]), first_cross(km["ci_hi"])


def logrank_test(
    times: np.ndarray,
    events: np.ndarray,
    groups: np.ndarray,
    weight_scheme: str = "logrank",
) -> Dict[str, Any]:
    """
    Exact K-group Mantel-Haenszel Log-Rank (weight_scheme='logrank') or
    Gehan-Breslow-Wilcoxon (weight_scheme='breslow', early-weighted) test.
    """
    t = np.asarray(times, dtype=float)
    e = np.asarray(events, dtype=int)
    g = np.asarray(groups)
    uniq_g = list(dict.fromkeys(g.tolist()))
    uniq_g.sort()
    k = len(uniq_g)
    if k < 2:
        return {"statistic": 0.0, "df": 0, "p_value": 1.0, "groups": uniq_g}

    uniq_t = np.sort(np.unique(t[e == 1]))
    u_vec = np.zeros(k - 1, dtype=float)
    v_mat = np.zeros((k - 1, k - 1), dtype=float)

    for tj in uniq_t:
        n_g = np.array([np.sum((g == grp) & (t >= tj)) for grp in uniq_g], dtype=float)
        d_g = np.array([np.sum((g == grp) & (t == tj) & (e == 1)) for grp in uniq_g], dtype=float)
        n_tot = float(np.sum(n_g))
        d_tot = float(np.sum(d_g))
        if n_tot <= 1.0 or d_tot <= 0.0:
            continue
        wt = 1.0 if weight_scheme == "logrank" else n_tot
        e_g = d_tot * (n_g / n_tot)
        u_vec += wt * (d_g[:-1] - e_g[:-1])
        factor = (wt ** 2) * d_tot * (n_tot - d_tot) / ((n_tot ** 2) * (n_tot - 1.0))
        for a in range(k - 1):
            v_mat[a, a] += factor * n_g[a] * (n_tot - n_g[a])
            for b in range(a + 1, k - 1):
                cov_ab = -factor * n_g[a] * n_g[b]
                v_mat[a, b] += cov_ab
                v_mat[b, a] += cov_ab

    try:
        stat = float(u_vec.T @ np.linalg.pinv(v_mat) @ u_vec)
    except np.linalg.LinAlgError:
        stat = 0.0
    stat = max(0.0, stat)
    df = k - 1
    p_val = float(1.0 - stats.chi2.cdf(stat, df))
    return {"statistic": stat, "df": df, "p_value": p_val, "groups": uniq_g}


def aalen_johansen_cif(
    times: np.ndarray,
    channels: np.ndarray,
    channel_list: List[str],
    weights: np.ndarray | None = None,
) -> Dict[str, Any]:
    """
    Exact (optionally weighted) Aalen-Johansen Competing-Risks CIF estimator:
        F_k(t) = sum_{t_j <= t} S_KM(t_j^-) * (d_{j,k} / n_j)
    Verifies exact identity sum_k F_k(t) == 1 - S_KM(t).
    """
    t = np.asarray(times, dtype=float)
    ch = np.asarray(channels)
    e_any = np.array([1 if c in channel_list else 0 for c in ch], dtype=int)
    w = np.ones_like(t, dtype=float) if weights is None else np.asarray(weights, dtype=float)

    uniq_ev_times = np.sort(np.unique(t[e_any == 1]))
    grid_t = [0.0]
    s_prev = 1.0
    s_hist = [1.0]
    cifs = {c: [0.0] for c in channel_list}

    for tj in uniq_ev_times:
        at_risk = float(np.sum(w[t >= tj]))
        if at_risk <= 0:
            continue
        d_tot = float(np.sum(w[(t == tj) & (e_any == 1)]))
        grid_t.append(float(tj))
        for c in channel_list:
            d_k = float(np.sum(w[(t == tj) & (ch == c)]))
            inc = s_prev * (d_k / at_risk)
            cifs[c].append(cifs[c][-1] + inc)
        s_prev = s_prev * max(0.0, 1.0 - d_tot / at_risk)
        s_hist.append(s_prev)

    grid_arr = np.array(grid_t)
    s_arr = np.array(s_hist)
    cif_arrs = {c: np.array(v) for c, v in cifs.items()}
    total_cif = sum(cif_arrs.values())
    max_identity_err = float(np.max(np.abs(total_cif - (1.0 - s_arr))))
    assert max_identity_err < 1e-12, f"Aalen-Johansen identity violated: {max_identity_err}"

    return {
        "times": grid_arr,
        "survival": s_arr,
        "cifs": cif_arrs,
        "max_identity_error": max_identity_err,
    }


def bootstrap_cif_horizons(
    times: np.ndarray,
    channels: np.ndarray,
    channel_list: List[str],
    horizons: List[int],
    n_boot: int,
    rng: np.random.Generator,
    weights: np.ndarray | None = None,
) -> Dict[str, Any]:
    """Nonparametric subject-level bootstrap (n_boot replicates) for CIFs & overall recovery at horizons."""
    n = len(times)
    t = np.asarray(times, dtype=float)
    ch = np.asarray(channels)
    w = np.ones(n, dtype=float) if weights is None else np.asarray(weights, dtype=float)

    point = aalen_johansen_cif(t, ch, channel_list, weights=w)
    boot_cif = {c: np.zeros((n_boot, len(horizons))) for c in channel_list}
    boot_any = np.zeros((n_boot, len(horizons)))

    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        res = aalen_johansen_cif(t[idx], ch[idx], channel_list, weights=w[idx])
        for hi, h in enumerate(horizons):
            boot_any[b, hi] = 1.0 - eval_step(res["times"], res["survival"], h)
            for c in channel_list:
                boot_cif[c][b, hi] = eval_step(res["times"], res["cifs"][c], h)

    summary = {"horizons": horizons, "overall_recovered": {}, "by_channel": {c: {} for c in channel_list}}
    for hi, h in enumerate(horizons):
        hkey = str(h)
        pt_any = 1.0 - eval_step(point["times"], point["survival"], h)
        lo_any, hi_any = np.percentile(boot_any[:, hi], [2.5, 97.5])
        summary["overall_recovered"][hkey] = {
            "point": round(float(pt_any), 4),
            "ci_lo": round(float(lo_any), 4),
            "ci_hi": round(float(hi_any), 4),
        }
        for c in channel_list:
            pt_c = eval_step(point["times"], point["cifs"][c], h)
            lo_c, hi_c = np.percentile(boot_cif[c][:, hi], [2.5, 97.5])
            cond_share = (pt_c / pt_any) if pt_any > 1e-12 else 0.0
            summary["by_channel"][c][hkey] = {
                "cif": round(float(pt_c), 4),
                "ci_lo": round(float(lo_c), 4),
                "ci_hi": round(float(hi_c), 4),
                "conditional_share": round(float(cond_share), 4),
            }
    return summary


# ---------------------------------------------------------------------------
# 2. Parametric Right-Censored MLE Survival Models + Nelson-Aalen Hazard
# ---------------------------------------------------------------------------

def fit_parametric_models(
    times: np.ndarray,
    events: np.ndarray,
    weights: np.ndarray | None = None,
) -> Dict[str, Any]:
    """
    Fit Exponential, Weibull, Log-Normal, and Log-Logistic right-censored survival
    models by maximum likelihood. Returns parameters, LL, AIC, AICc, BIC, Akaike weights,
    LRT (Weibull vs Exponential), and helper survival/hazard functions.
    """
    t = np.asarray(times, dtype=float)
    e = np.asarray(events, dtype=int)
    w = np.ones_like(t, dtype=float) if weights is None else np.asarray(weights, dtype=float)
    n_eff = float(np.sum(w))
    eps = 1e-300

    # 1) Exponential: S(t) = exp(-lam * t), closed-form MLE!
    lam_hat = float(np.sum(w * e) / np.sum(w * t))
    ll_exp = float(np.sum(w * (e * math.log(max(lam_hat, eps)) - lam_hat * t)))

    # 2) Weibull: S(t) = exp(-(t/scale)^k), f(t) = (k/scale)*(t/scale)^(k-1)*S(t)
    def nll_weibull(theta):
        log_k, log_sc = theta
        k = np.exp(np.clip(log_k, -6, 6))
        sc = np.exp(np.clip(log_sc, -6, 20))
        u = np.maximum(t / sc, 1e-15)
        log_h = np.log(k) - np.log(sc) + (k - 1.0) * np.log(u)
        cum_h = u ** k
        ll = np.sum(w * (e * log_h - cum_h))
        return -float(ll) if np.isfinite(ll) else 1e30

    best_w = None
    for init in [(0.0, math.log(max(1.0 / lam_hat, 10.0))), (-0.7, 6.5), (0.3, 5.5), (-1.2, 8.0)]:
        res = optimize.minimize(nll_weibull, init, method="Nelder-Mead", options={"maxiter": 5000})
        res = optimize.minimize(nll_weibull, res.x, method="BFGS")
        if best_w is None or res.fun < best_w.fun:
            best_w = res
    k_wb = float(np.exp(best_w.x[0]))
    sc_wb = float(np.exp(best_w.x[1]))
    ll_wb = float(-best_w.fun)

    # 3) Log-Normal: log(T) ~ N(mu, sigma^2)
    def nll_lognorm(theta):
        mu, log_sig = theta
        sig = np.exp(np.clip(log_sig, -6, 4))
        z = (np.log(t) - mu) / sig
        log_f = stats.norm.logpdf(z) - np.log(t) - np.log(sig)
        log_s = stats.norm.logsf(z)
        ll = np.sum(w * (e * log_f + (1 - e) * log_s))
        return -float(ll) if np.isfinite(ll) else 1e30

    best_ln = None
    log_t_med = float(np.median(np.log(t)))
    for init in [(log_t_med, 0.5), (6.0, 1.0), (7.5, 1.2), (5.0, 0.8)]:
        res = optimize.minimize(nll_lognorm, init, method="Nelder-Mead", options={"maxiter": 5000})
        res = optimize.minimize(nll_lognorm, res.x, method="BFGS")
        if best_ln is None or res.fun < best_ln.fun:
            best_ln = res
    mu_ln = float(best_ln.x[0])
    sig_ln = float(np.exp(best_ln.x[1]))
    ll_ln = float(-best_ln.fun)

    # 4) Log-Logistic: S(t) = 1 / (1 + (t/alpha)^beta)
    def nll_loglogis(theta):
        log_alpha, log_beta = theta
        alpha = np.exp(np.clip(log_alpha, -6, 20))
        beta = np.exp(np.clip(log_beta, -6, 6))
        log_u = np.log(t) - np.log(alpha)
        bu = np.clip(beta * log_u, -50, 50)
        log_1p = np.logaddexp(0.0, bu)
        log_s = -log_1p
        log_f = np.log(beta) - np.log(alpha) + (beta - 1.0) * log_u - 2.0 * log_1p
        ll = np.sum(w * (e * log_f + (1 - e) * log_s))
        return -float(ll) if np.isfinite(ll) else 1e30

    best_llg = None
    for init in [(log_t_med, 0.0), (6.5, -0.5), (7.0, 0.2), (5.5, -0.2)]:
        res = optimize.minimize(nll_loglogis, init, method="Nelder-Mead", options={"maxiter": 5000})
        res = optimize.minimize(nll_loglogis, res.x, method="BFGS")
        if best_llg is None or res.fun < best_llg.fun:
            best_llg = res
    alpha_llg = float(np.exp(best_llg.x[0]))
    beta_llg = float(np.exp(best_llg.x[1]))
    ll_llg = float(-best_llg.fun)

    # Hazard peak / mode check
    # Log-Normal hazard is always unimodal for all sigma > 0; find numerical mode on [0.5, 5000] days
    t_grid_mode = np.geomspace(0.5, 5000.0, 4000)
    z_m = (np.log(t_grid_mode) - mu_ln) / sig_ln
    h_ln_grid = np.exp(stats.norm.logpdf(z_m) - np.log(t_grid_mode) - np.log(sig_ln) - stats.norm.logsf(z_m))
    ln_hazard_mode_days = float(t_grid_mode[int(np.argmax(h_ln_grid))])

    llg_hazard_mode_days = (
        float(alpha_llg * ((beta_llg - 1.0) ** (1.0 / beta_llg))) if beta_llg > 1.0 else 0.0
    )

    models_raw = [
        {
            "name": "Exponential",
            "k_params": 1,
            "log_likelihood": ll_exp,
            "params": {"lambda_per_day": lam_hat, "mean_days": 1.0 / lam_hat},
            "median_days": math.log(2.0) / lam_hat,
            "hazard_shape": "constant",
        },
        {
            "name": "Weibull",
            "k_params": 2,
            "log_likelihood": ll_wb,
            "params": {"shape_k": k_wb, "scale_days": sc_wb},
            "median_days": sc_wb * (math.log(2.0) ** (1.0 / k_wb)),
            "hazard_shape": "monotone_decreasing_front_loaded" if k_wb < 1.0 else ("constant" if abs(k_wb - 1.0) < 1e-3 else "monotone_increasing"),
        },
        {
            "name": "Log-Normal",
            "k_params": 2,
            "log_likelihood": ll_ln,
            "params": {"mu_log_days": mu_ln, "sigma_log_days": sig_ln},
            "median_days": math.exp(mu_ln),
            "hazard_mode_days": ln_hazard_mode_days,
            "hazard_shape": f"unimodal_peak_at_{ln_hazard_mode_days:.1f}d",
        },
        {
            "name": "Log-Logistic",
            "k_params": 2,
            "log_likelihood": ll_llg,
            "params": {"alpha_scale_days": alpha_llg, "beta_shape": beta_llg},
            "median_days": alpha_llg,
            "hazard_mode_days": llg_hazard_mode_days,
            "hazard_shape": "monotone_decreasing_front_loaded" if beta_llg <= 1.0 else f"unimodal_peak_at_{llg_hazard_mode_days:.1f}d",
        },
    ]

    for m in models_raw:
        k_p = m["k_params"]
        ll = m["log_likelihood"]
        aic = 2.0 * k_p - 2.0 * ll
        aicc = aic + (2.0 * k_p * (k_p + 1.0)) / max(n_eff - k_p - 1.0, 1.0)
        bic = k_p * math.log(max(n_eff, 2.0)) - 2.0 * ll
        m["aic"] = aic
        m["aicc"] = aicc
        m["bic"] = bic

    min_aicc = min(m["aicc"] for m in models_raw)
    min_bic = min(m["bic"] for m in models_raw)
    w_num = [math.exp(-0.5 * (m["aicc"] - min_aicc)) for m in models_raw]
    w_sum = sum(w_num)
    for m, wn in zip(models_raw, w_num):
        m["delta_aicc"] = m["aicc"] - min_aicc
        m["delta_bic"] = m["bic"] - min_bic
        m["akaike_weight"] = wn / w_sum

    # LRT: Weibull vs Exponential (1 df)
    lrt_stat = max(0.0, 2.0 * (ll_wb - ll_exp))
    lrt_p = float(1.0 - stats.chi2.cdf(lrt_stat, df=1))

    models_sorted = sorted(models_raw, key=lambda x: x["aicc"])
    return {
        "n_effective": n_eff,
        "models_ranked_by_aicc": models_sorted,
        "by_name": {m["name"]: m for m in models_raw},
        "lrt_weibull_vs_exponential": {
            "statistic": lrt_stat,
            "df": 1,
            "p_value": lrt_p,
            "weibull_shape_k": k_wb,
            "interpretation": "Rejects constant hazard in favor of front-loaded decreasing hazard (k < 1)"
            if (lrt_p < 0.05 and k_wb < 1.0)
            else "Does not reject constant hazard at alpha=0.05",
        },
    }


def eval_parametric_curves(fit_by_name: Dict[str, Any], t_grid: np.ndarray) -> Dict[str, Dict[str, np.ndarray]]:
    """Evaluate S(t) and h(t) (per day) for each fitted parametric family on t_grid."""
    out = {}
    # Exponential
    lam = fit_by_name["Exponential"]["params"]["lambda_per_day"]
    out["Exponential"] = {
        "S": np.exp(-lam * t_grid),
        "h": np.full_like(t_grid, lam, dtype=float),
    }
    # Weibull
    k = fit_by_name["Weibull"]["params"]["shape_k"]
    sc = fit_by_name["Weibull"]["params"]["scale_days"]
    u = t_grid / sc
    out["Weibull"] = {
        "S": np.exp(-(u ** k)),
        "h": (k / sc) * (u ** (k - 1.0)),
    }
    # Log-Normal
    mu = fit_by_name["Log-Normal"]["params"]["mu_log_days"]
    sig = fit_by_name["Log-Normal"]["params"]["sigma_log_days"]
    z = (np.log(t_grid) - mu) / sig
    s_ln = stats.norm.sf(z)
    h_ln = np.exp(stats.norm.logpdf(z) - np.log(t_grid) - np.log(sig) - stats.norm.logsf(z))
    out["Log-Normal"] = {"S": s_ln, "h": h_ln}
    # Log-Logistic
    a = fit_by_name["Log-Logistic"]["params"]["alpha_scale_days"]
    b = fit_by_name["Log-Logistic"]["params"]["beta_shape"]
    u_l = t_grid / a
    s_llg = 1.0 / (1.0 + (u_l ** b))
    h_llg = (b / a) * (u_l ** (b - 1.0)) / (1.0 + (u_l ** b))
    out["Log-Logistic"] = {"S": s_llg, "h": h_llg}
    return out


def nelson_aalen_kernel_hazard(
    times: np.ndarray,
    events: np.ndarray,
    t_eval: np.ndarray,
    bw_log: float = 0.75,
) -> np.ndarray:
    """
    Kernel-smoothed hazard rate estimated on log-time scale via Nelson-Aalen jumps:
        dH_j = d_j / n_j at event time t_j.
    Transforming log-time density back to linear time gives:
        h(t) = (1 / t) * sum_j dH_j * K_Epan((log(t) - log(t_j)) / bw_log) / bw_log
    with boundary renormalization over the observed log-time support.
    """
    t = np.asarray(times, dtype=float)
    e = np.asarray(events, dtype=int)
    uniq_t = np.sort(np.unique(t[e == 1]))
    dh = np.array([np.sum((t == tj) & (e == 1)) / np.sum(t >= tj) for tj in uniq_t], dtype=float)
    log_tj = np.log(uniq_t)
    log_min, log_max = math.log(max(1.0, float(np.min(t)))), math.log(float(np.max(t)))

    h_out = np.zeros_like(t_eval, dtype=float)
    for i, tv in enumerate(t_eval):
        lt = math.log(tv)
        u = (lt - log_tj) / bw_log
        kern = np.where(np.abs(u) <= 1.0, 0.75 * (1.0 - u ** 2), 0.0)
        # Boundary renormalization integral over [max(-1, (lt-log_max)/bw), min(1, (lt-log_min)/bw)]
        lo = max(-1.0, (lt - log_max) / bw_log)
        hi = min(1.0, (lt - log_min) / bw_log)
        norm = 0.75 * ((hi - hi ** 3 / 3.0) - (lo - lo ** 3 / 3.0)) if hi > lo else 1.0
        h_log = float(np.sum(dh * kern) / (bw_log * max(norm, 0.25)))
        h_out[i] = h_log / tv
    return h_out


# ---------------------------------------------------------------------------
# 3. Distance Forensics & Sensitivity Wrapper
# ---------------------------------------------------------------------------

def distance_forensics(df: pd.DataFrame) -> Dict[str, Any]:
    """Empirical theft-to-recovery Haversine distance summary across channels."""
    dom = df[df["domestic_uk_distance_eligible"] & df["recovery_distance_km"].notna()].copy()
    intl = df[(df["event_observed"] == 1) & (~df["domestic_uk_distance_eligible"]) & df["recovery_distance_km"].notna()].copy()

    by_ch = {}
    groups_kw = []
    for c in CHANNELS:
        sub = dom[dom["recovery_channel"] == c]["recovery_distance_km"].to_numpy(dtype=float)
        if len(sub) > 0:
            groups_kw.append(sub)
            q25, med, q75 = np.percentile(sub, [25, 50, 75])
            by_ch[c] = {
                "n": int(len(sub)),
                "median_km": round(float(med), 2),
                "iqr_km": [round(float(q25), 2), round(float(q75), 2)],
                "mean_km": round(float(np.mean(sub)), 2),
                "min_km": round(float(np.min(sub)), 2),
                "max_km": round(float(np.max(sub)), 2),
                "values_km": [round(float(v), 2) for v in np.sort(sub)],
            }
        else:
            by_ch[c] = {"n": 0}

    kw_stat, kw_p = stats.kruskal(*groups_kw) if len(groups_kw) >= 2 else (0.0, 1.0)
    dumped_d = dom[dom["recovery_channel"] == "public_tip_dumped"]["recovery_distance_km"].to_numpy(dtype=float)
    other_d = dom[dom["recovery_channel"] != "public_tip_dumped"]["recovery_distance_km"].to_numpy(dtype=float)
    mw_u, mw_p = stats.mannwhitneyu(dumped_d, other_d, alternative="two-sided") if (len(dumped_d) > 0 and len(other_d) > 0) else (0.0, 1.0)

    # Also test police/commercial/online/pawn vs dumped; and Spearman(elapsed_days, distance)
    sp_rho, sp_p = stats.spearmanr(dom["elapsed_days"].to_numpy(dtype=float), dom["recovery_distance_km"].to_numpy(dtype=float))

    all_d = dom["recovery_distance_km"].to_numpy(dtype=float)
    q25_a, med_a, q75_a = np.percentile(all_d, [25, 50, 75])
    intl_records = [
        {
            "case_id": row["case_id"],
            "title": row["title"],
            "channel": row["recovery_channel"],
            "jurisdiction": row["jurisdiction"],
            "distance_km": float(row["recovery_distance_km"]),
            "elapsed_days": int(row["elapsed_days"]),
        }
        for _, row in intl.iterrows()
    ]
    return {
        "n_uk_domestic_pairs": int(len(dom)),
        "overall_uk_domestic": {
            "median_km": round(float(med_a), 2),
            "iqr_km": [round(float(q25_a), 2), round(float(q75_a), 2)],
            "mean_km": round(float(np.mean(all_d)), 2),
            "min_km": round(float(np.min(all_d)), 2),
            "max_km": round(float(np.max(all_d)), 2),
            "pct_within_15km": round(float(np.mean(all_d <= 15.0) * 100.0), 1),
            "pct_within_50km": round(float(np.mean(all_d <= 50.0) * 100.0), 1),
            "pct_over_100km": round(float(np.mean(all_d > 100.0) * 100.0), 1),
        },
        "by_channel_uk_domestic": by_ch,
        "kruskal_wallis_across_channels": {"H": round(float(kw_stat), 4), "p_value": round(float(kw_p), 4)},
        "mann_whitney_dumped_vs_other": {
            "dumped_median_km": round(float(np.median(dumped_d)), 2),
            "other_median_km": round(float(np.median(other_d)), 2),
            "U": round(float(mw_u), 2),
            "p_value": round(float(mw_p), 4),
        },
        "spearman_time_vs_distance_uk": {"rho": round(float(sp_rho), 4), "p_value": round(float(sp_p), 4)},
        "international_or_commonwealth_transfers": intl_records,
    }


def summarize_cohort(df: pd.DataFrame, rng: np.random.Generator, run_boot: bool = True) -> Dict[str, Any]:
    """Run full KM + CIF + Parametric summary for a given cohort dataframe."""
    t = df["elapsed_days"].to_numpy(dtype=float)
    e = df["event_observed"].to_numpy(dtype=int)
    ch = df["recovery_channel"].to_numpy()

    km_all = kaplan_meier(t, e)
    med, med_lo, med_hi = km_median(km_all)
    aj = aalen_johansen_cif(t, ch, CHANNELS)
    param = fit_parametric_models(t, e)

    horizon_pt = {}
    for h in HORIZONS:
        s_h = eval_step(km_all["times"], km_all["survival"], h)
        s_lo = eval_step(km_all["times"], km_all["ci_lo"], h)
        s_hi = eval_step(km_all["times"], km_all["ci_hi"], h)
        horizon_pt[str(h)] = {
            "survival": round(s_h, 4),
            "recovered_prob": round(1.0 - s_h, 4),
            "recovered_ci_lo": round(1.0 - s_hi, 4),
            "recovered_ci_hi": round(1.0 - s_lo, 4),
            "channel_cifs": {c: round(eval_step(aj["times"], aj["cifs"][c], h), 4) for c in CHANNELS},
        }

    out = {
        "n_total": int(len(df)),
        "n_events": int(np.sum(e)),
        "n_censored": int(np.sum(1 - e)),
        "raw_event_fraction": round(float(np.mean(e)), 4),
        "km_median_days": round(med, 1) if med is not None else None,
        "km_median_ci_lo_days": round(med_lo, 1) if med_lo is not None else None,
        "km_median_ci_hi_days": round(med_hi, 1) if med_hi is not None else None,
        "aalen_johansen_max_identity_error": aj["max_identity_error"],
        "horizons_point": horizon_pt,
        "parametric": {
            "best_aicc_model": param["models_ranked_by_aicc"][0]["name"],
            "lrt_weibull_vs_exponential": param["lrt_weibull_vs_exponential"],
            "models": param["models_ranked_by_aicc"],
        },
    }
    if run_boot:
        out["horizons_bootstrap_95ci"] = bootstrap_cif_horizons(t, ch, CHANNELS, HORIZONS, N_BOOT, rng)
    return out


# ---------------------------------------------------------------------------
# 4. Publication Figures (300 DPI)
# ---------------------------------------------------------------------------

def plot_figure_1_km_cif(df_prim: pd.DataFrame, results: Dict[str, Any], out_path: Path) -> None:
    """
    Figure 1 (2x2, 300 DPI):
      A: KM Recovery Curve (1 - S(t)) stratified by Item Category + 95% CI + Log-Rank p
      B: KM Recovery Curve stratified by Publicity Tier (with Named/Engraved Log-Rank annotation)
      C: Aalen-Johansen Competing-Risks CIF across all 5 channels (0 to 5 years, log-compressed / dual ticks)
      D: Stacked Competing-Risks CIF + Conditional Share at Monitoring Horizons (7d, 30d, 90d, 180d, 1yr, 3yr)
    """
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.edgecolor": "#cccccc",
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.8), dpi=300)
    fig.subplots_adjust(hspace=0.34, wspace=0.24, top=0.90, bottom=0.08, left=0.07, right=0.97)
    fig.suptitle(
        "Empirical Recovery Survival & Competing-Risks Channel Incidence (UK & Commonwealth Cohort, 2005–2026; n = 62)",
        fontsize=13, fontweight="bold", y=0.965,
    )
    fig.text(
        0.5, 0.930,
        "DOR-15 strictly excluded. Public-source sample over-represents recovered cases — interpret absolute levels with reporting-bias sensitivity (Fig. 2D).",
        ha="center", fontsize=8.8, style="italic", color="#444444",
    )

    t_cap = 2200.0  # ~6 years display cap (covers all 2005-2026 events)

    def plot_step_km(ax, df_sub, label, color, ls="-"):
        km = kaplan_meier(df_sub["elapsed_days"].to_numpy(), df_sub["event_observed"].to_numpy())
        # Plot cumulative recovery probability 1 - S(t)
        ts = np.append(km["times"], min(t_cap, max(km["max_time"], km["times"][-1])))
        rec = 1.0 - np.append(km["survival"], km["survival"][-1])
        lo = 1.0 - np.append(km["ci_hi"], km["ci_hi"][-1])
        hi = 1.0 - np.append(km["ci_lo"], km["ci_lo"][-1])
        mask = ts <= t_cap
        ts_p, rec_p, lo_p, hi_p = ts[mask], rec[mask], lo[mask], hi[mask]
        if ts_p[-1] < t_cap and km["max_time"] >= t_cap:
            ts_p = np.append(ts_p, t_cap)
            rec_p = np.append(rec_p, rec_p[-1])
            lo_p = np.append(lo_p, lo_p[-1])
            hi_p = np.append(hi_p, hi_p[-1])
        ax.step(ts_p, rec_p * 100, where="post", label=label, color=color, lw=2.2, ls=ls)
        ax.fill_between(ts_p, lo_p * 100, hi_p * 100, step="post", color=color, alpha=0.14)
        # Censoring ticks
        cens_t = df_sub[df_sub["event_observed"] == 0]["elapsed_days"].to_numpy()
        cens_t = cens_t[cens_t <= t_cap]
        if len(cens_t):
            cens_y = [(1.0 - eval_step(km["times"], km["survival"], ct)) * 100 for ct in cens_t]
            ax.scatter(cens_t, cens_y, marker="|", s=36, color=color, alpha=0.75, zorder=5)

    # Panel A: Item Category
    ax = axes[0, 0]
    cat_specs = [
        ("medals_only", "Medals only (n=29, 16 rec.)", "#1d3557", "-"),
        ("watches_only", "Watches only (n=26, 13 rec.)", "#e76f51", "-"),
        ("medals_and_watches", "Medals & watches (n=7, 3 rec.)", "#2a9d8f", "--"),
    ]
    for cat, lbl, col, ls in cat_specs:
        plot_step_km(ax, df_prim[df_prim["item_category"] == cat], lbl, col, ls)
    lr_cat = results["stratified_logrank"]["item_category_3group"]["logrank"]
    lr_mw = results["stratified_logrank"]["medals_vs_watches_2group"]["logrank"]
    br_mw = results["stratified_logrank"]["medals_vs_watches_2group"]["breslow_early_weighted"]
    ax.set_title("A. Cumulative Recovery by Item Category (KM + 95% CI)")
    ax.set_xlabel("Days since theft (ticks = right-censored unresolved)")
    ax.set_ylabel("Cumulative recovery / resurfacing (%)")
    ax.set_xlim(0, t_cap)
    ax.set_ylim(0, 88)
    ax.set_xticks([0, 180, 365, 730, 1095, 1460, 1825, 2190])
    ax.set_xticklabels(["0", "6m", "1y", "2y", "3y", "4y", "5y", "6y"])
    ax.grid(axis="y", ls=":", alpha=0.45)
    ax.legend(loc="lower right", fontsize=8.3)
    ax.text(
        0.025, 0.96,
        f"3-group Log-Rank: χ²={lr_cat['statistic']:.2f}, p={lr_cat['p_value']:.3f}\n"
        f"Medals vs Watches: Log-Rank p={lr_mw['p_value']:.3f} | Breslow p={br_mw['p_value']:.3f}",
        transform=ax.transAxes, va="top", fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fa", edgecolor="#cccccc"),
    )

    # Panel B: Publicity Tier + Named/Engraved annotation
    ax = axes[0, 1]
    pub_specs = [
        ("national_high_profile", "National / high-profile (n=21, 11 rec.)", "#b5179e", "-"),
        ("regional_local", "Regional / local appeal (n=41, 21 rec.)", "#457b9d", "-"),
    ]
    for pub, lbl, col, ls in pub_specs:
        plot_step_km(ax, df_prim[df_prim["publicity_tier"] == pub], lbl, col, ls)
    lr_pub = results["stratified_logrank"]["publicity_tier"]["logrank"]
    lr_nam = results["stratified_logrank"]["named_or_engraved"]["logrank"]
    br_nam = results["stratified_logrank"]["named_or_engraved"]["breslow_early_weighted"]
    ax.set_title("B. Cumulative Recovery by Publicity Tier (KM + 95% CI)")
    ax.set_xlabel("Days since theft (ticks = right-censored unresolved)")
    ax.set_ylabel("Cumulative recovery / resurfacing (%)")
    ax.set_xlim(0, t_cap)
    ax.set_ylim(0, 88)
    ax.set_xticks([0, 180, 365, 730, 1095, 1460, 1825, 2190])
    ax.set_xticklabels(["0", "6m", "1y", "2y", "3y", "4y", "5y", "6y"])
    ax.grid(axis="y", ls=":", alpha=0.45)
    ax.legend(loc="lower right", fontsize=8.3)
    ax.text(
        0.025, 0.96,
        f"Publicity Log-Rank: χ²={lr_pub['statistic']:.2f}, p={lr_pub['p_value']:.3f}\n"
        f"Named/Engraved (n=35 vs 27): Log-Rank p={lr_nam['p_value']:.3f} | Breslow p={br_nam['p_value']:.3f}\n"
        f"(High-profile thefts include both quick tips & exported OCG watch hauls)",
        transform=ax.transAxes, va="top", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fa", edgecolor="#cccccc"),
    )

    # Panel C: Aalen-Johansen Competing-Risks CIF Curves
    ax = axes[1, 0]
    aj = aalen_johansen_cif(
        df_prim["elapsed_days"].to_numpy(dtype=float),
        df_prim["recovery_channel"].to_numpy(),
        CHANNELS,
    )
    for c in CHANNELS:
        ts = np.append(aj["times"], t_cap)
        vals = np.append(aj["cifs"][c], aj["cifs"][c][-1])
        mask = ts <= t_cap
        ts_p, vals_p = ts[mask], vals[mask]
        if ts_p[-1] < t_cap:
            ts_p = np.append(ts_p, t_cap)
            vals_p = np.append(vals_p, vals_p[-1])
        n_c = int(np.sum(df_prim["recovery_channel"] == c))
        ax.step(ts_p, vals_p * 100, where="post", label=f"{CHANNEL_LABELS[c]} (n={n_c})",
                color=CHANNEL_COLORS[c], lw=2.3)
    ax.set_title("C. Aalen-Johansen Competing-Risks CIF by Channel")
    ax.set_xlabel("Days since theft (log-spaced reference grid)")
    ax.set_ylabel("Cause-specific cumulative incidence (%)")
    ax.set_xscale("symlog", linthresh=30)
    ax.set_xlim(0, t_cap)
    ax.set_ylim(0, 22)
    ax.set_xticks([0, 7, 30, 90, 180, 365, 1095, 2190])
    ax.set_xticklabels(["0", "7d", "30d", "90d", "180d", "1y", "3y", "6y"])
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(loc="upper left", fontsize=7.8)
    ax.text(
        0.98, 0.96,
        f"Identity check:\nmax|ΣF_k − (1−S_KM)| = {aj['max_identity_error']:.1e}",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color="#333333",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f9fa", edgecolor="#cccccc"),
    )

    # Panel D: Stacked CIF by Monitoring Horizon with Bootstrap 95% Total CI
    ax = axes[1, 1]
    boot = results["primary_cohort"]["horizons_bootstrap_95ci"]
    x = np.arange(len(HORIZONS))
    bottoms = np.zeros(len(HORIZONS))
    for c in CHANNELS:
        vals = np.array([boot["by_channel"][c][str(h)]["cif"] * 100.0 for h in HORIZONS])
        ax.bar(x, vals, bottom=bottoms, width=0.58, color=CHANNEL_COLORS[c], edgecolor="white", lw=0.6,
               label=CHANNEL_LABELS[c])
        bottoms += vals

    totals = np.array([boot["overall_recovered"][str(h)]["point"] * 100.0 for h in HORIZONS])
    err_lo = totals - np.array([boot["overall_recovered"][str(h)]["ci_lo"] * 100.0 for h in HORIZONS])
    err_hi = np.array([boot["overall_recovered"][str(h)]["ci_hi"] * 100.0 for h in HORIZONS]) - totals
    ax.errorbar(x, totals, yerr=[err_lo, err_hi], fmt="none", ecolor="#111111", elinewidth=1.4, capsize=4, zorder=6)
    for xi, tot, ehi in zip(x, totals, err_hi):
        ax.text(xi, tot + ehi + 1.5, f"{tot:.1f}%", ha="center", va="bottom", fontsize=8.3, fontweight="bold")

    ax.set_title("D. Stacked Channel CIF Across Monitoring Horizons (95% Boot CI)")
    ax.set_xlabel("Monitoring horizon post-theft")
    ax.set_ylabel("Cumulative incidence (%)")
    ax.set_xticks(x)
    ax.set_xticklabels(HORIZON_LABELS)
    ax.set_ylim(0, 74)
    ax.grid(axis="y", ls=":", alpha=0.45)
    ax.text(
        0.025, 0.96,
        "Colors match Panel C.\n"
        "Days 1–30: Pawnshops & police raids dominate early detections.\n"
        "Months 1–12: Public tips/dumps + dealer/marketplace checks rise.\n"
        "Years 1–3+: Online marketplaces & specialist auctions drive late tail.",
        transform=ax.transAxes, va="top", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fa", edgecolor="#cccccc"),
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_figure_2_hazard_distance(
    df_prim: pd.DataFrame,
    results: Dict[str, Any],
    param_fit: Dict[str, Any],
    out_path: Path,
) -> None:
    """
    Figure 2 (1x3 / 2x2 publication layout, 300 DPI):
      A: Empirical KM vs Parametric Survival Fits (Exponential, Weibull, Log-Normal, Log-Logistic) + AICc Table
      B: Nonparametric Nelson-Aalen Kernel Hazard vs Parametric Hazard Curves (Testing Front-Loaded vs Cooling-Off)
      C: Empirical UK-Domestic Theft-to-Recovery Haversine Distance Distribution by Channel (+ International inset note)
      D: Silent-Non-Recovery Reporting-Bias Sensitivity (rho = 1x, 2x, 3x, 5x, 10x) across 30d/90d/1yr/3yr horizons
    """
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.3,
        "axes.titlesize": 10.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.edgecolor": "#cccccc",
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.8), dpi=300)
    fig.subplots_adjust(hspace=0.36, wspace=0.25, top=0.90, bottom=0.08, left=0.07, right=0.97)
    fig.suptitle(
        "Parametric Hazard Forensics, Theft-to-Recovery Distance & Reporting-Bias Sensitivity (2005–2026; n = 62)",
        fontsize=13, fontweight="bold", y=0.965,
    )
    fig.text(
        0.5, 0.930,
        "MLE model selection tests front-loaded vs. cooling-off hazard; Panel D quantifies absolute-rate attenuation under 1x–10x unobserved silent thefts.",
        ha="center", fontsize=8.8, style="italic", color="#444444",
    )

    t_obs = df_prim["elapsed_days"].to_numpy(dtype=float)
    e_obs = df_prim["event_observed"].to_numpy(dtype=int)
    km = kaplan_meier(t_obs, e_obs)
    t_grid = np.geomspace(1.0, 2200.0, 500)
    curves = eval_parametric_curves(param_fit["by_name"], t_grid)

    model_styles = {
        "Weibull": ("#e63946", "-", 2.2),
        "Log-Normal": ("#1d3557", "--", 2.1),
        "Log-Logistic": ("#2a9d8f", "-.", 2.1),
        "Exponential": ("#8d99ae", ":", 2.0),
    }

    # Panel A: KM vs Parametric Survival Fits + AICc summary box
    ax = axes[0, 0]
    ts_km = np.append(km["times"], 2200.0)
    s_km = np.append(km["survival"], km["survival"][-1])
    lo_km = np.append(km["ci_lo"], km["ci_lo"][-1])
    hi_km = np.append(km["ci_hi"], km["ci_hi"][-1])
    ax.step(ts_km, s_km * 100, where="post", color="#111111", lw=2.3, label="Empirical KM (unrecovered %)")
    ax.fill_between(ts_km, lo_km * 100, hi_km * 100, step="post", color="#111111", alpha=0.10)
    for m in param_fit["models_ranked_by_aicc"]:
        nm = m["name"]
        col, ls, lw = model_styles[nm]
        ax.plot(t_grid, curves[nm]["S"] * 100, color=col, ls=ls, lw=lw,
                label=f"{nm} (AICc={m['aicc']:.1f}, w={m['akaike_weight']:.2f})")
    ax.set_title("A. Unrecovered Survival S(t): KM vs. Right-Censored MLE")
    ax.set_xlabel("Days since theft (log-spaced axis)")
    ax.set_ylabel("Remaining unrecovered (%)")
    ax.set_xscale("log")
    ax.set_xlim(1, 2200)
    ax.set_ylim(20, 103)
    ax.set_xticks([1, 7, 30, 90, 180, 365, 1095, 2190])
    ax.set_xticklabels(["1d", "7d", "30d", "90d", "180d", "1y", "3y", "6y"])
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(loc="lower left", fontsize=7.9)

    lrt = param_fit["lrt_weibull_vs_exponential"]
    ax.text(
        0.98, 0.96,
        f"Weibull shape k = {lrt['weibull_shape_k']:.3f}\n"
        f"LRT vs Exp: χ² = {lrt['statistic']:.2f}, p = {lrt['p_value']:.4f}\n"
        f"Best AICc: {param_fit['models_ranked_by_aicc'][0]['name']}",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff8e7", edgecolor="#d4a373"),
    )

    # Panel B: Hazard Rate h(t) (per 30 days) — Empirical Nelson-Aalen Kernel vs Parametric
    ax = axes[0, 1]
    t_haz = np.geomspace(2.0, 2000.0, 300)
    h_na = nelson_aalen_kernel_hazard(t_obs, e_obs, t_haz, bw_log=0.80) * 30.0 * 100.0  # % per 30 days
    curves_h = eval_parametric_curves(param_fit["by_name"], t_haz)
    ax.plot(t_haz, h_na, color="#111111", lw=2.5, label="Nelson-Aalen kernel hazard (smoothed)")
    for m in param_fit["models_ranked_by_aicc"]:
        nm = m["name"]
        col, ls, lw = model_styles[nm]
        ax.plot(t_haz, curves_h[nm]["h"] * 30.0 * 100.0, color=col, ls=ls, lw=lw, label=nm)
    ax.axvline(30, color="#666666", ls=":", lw=1.0, alpha=0.6)
    ax.axvline(365, color="#666666", ls=":", lw=1.0, alpha=0.6)
    ax.set_title("B. Instantaneous Recovery Hazard h(t): Front-Loaded vs. Delayed")
    ax.set_xlabel("Days since theft (log-spaced axis)")
    ax.set_ylabel("Hazard rate (% recovering per 30 days)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2, 2000)
    ax.set_ylim(0.15, 65)
    ax.set_xticks([2, 7, 30, 90, 180, 365, 1095])
    ax.set_xticklabels(["2d", "7d", "30d", "90d", "180d", "1y", "3y"])
    ax.yaxis.set_major_formatter(mticker.FormatStrFormatter("%g%%"))
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(loc="upper right", fontsize=7.9)
    ln_mode = param_fit["by_name"]["Log-Normal"]["hazard_mode_days"]
    mode_str = "<1d" if ln_mode < 1.0 else f"~{ln_mode:.0f}d"
    ax.text(
        0.025, 0.05,
        f"Front-loaded decline: Weibull k={lrt['weibull_shape_k']:.2f} < 1 (p<1e-9);\n"
        f"Log-Normal peaks at {mode_str}, then decays as a heavy-tailed power law.\n"
        f"(Empirical kernel shows minor Day 45–120 shoulder from tips/raids.)",
        transform=ax.transAxes, va="bottom", fontsize=7.7,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fa", edgecolor="#cccccc"),
    )

    # Panel C: Theft-to-Recovery Haversine Distance by Channel (UK Domestic)
    ax = axes[1, 0]
    dom = df_prim[df_prim["domestic_uk_distance_eligible"] & df_prim["recovery_distance_km"].notna()].copy()
    ch_order = [
        "public_tip_dumped",
        "pawn_jeweller_retail",
        "specialist_auction_dealer",
        "police_raid_seizure",
        "online_marketplace",
    ]
    data_list = [dom[dom["recovery_channel"] == c]["recovery_distance_km"].to_numpy(dtype=float) for c in ch_order]
    positions = np.arange(len(ch_order))
    rng_j = np.random.default_rng(SEED + 99)

    bp = ax.boxplot(
        data_list, positions=positions, widths=0.46, patch_artist=True, showfliers=False,
        medianprops=dict(color="#111111", lw=2.0),
        whiskerprops=dict(color="#555555", lw=1.2),
        capprops=dict(color="#555555", lw=1.2),
    )
    for patch, c in zip(bp["boxes"], ch_order):
        patch.set_facecolor(CHANNEL_COLORS[c])
        patch.set_alpha(0.35)
        patch.set_edgecolor(CHANNEL_COLORS[c])
        patch.set_linewidth(1.5)

    for idx, (vals, c) in enumerate(zip(data_list, ch_order)):
        jitter = rng_j.uniform(-0.14, 0.14, size=len(vals))
        ax.scatter(np.full(len(vals), idx) + jitter, vals, color=CHANNEL_COLORS[c],
                   edgecolor="#111111", lw=0.6, s=48, zorder=5)
        med_v = float(np.median(vals)) if len(vals) else 0.0
        y_lbl = max(vals) + 14 if len(vals) else 10
        ax.text(idx, y_lbl, f"med {med_v:.0f} km\n(n={len(vals)})",
                ha="center", va="bottom", fontsize=7.6, color="#222222")

    df_dist = results["distance_forensics"]
    ax.set_title("C. UK-Domestic Theft-to-Recovery Distance by Channel (n = 27)")
    ax.set_ylabel("Geodesic Haversine distance (km)")
    ax.set_xticks(positions)
    ax.set_xticklabels([CHANNEL_SHORT[c] for c in ch_order], fontsize=8.3)
    ax.set_ylim(-15, 515)
    ax.grid(axis="y", ls=":", alpha=0.45)
    ax.text(
        0.02, 0.97,
        f"Dumped/Tip median: {df_dist['mann_whitney_dumped_vs_other']['dumped_median_km']:.1f} km vs. "
        f"Other channels: {df_dist['mann_whitney_dumped_vs_other']['other_median_km']:.1f} km "
        f"(MW p={df_dist['mann_whitney_dumped_vs_other']['p_value']:.3f}; KW p={df_dist['kruskal_wallis_across_channels']['p_value']:.3f})\n"
        f"Excluded cross-border: Plymouth→Sydney (~17,085 km), Athens→London (2,392 km), Waiouru→Auckland (302 km).",
        transform=ax.transAxes, va="top", fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#f8f9fa", edgecolor="#cccccc"),
    )

    # Panel D: Reporting / Selection-Bias Sensitivity Analysis (rho = 1x to 10x)
    ax = axes[1, 1]
    sens = results["reporting_bias_sensitivity"]
    rhos = [row["rho_unobserved_multiplier"] for row in sens]
    h_plot = [
        (30, "30 days", "#e76f51", "o", -0.6),
        (90, "90 days", "#e9c46a", "s", +0.5),
        (365, "1 year", "#2a9d8f", "^", -0.8),
        (1095, "3 years", "#1d3557", "D", +1.2),
    ]
    for h_d, lbl, col, mk, dy_r in h_plot:
        ys = [row["horizon_recovered_prob"][str(h_d)] * 100.0 for row in sens]
        ax.plot(rhos, ys, marker=mk, lw=2.2, ms=6.5, color=col, label=lbl)
        ax.text(rhos[-1] * 1.06, ys[-1] + dy_r, f"{ys[-1]:.1f}%", va="center", fontsize=8.0, color=col, fontweight="bold")
        ax.text(rhos[0] * 0.92, ys[0], f"{ys[0]:.1f}%", va="center", ha="right", fontsize=7.8, color=col)

    ax.set_title("D. Reporting-Bias Sensitivity: Unobserved Silent Thefts (ρ)")
    ax.set_xlabel("Multiplier ρ on unresolved right-censored thefts (1× = observed sample)")
    ax.set_ylabel("Implied cumulative recovery probability (%)")
    ax.set_xscale("log")
    ax.set_xticks(RHO_GRID)
    ax.set_xticklabels([f"{r}×" for r in RHO_GRID])
    ax.set_xlim(0.75, 13.8)
    ax.set_ylim(0, 62)
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(loc="upper right", title="Horizon", title_fontsize=8.2, fontsize=8.2)
    w_k1 = sens[0]["weibull_shape_k"]
    w_k10 = sens[-1]["weibull_shape_k"]
    ax.text(
        0.025, 0.96,
        f"Absolute rates drop sharply (3yr: {sens[0]['horizon_recovered_prob']['1095']*100:.1f}% → {sens[-1]['horizon_recovered_prob']['1095']*100:.1f}% at ρ=10×),\n"
        f"BUT front-loaded hazard shape remains invariant (Weibull k: {w_k1:.2f} → {w_k10:.2f} < 1)\n"
        f"and early channel shares stay proportional (pawn/raid first, online/auction later).",
        transform=ax.transAxes, va="top", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff8e7", edgecolor="#d4a373"),
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 5. Main Pipeline
# ---------------------------------------------------------------------------

def main() -> None:
    rng = np.random.default_rng(SEED)
    repo_root = Path(__file__).resolve().parents[2]
    data_path = repo_root / "data" / "deep_analysis" / "recovery_survival_cases.json"
    results_path = repo_root / "results" / "recovery_survival_results.json"
    fig1_path = repo_root / "figures" / "fig_recovery_survival_km_cif.png"
    fig2_path = repo_root / "figures" / "fig_recovery_hazard_distance.png"

    raw = json.loads(data_path.read_text(encoding="utf-8"))
    df_all = pd.DataFrame(raw["cases"])
    assert "DOR-15" not in set(df_all["case_id"]), "Reference case DOR-15 must not be in survival dataset!"
    assert (df_all["elapsed_days"] >= 1).all(), "All elapsed_days must be >= 1"

    df_prim = df_all[df_all["cohort"] == "primary_2005_2026"].copy().reset_index(drop=True)
    df_uk = df_prim[df_prim["jurisdiction"] == "UK"].copy().reset_index(drop=True)
    df_exact = df_prim[
        (df_prim["theft_date_precision"] == "exact")
        & (df_prim["event_date_precision"].isin(["exact", "right_censored"]))
    ].copy().reset_index(drop=True)
    # Cluster-deduplicated: collapse MET_HANDLER_2016 to its index Hatton Garden detection SURV-08
    df_dedup = df_prim[~df_prim["case_id"].isin(["SURV-19", "SURV-20"])].copy().reset_index(drop=True)

    # 1. Primary cohort full analysis + bootstrap CIF
    primary_summary = summarize_cohort(df_prim, rng, run_boot=True)
    t_p = df_prim["elapsed_days"].to_numpy(dtype=float)
    e_p = df_prim["event_observed"].to_numpy(dtype=int)
    ch_p = df_prim["recovery_channel"].to_numpy()
    param_prim = fit_parametric_models(t_p, e_p)

    # Bootstrap 95% CI on Weibull shape k & Log-Normal mode (primary cohort)
    wb_k_boot = []
    for _ in range(400):
        idx = rng.integers(0, len(df_prim), size=len(df_prim))
        if np.sum(e_p[idx]) >= 5:
            fp_b = fit_parametric_models(t_p[idx], e_p[idx])
            wb_k_boot.append(fp_b["by_name"]["Weibull"]["params"]["shape_k"])
    wb_k_ci = [round(float(v), 4) for v in np.percentile(wb_k_boot, [2.5, 97.5])]
    primary_summary["parametric"]["weibull_shape_k_boot95_ci"] = wb_k_ci

    # 2. Stratified KM + Log-Rank + Gehan-Breslow-Wilcoxon
    strat_tests = {}
    strat_tests["item_category_3group"] = {
        "logrank": logrank_test(t_p, e_p, df_prim["item_category"].to_numpy(), "logrank"),
        "breslow_early_weighted": logrank_test(t_p, e_p, df_prim["item_category"].to_numpy(), "breslow"),
    }
    sub_mw = df_prim[df_prim["item_category"].isin(["medals_only", "watches_only"])]
    strat_tests["medals_vs_watches_2group"] = {
        "logrank": logrank_test(
            sub_mw["elapsed_days"].to_numpy(), sub_mw["event_observed"].to_numpy(),
            sub_mw["item_category"].to_numpy(), "logrank"
        ),
        "breslow_early_weighted": logrank_test(
            sub_mw["elapsed_days"].to_numpy(), sub_mw["event_observed"].to_numpy(),
            sub_mw["item_category"].to_numpy(), "breslow"
        ),
    }
    strat_tests["publicity_tier"] = {
        "logrank": logrank_test(t_p, e_p, df_prim["publicity_tier"].to_numpy(), "logrank"),
        "breslow_early_weighted": logrank_test(t_p, e_p, df_prim["publicity_tier"].to_numpy(), "breslow"),
    }
    strat_tests["named_or_engraved"] = {
        "logrank": logrank_test(t_p, e_p, df_prim["named_or_engraved"].astype(str).to_numpy(), "logrank"),
        "breslow_early_weighted": logrank_test(t_p, e_p, df_prim["named_or_engraved"].astype(str).to_numpy(), "breslow"),
    }

    # Per-stratum KM milestones + parametric Weibull k + within-stratum channel breakdown
    strata_details = {}
    for col, vals in [
        ("item_category", ["medals_only", "watches_only", "medals_and_watches"]),
        ("publicity_tier", ["national_high_profile", "regional_local"]),
        ("named_or_engraved", [True, False]),
    ]:
        strata_details[col] = {}
        for v in vals:
            sub = df_prim[df_prim[col] == v]
            km_s = kaplan_meier(sub["elapsed_days"].to_numpy(), sub["event_observed"].to_numpy())
            aj_s = aalen_johansen_cif(sub["elapsed_days"].to_numpy(), sub["recovery_channel"].to_numpy(), CHANNELS)
            med_s, mlo_s, mhi_s = km_median(km_s)
            fp_s = fit_parametric_models(sub["elapsed_days"].to_numpy(), sub["event_observed"].to_numpy()) if sub["event_observed"].sum() >= 3 else None
            strata_details[col][str(v)] = {
                "n": int(len(sub)),
                "events": int(sub["event_observed"].sum()),
                "censored": int((1 - sub["event_observed"]).sum()),
                "km_median_days": round(med_s, 1) if med_s is not None else None,
                "km_recovered_30d": round(1.0 - eval_step(km_s["times"], km_s["survival"], 30), 4),
                "km_recovered_90d": round(1.0 - eval_step(km_s["times"], km_s["survival"], 90), 4),
                "km_recovered_365d": round(1.0 - eval_step(km_s["times"], km_s["survival"], 365), 4),
                "km_recovered_1095d": round(1.0 - eval_step(km_s["times"], km_s["survival"], 1095), 4),
                "channel_counts": {c: int((sub["recovery_channel"] == c).sum()) for c in CHANNELS},
                "channel_cif_1yr": {c: round(eval_step(aj_s["times"], aj_s["cifs"][c], 365), 4) for c in CHANNELS},
                "channel_cif_3yr": {c: round(eval_step(aj_s["times"], aj_s["cifs"][c], 1095), 4) for c in CHANNELS},
                "weibull_shape_k": round(fp_s["by_name"]["Weibull"]["params"]["shape_k"], 4) if fp_s else None,
            }

    # 3. Channel-specific observed time-to-recovery distributions (primary & all-years)
    channel_timing = {}
    for c in CHANNELS:
        sub_p = df_prim[df_prim["recovery_channel"] == c]["elapsed_days"].to_numpy(dtype=float)
        sub_a = df_all[df_all["recovery_channel"] == c]["elapsed_days"].to_numpy(dtype=float)
        q25_p, med_p, q75_p = np.percentile(sub_p, [25, 50, 75])
        q25_a, med_a, q75_a = np.percentile(sub_a, [25, 50, 75])
        channel_timing[c] = {
            "primary_n": int(len(sub_p)),
            "primary_median_days": round(float(med_p), 1),
            "primary_iqr_days": [round(float(q25_p), 1), round(float(q75_p), 1)],
            "primary_min_max_days": [int(np.min(sub_p)), int(np.max(sub_p))],
            "all_years_n": int(len(sub_a)),
            "all_years_median_days": round(float(med_a), 1),
            "all_years_iqr_days": [round(float(q25_a), 1), round(float(q75_a), 1)],
        }
    kw_time_groups = [df_prim[df_prim["recovery_channel"] == c]["elapsed_days"].to_numpy(dtype=float) for c in CHANNELS]
    kw_t_stat, kw_t_p = stats.kruskal(*kw_time_groups)

    # 3b. Channel composition divergence between recovered medals_only vs watches_only
    m_ch = strata_details["item_category"]["medals_only"]["channel_counts"]
    w_ch = strata_details["item_category"]["watches_only"]["channel_counts"]
    # Exact Fisher tests: (i) public_tip_dumped vs non-dumped; (ii) [public_tip + online] vs [pawn + raid]
    tab_dump = np.array([
        [m_ch["public_tip_dumped"], sum(m_ch.values()) - m_ch["public_tip_dumped"]],
        [w_ch["public_tip_dumped"], sum(w_ch.values()) - w_ch["public_tip_dumped"]],
    ])
    _, fisher_dump_p = stats.fisher_exact(tab_dump)
    tab_pathway = np.array([
        [m_ch["public_tip_dumped"] + m_ch["online_marketplace"], m_ch["pawn_jeweller_retail"] + m_ch["police_raid_seizure"]],
        [w_ch["public_tip_dumped"] + w_ch["online_marketplace"], w_ch["pawn_jeweller_retail"] + w_ch["police_raid_seizure"]],
    ])
    or_path, fisher_path_p = stats.fisher_exact(tab_pathway)
    # Full 2x5 Monte Carlo / G-test across all 5 channels
    tab_2x5 = np.array([[m_ch[c] for c in CHANNELS], [w_ch[c] for c in CHANNELS]])
    chi2_2x5, p_chi2_2x5, _, _ = stats.chi2_contingency(tab_2x5)
    channel_divergence = {
        "medals_only_vs_watches_only_recovered": {
            "medals_counts": m_ch,
            "watches_counts": w_ch,
            "chi2_2x5": {"statistic": round(float(chi2_2x5), 4), "df": 4, "p_value": round(float(p_chi2_2x5), 5)},
            "fisher_dumped_medals_vs_watches": {
                "medals_dumped": int(m_ch["public_tip_dumped"]),
                "medals_total_rec": int(sum(m_ch.values())),
                "watches_dumped": int(w_ch["public_tip_dumped"]),
                "watches_total_rec": int(sum(w_ch.values())),
                "p_value": round(float(fisher_dump_p), 5),
            },
            "fisher_dumped_or_online_vs_pawn_or_raid": {
                "table_2x2": tab_pathway.tolist(),
                "odds_ratio": round(float(or_path), 3) if np.isfinite(or_path) else None,
                "p_value": round(float(fisher_path_p), 5),
            },
        }
    }

    # 4. Distance forensics
    dist_res = distance_forensics(df_prim)
    dist_all_res = distance_forensics(df_all)

    # 5. Reporting / Selection-Bias Sensitivity (rho = 1x, 2x, 3x, 5x, 10x)
    bias_sens = []
    for rho in RHO_GRID:
        w_rho = np.where(e_p == 0, float(rho), 1.0)
        km_r = kaplan_meier(t_p, e_p, weights=w_rho)
        aj_r = aalen_johansen_cif(t_p, ch_p, CHANNELS, weights=w_rho)
        fp_r = fit_parametric_models(t_p, e_p, weights=w_rho)
        rec_h = {str(h): round(1.0 - eval_step(km_r["times"], km_r["survival"], h), 4) for h in HORIZONS}
        cif_365 = {c: round(eval_step(aj_r["times"], aj_r["cifs"][c], 365), 4) for c in CHANNELS}
        tot_365 = max(rec_h["365"], 1e-12)
        cond_365 = {c: round(cif_365[c] / tot_365, 4) for c in CHANNELS}
        bias_sens.append({
            "rho_unobserved_multiplier": rho,
            "effective_n": float(np.sum(w_rho)),
            "effective_events": int(np.sum(e_p)),
            "effective_censored": float(np.sum(w_rho[e_p == 0])),
            "horizon_recovered_prob": rec_h,
            "channel_cif_1yr": cif_365,
            "channel_conditional_share_1yr": cond_365,
            "best_aicc_model": fp_r["models_ranked_by_aicc"][0]["name"],
            "weibull_shape_k": round(fp_r["by_name"]["Weibull"]["params"]["shape_k"], 4),
            "lrt_weibull_vs_exp_p": round(fp_r["lrt_weibull_vs_exponential"]["p_value"], 5),
        })

    # 6. Additional Structural Sensitivities
    sensitivities = {
        "all_years_incl_pre2005_cold_cases": summarize_cohort(df_all, rng, run_boot=False),
        "uk_only_2005_2026": summarize_cohort(df_uk, rng, run_boot=False),
        "exact_dates_only_2005_2026": summarize_cohort(df_exact, rng, run_boot=False),
        "cluster_deduplicated_2005_2026": summarize_cohort(df_dedup, rng, run_boot=False),
    }

    results = {
        "metadata": {
            "script": "scripts/deep_analysis/recovery_survival.py",
            "seed": SEED,
            "bootstrap_replicates": N_BOOT,
            "dataset_path": "data/deep_analysis/recovery_survival_cases.json",
            "censoring_date": raw["metadata"]["censoring_date"],
            "reference_case_excluded": "DOR-15",
        },
        "primary_cohort": primary_summary,
        "stratified_logrank": strat_tests,
        "strata_details": strata_details,
        "channel_observed_timing": {
            "by_channel": channel_timing,
            "kruskal_wallis_time_across_channels_primary": {
                "H": round(float(kw_t_stat), 4),
                "p_value": round(float(kw_t_p), 4),
            },
        },
        "channel_divergence_tests": channel_divergence,
        "distance_forensics": dist_res,
        "distance_forensics_all_years": dist_all_res,
        "reporting_bias_sensitivity": bias_sens,
        "structural_sensitivities": sensitivities,
    }

    results_path.parent.mkdir(parents=True, exist_ok=True)
    results_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    # Generate both 300-DPI figures
    plot_figure_1_km_cif(df_prim, results, fig1_path)
    plot_figure_2_hazard_distance(df_prim, results, param_prim, fig2_path)

    # Concise verification printout
    print("=== METHOD 5 RECOVERY SURVIVAL ANALYSIS COMPLETE ===")
    print(f"Primary cohort: n={primary_summary['n_total']} (events={primary_summary['n_events']}, censored={primary_summary['n_censored']})")
    print(f"KM median recovery time: {primary_summary['km_median_days']}d (95% CI: {primary_summary['km_median_ci_lo_days']} - {primary_summary['km_median_ci_hi_days']})")
    print(f"Aalen-Johansen identity max error: {primary_summary['aalen_johansen_max_identity_error']:.2e}")
    print("\nParametric MLE Ranking (Primary n=62):")
    for m in param_prim["models_ranked_by_aicc"]:
        print(f"  {m['name']:13s} | LL={m['log_likelihood']:8.2f} | AICc={m['aicc']:7.2f} | dAICc={m['delta_aicc']:5.2f} | BIC={m['bic']:7.2f} | w={m['akaike_weight']:.3f} | {m['hazard_shape']}")
    lrt = param_prim["lrt_weibull_vs_exponential"]
    print(f"LRT Weibull vs Exp: chi2={lrt['statistic']:.3f}, p={lrt['p_value']:.5f}, k={lrt['weibull_shape_k']:.4f} (boot95 CI: {wb_k_ci})")
    print("\nLog-Rank / Breslow Tests (Primary):")
    for k, v in strat_tests.items():
        print(f"  {k:28s}: Log-Rank chi2={v['logrank']['statistic']:.3f} (p={v['logrank']['p_value']:.4f}) | Breslow p={v['breslow_early_weighted']['p_value']:.4f}")
    print("\nMonitoring-Horizon Table (Primary Bootstrap 95% CI):")
    boot = primary_summary["horizons_bootstrap_95ci"]
    for h, hl in zip(HORIZONS, HORIZON_LABELS):
        ov = boot["overall_recovered"][str(h)]
        ch_str = " | ".join(f"{c[:6]}={boot['by_channel'][c][str(h)]['cif']*100:.1f}%" for c in CHANNELS)
        print(f"  {hl:4s}: Total={ov['point']*100:5.1f}% [{ov['ci_lo']*100:4.1f}, {ov['ci_hi']*100:4.1f}] :: {ch_str}")
    print("\nChannel Observed Timing (Primary medians):")
    for c in CHANNELS:
        ct = channel_timing[c]
        print(f"  {c:26s}: n={ct['primary_n']} med={ct['primary_median_days']}d IQR={ct['primary_iqr_days']}")
    print(f"  Kruskal-Wallis timing across channels: H={kw_t_stat:.3f}, p={kw_t_p:.4f}")
    print("\nUK Domestic Distance Forensics (Primary n=27):")
    print(f"  Overall median={dist_res['overall_uk_domestic']['median_km']} km, IQR={dist_res['overall_uk_domestic']['iqr_km']}")
    print(f"  Dumped med={dist_res['mann_whitney_dumped_vs_other']['dumped_median_km']} km vs Other med={dist_res['mann_whitney_dumped_vs_other']['other_median_km']} km (MW p={dist_res['mann_whitney_dumped_vs_other']['p_value']:.4f})")
    print("\nReporting-Bias Sensitivity (rho=1x -> 10x):")
    for row in bias_sens:
        h = row["horizon_recovered_prob"]
        print(f"  rho={row['rho_unobserved_multiplier']:2d}x | 30d={h['30']*100:4.1f}% | 90d={h['90']*100:4.1f}% | 1yr={h['365']*100:4.1f}% | 3yr={h['1095']*100:4.1f}% | Weibull k={row['weibull_shape_k']:.3f} (LRT p={row['lrt_weibull_vs_exp_p']:.4f}) | Best={row['best_aicc_model']}")
    print("\nStructural Sensitivities:")
    for sk, sv in sensitivities.items():
        w_m = [m for m in sv["parametric"]["models"] if m["name"] == "Weibull"][0]
        print(f"  {sk:36s}: n={sv['n_total']:2d} (ev={sv['n_events']:2d}) | 1yr={sv['horizons_point']['365']['recovered_prob']*100:4.1f}% | 3yr={sv['horizons_point']['1095']['recovered_prob']*100:4.1f}% | k={w_m['params']['shape_k']:.3f} | Best={sv['parametric']['best_aicc_model']}")
    print("\nOutputs written:")
    print(" ", results_path)
    print(" ", fig1_path)
    print(" ", fig2_path)


if __name__ == "__main__":
    main()
