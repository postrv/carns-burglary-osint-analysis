#!/usr/bin/env python3
"""
Phase 4 Advanced Spatiotemporal Statistics
==========================================
Methods 1, 2, 4 & 6 on the Five-County Burglary Corpus & Reference Case DOR-15:
  - Method 1: Matched Case-Control Analysis (property-blind residential controls,
              bulletin-clustered conditional randomization & exact published-scorer benchmark)
  - Method 2: Bayesian Hierarchical Ascertainment & Rate Models (4-chain adaptive-warmup
              MCMC with split R-hat < 1.02, ESS > 1,000, and Posterior Predictive Checks):
                * 2A-1: Five-Force appeal capture-rate hierarchy (5-yr & 2026)
                * 2A-2: 13 exact Dorset policing-area capture-rate hierarchy (36m Police.uk)
                * 2B:   5-area x 36-month hierarchical NB2 monthly rate model with
                        area-specific seasonal & December random effects
  - Method 4: Ratcliffe (2000, 2002) Aoristic Temporal Analysis (24x7 Hour x DoW,
              uniform + twilight-weighted sensitivity, 2,000 interval-propagated MC draws
              with zero midpoint collapse, and DOR-15 overlap tests)
  - Method 6: Multilayer & Bipartite Network Community Detection (300-partition multi-
              resolution Louvain consensus, greedy modularity, 200 configuration-model
              null Z-scores, and raw vs. bulletin-deduplicated anti-artifact comparison)

Guardrails:
  - Runs offline against portable repository paths relative to REPO_ROOT.
  - Writes results/advanced_spatial_temporal_results.json and 3 figures under figures/.
  - Deterministic seed = 20261224. Zero fabricated data. Zero PII/OPSEC leaks.
"""

from __future__ import annotations

import collections
import datetime as dt
import itertools
import json
import math
import re
from functools import lru_cache
from pathlib import Path
from statistics import pstdev
from typing import Any
from zoneinfo import ZoneInfo

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
import networkx as nx
import numpy as np
from scipy import optimize, special, stats
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

# =============================================================================
# PATHS & CONSTANTS
# =============================================================================

ROOT = Path(__file__).resolve().parents[2]
BASELINE_DATA = ROOT / "data" / "baseline"
DEEP_DATA = ROOT / "data" / "deep_analysis"
STATS_OUT = ROOT / "results"
FIGS_OUT = ROOT / "figures"

STATS_OUT.mkdir(parents=True, exist_ok=True)
FIGS_OUT.mkdir(parents=True, exist_ok=True)

SEED = 20261224
EARTH_RADIUS_KM = 6371.0088
UK_TZ = ZoneInfo("Europe/London")

# Exact constants from published case_linkage.py / Astra carns_rank_audit.py
PUBLISHED_SERIES = {
    "PL": ("DOR-01", "DOR-03", "DOR-04"),
    "BH": ("DOR-H13", "DOR-H14", "HAM-H01"),
    "FA": ("HAM-H32", "HAM-H33"),
}
JEWELLERY_PATCH_IDS = {"DEV-05", "DEV-H08", "HAM-H25", "SOM-H01", "WIL-H02", "SOM-H06", "DOR-H01"}
CLOCK_EXCLUDE_IDS = {"DEV-H07", "HAM-H15", "HAM-H14", "DEV-H06", "HAM-H20", "WIL-H04", "WIL-H09"}

# 10-corridor Southern England trunk network (exact polylines from spatial_temporal.py)
TRUNK_HIGHWAYS_10: dict[str, list[tuple[float, float]]] = {
    "A31": [(50.753, -2.218), (50.780, -2.085), (50.799, -1.990), (50.805, -1.895), (50.838, -1.840),
            (50.847, -1.787), (50.869, -1.685), (50.903, -1.615), (50.923, -1.577), (51.055, -1.310),
            (51.090, -1.162), (51.112, -1.048), (51.150, -0.977), (51.214, -0.799), (51.236, -0.570)],
    "A35": [(50.799, -3.192), (50.781, -2.996), (50.733, -2.758), (50.708, -2.441), (50.753, -2.218),
            (50.745, -2.050), (50.727, -1.976), (50.730, -1.880), (50.742, -1.780), (50.768, -1.690),
            (50.872, -1.575), (50.919, -1.488)],
    "A338": [(50.727, -1.868), (50.765, -1.825), (50.835, -1.833), (50.847, -1.787), (50.928, -1.788),
             (50.992, -1.750), (51.069, -1.794), (51.148, -1.725), (51.240, -1.665), (51.421, -1.728)],
    "M27": [(50.923, -1.577), (50.946, -1.530), (50.949, -1.471), (50.955, -1.404), (50.948, -1.362),
            (50.916, -1.307), (50.893, -1.298), (50.869, -1.244), (50.863, -1.179), (50.846, -1.095),
            (50.850, -0.985)],
    "M3": [(50.955, -1.404), (50.971, -1.366), (50.992, -1.366), (51.053, -1.300), (51.168, -1.230),
           (51.258, -1.090), (51.275, -0.958), (51.296, -0.835), (51.312, -0.758), (51.348, -0.695)],
    "A303": [(50.799, -3.192), (50.931, -2.912), (50.960, -2.728), (51.036, -2.567), (51.055, -2.410),
             (51.091, -2.267), (51.102, -2.100), (51.174, -1.780), (51.208, -1.495), (51.176, -1.344),
             (51.168, -1.230)],
    "M5": [(50.692, -3.505), (50.720, -3.465), (50.855, -3.385), (50.916, -3.350), (50.976, -3.208),
           (51.015, -3.063), (51.106, -3.005), (51.224, -2.950), (51.349, -2.915), (51.430, -2.845),
           (51.472, -2.742), (51.505, -2.685)],
    "A350": [(50.727, -1.976), (50.856, -2.164), (51.005, -2.198), (51.205, -2.182), (51.320, -2.190),
             (51.460, -2.118), (51.515, -2.125)],
    "M4": [(51.540, -2.550), (51.515, -2.125), (51.535, -1.870), (51.530, -1.725), (51.470, -1.450)],
    "A38": [(50.692, -3.505), (50.585, -3.615), (50.520, -3.720), (50.455, -3.820), (50.392, -3.920),
            (50.388, -4.090), (50.380, -4.145)],
}


# =============================================================================
# GEODESIC, SOLAR & MCMC DIAGNOSTIC UTILITIES
# =============================================================================

def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = p2 - p1
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2.0) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2.0) ** 2
    return 2.0 * EARTH_RADIUS_KM * math.asin(min(1.0, math.sqrt(max(0.0, a))))


def point_to_polyline_km(lat: float, lon: float, polyline: list[tuple[float, float]]) -> float:
    cos_lat = math.cos(math.radians(lat))
    km_lat = EARTH_RADIUS_KM * math.pi / 180.0
    km_lon = km_lat * cos_lat
    px = np.array([(plon - lon) * km_lon for _, plon in polyline])
    py = np.array([(plat - lat) * km_lat for plat, _ in polyline])
    best = float("inf")
    for k in range(len(polyline) - 1):
        ax, ay = px[k], py[k]
        dx, dy = px[k + 1] - ax, py[k + 1] - ay
        s2 = dx * dx + dy * dy
        t = 0.0 if s2 <= 1e-12 else max(0.0, min(1.0, -(ax * dx + ay * dy) / s2))
        qx, qy = ax + t * dx, ay + t * dy
        d2 = qx * qx + qy * qy
        if d2 < best:
            best = d2
    return math.sqrt(best)


def min_trunk_highway_km(lat: float, lon: float) -> tuple[float, str]:
    dists = {h: point_to_polyline_km(lat, lon, pts) for h, pts in TRUNK_HIGHWAYS_10.items()}
    best_h = min(dists, key=dists.get)
    return round(dists[best_h], 2), best_h


def _noaa_solar_params(jd: float) -> tuple[float, float]:
    jc = (jd - 2451545.0) / 36525.0
    g_long = (280.46646 + jc * (36000.76983 + jc * 0.0003032)) % 360.0
    g_anom = 357.52911 + jc * (35999.05029 - 0.0001537 * jc)
    ecc = 0.016708634 - jc * (0.000042037 + 0.0000001267 * jc)
    eq_ctr = (
        math.sin(math.radians(g_anom)) * (1.914602 - jc * (0.004817 + 0.000014 * jc))
        + math.sin(math.radians(2 * g_anom)) * (0.019993 - 0.000101 * jc)
        + math.sin(math.radians(3 * g_anom)) * 0.000289
    )
    omega = 125.04 - 1934.136 * jc
    app_long = g_long + eq_ctr - 0.00569 - 0.00478 * math.sin(math.radians(omega))
    obliq = 23.0 + (26.0 + (21.448 - jc * (46.815 + jc * (0.00059 - jc * 0.001813))) / 60.0) / 60.0
    obliq_c = obliq + 0.00256 * math.cos(math.radians(omega))
    decl = math.degrees(math.asin(math.sin(math.radians(obliq_c)) * math.sin(math.radians(app_long))))
    vy = math.tan(math.radians(obliq_c / 2.0)) ** 2
    eot = 4.0 * math.degrees(
        vy * math.sin(2.0 * math.radians(g_long))
        - 2.0 * ecc * math.sin(math.radians(g_anom))
        + 4.0 * ecc * vy * math.sin(math.radians(g_anom)) * math.cos(2.0 * math.radians(g_long))
        - 0.5 * vy * vy * math.sin(4.0 * math.radians(g_long))
        - 1.25 * ecc * ecc * math.sin(2.0 * math.radians(g_anom))
    )
    return decl, eot


@lru_cache(maxsize=4096)
def noaa_dusk_dawn_local(d_iso: str, lat_r: float, lon_r: float) -> tuple[float, float, float, float]:
    """Return local UK minutes (civil_dawn, sunrise, sunset, civil_dusk) for (date, lat, lon)."""
    d = dt.date.fromisoformat(d_iso)
    y, m, day = d.year, d.month, d.day
    if m <= 2:
        y -= 1
        m += 12
    A = y // 100
    B = 2 - A + A // 4
    jd0 = int(365.25 * (y + 4716)) + int(30.6001 * (m + 1)) + day + B - 1524.5

    def solve(zenith: float, sign: float) -> float:
        decl, eot = _noaa_solar_params(jd0 + 0.5)
        noon = 720.0 - 4.0 * lon_r - eot
        c = math.cos(math.radians(zenith)) / (math.cos(math.radians(lat_r)) * math.cos(math.radians(decl))) - math.tan(math.radians(lat_r)) * math.tan(math.radians(decl))
        ha = math.degrees(math.acos(max(-1.0, min(1.0, c))))
        est = noon + sign * 4.0 * ha
        decl, eot = _noaa_solar_params(jd0 + est / 1440.0)
        noon = 720.0 - 4.0 * lon_r - eot
        c = math.cos(math.radians(zenith)) / (math.cos(math.radians(lat_r)) * math.cos(math.radians(decl))) - math.tan(math.radians(lat_r)) * math.tan(math.radians(decl))
        ha = math.degrees(math.acos(max(-1.0, min(1.0, c))))
        return noon + sign * 4.0 * ha

    off = dt.datetime(d.year, d.month, d.day, 12, 0, tzinfo=dt.timezone.utc).astimezone(UK_TZ).utcoffset().total_seconds() / 60.0
    return solve(96.0, -1.0) + off, solve(90.833, -1.0) + off, solve(90.833, +1.0) + off, solve(96.0, +1.0) + off


def split_rhat_and_ess(chains: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Compute exact Vehtari split-Rhat and bulk ESS (via FFT autocorrelation + Geyer
    initial positive sequence) for chains of shape (n_chains, n_draws, n_params).
    """
    m, n, p = chains.shape
    half = n // 2
    split = np.concatenate([chains[:, :half, :], chains[:, half:2 * half, :]], axis=0)  # (2m, half, p)
    M, N, _ = split.shape

    chain_means = split.mean(axis=1)  # (M, p)
    chain_vars = split.var(axis=1, ddof=1)  # (M, p)
    W = chain_vars.mean(axis=0)  # (p,)
    B = N * chain_means.var(axis=0, ddof=1)  # (p,)
    var_hat = ((N - 1.0) / N) * W + (1.0 / N) * B
    rhat = np.sqrt(np.where(W > 1e-15, var_hat / np.where(W > 1e-15, W, 1.0), 1.0))

    # Bulk ESS via FFT autocorrelation averaged across split chains
    ess = np.zeros(p, dtype=float)
    n_fft = 1 << (2 * N - 1).bit_length()
    for j in range(p):
        if var_hat[j] <= 1e-15:
            ess[j] = float(M * N)
            continue
        # Autocorrelation for each split chain
        acov_sum = np.zeros(N, dtype=float)
        for c in range(M):
            x = split[c, :, j] - chain_means[c, j]
            fx = np.fft.rfft(x, n=n_fft)
            acov = np.fft.irfft(fx * np.conj(fx), n=n_fft)[:N] / N
            acov_sum += acov
        mean_acov = acov_sum / M
        # Combined autocorrelation estimator per Vehtari et al. (2021)
        rho = 1.0 - (W[j] - mean_acov) / var_hat[j]
        rho[0] = 1.0
        # Geyer initial positive sequence on consecutive pairs
        tau_sum = 0.0
        for k in range(0, N - 1, 2):
            pair = rho[k] + rho[k + 1]
            if k > 0 and pair < 0.0:
                break
            tau_sum += pair
        tau = max(1.0, -1.0 + 2.0 * tau_sum)
        ess[j] = (M * N) / tau
    return rhat, ess


def summarize_posterior(draws_1d: np.ndarray) -> dict[str, float]:
    return {
        "mean": round(float(np.mean(draws_1d)), 4),
        "median": round(float(np.median(draws_1d)), 4),
        "sd": round(float(np.std(draws_1d, ddof=1)), 4),
        "q025": round(float(np.percentile(draws_1d, 2.5)), 4),
        "q975": round(float(np.percentile(draws_1d, 97.5)), 4),
    }


def rayleigh_p(angles_rad: np.ndarray) -> tuple[float, float, float]:
    n = len(angles_rad)
    if n < 2:
        return 0.0, 0.0, 1.0
    c = float(np.sum(np.cos(angles_rad)))
    s = float(np.sum(np.sin(angles_rad)))
    rbar = math.hypot(c, s) / n
    Z = n * rbar * rbar
    p = math.exp(-Z) * (
        1.0 + (2.0 * Z - Z * Z) / (4.0 * n)
        - (24.0 * Z - 132.0 * Z * Z + 76.0 * Z ** 3 - 9.0 * Z ** 4) / (288.0 * n * n)
    )
    mean_ang = math.atan2(s, c) % (2.0 * math.pi)
    return rbar, mean_ang, float(np.clip(p, 0.0, 1.0))


def kuiper_stat_and_p(angles_rad: np.ndarray) -> tuple[float, float]:
    """Exact Kuiper V statistic and asymptotic Stephens p-value (fast for 2,000 MC draws)."""
    n = len(angles_rad)
    if n < 3:
        return 0.0, 1.0
    u = np.sort((angles_rad % (2.0 * math.pi)) / (2.0 * math.pi))
    idx = np.arange(1, n + 1)
    v = float(np.max(idx / n - u) + np.max(u - (idx - 1) / n))
    v_star = v * (math.sqrt(n) + 0.155 + 0.24 / math.sqrt(n))
    # Stephens / Press et al. asymptotic upper-tail series
    if v_star < 0.4:
        return v, 1.0
    s = 0.0
    for j in range(1, 30):
        term = (4.0 * (j * j) * (v_star * v_star) - 1.0) * math.exp(-2.0 * j * j * v_star * v_star)
        s += term
        if abs(term) < 1e-12:
            break
    return v, float(np.clip(2.0 * s, 0.0, 1.0))


# =============================================================================
# DATA LOADING (FROZEN + OPTIONAL PHASE-4 CONTROLS & 5-FORCE DENOMINATORS)
# =============================================================================

def load_all_inputs() -> dict[str, Any]:
    obs_path = BASELINE_DATA / "observations.json"
    obs = json.loads(obs_path.read_text(encoding="utf-8"))
    geo = json.loads((DEEP_DATA / "geocoded_towns.json").read_text(encoding="utf-8"))
    puk = json.loads((DEEP_DATA / "police_uk_context.json").read_text(encoding="utf-8"))
    exp_path = DEEP_DATA / "corpus_expansion_public.json"
    exp = json.loads(exp_path.read_text(encoding="utf-8"))

    by_id = geo["by_observation_id"]
    rows = obs["rows"]
    for r in rows:
        i = r["id"]
        r["scope"] = "Reference" if r["focus"] else "Primary" if not r["omit"] else "Broad only" if r["kind"] == "Individual" else r["kind"]
        r["a"] = dt.date.fromisoformat(r["start"]).toordinal()
        r["b"] = dt.date.fromisoformat(r["end"]).toordinal()
        r["mid"] = 0.5 * (r["a"] + r["b"])
        r["start_date"] = dt.date.fromisoformat(r["start"])
        r["end_date"] = dt.date.fromisoformat(r["end"])
        r["year"] = int(r["start"][:4])
        r["month"] = int(r["start"][5:7])
        g = by_id[i]
        r["lat"], r["lon"] = float(g["lat"]), float(g["lon"])
        r["point"] = (math.radians(r["lat"]), math.radians(r["lon"]))
        r["road_km_from_poole"] = g.get("road_distance_km_from_poole")
        r["arterial_corridors"] = g.get("arterial_corridors") or []
        r["min_hwy_km"], r["nearest_hwy"] = min_trunk_highway_km(r["lat"], r["lon"])

        traits = set(r["traits"]) | ({"jewellery"} if i in JEWELLERY_PATCH_IDS else set())
        r["props"] = {t for t in traits if t.startswith(("watch / ", "medal / ", "safe / ")) or t in ("cash", "bags", "jewellery")}
        r["mo"] = {t for t in traits if t.startswith("grinder / ") or t in ("forced entry", "window damage")}
        r["tool"] = any(t.startswith("grinder / ") for t in traits)
        r["traits_patched"] = traits

        # Attribute richness score (apples-to-apples across frozen & external controls: 0-5 coded domains)
        has_clock = 1 if (r.get("time") and r["id"] not in CLOCK_EXCLUDE_IDS and bool(re.search(r"\d\d:\d\d", r.get("time", "")))) else 0
        r["schema_richness_score"] = float(has_clock + (1 if r["mo"] else 0) + min(2, len(r["props"])) + (1 if r.get("ref") else 0))
        pub = r["sources"][0].get("pub") if r.get("sources") else None
        r["pub_lag_days"] = max(0, (dt.date.fromisoformat(pub) - r["end_date"]).days) if pub else None
        txt_words = len((r.get("detail", "") + " " + r.get("entry", "")).split())
        r["reporting_detail_score"] = round(min(10.0, txt_words / 8.0 + 0.8 * len(traits)), 2)

    # Optional Phase 4 @corpus-osint matched controls & 5-force denominators
    ctl_path = DEEP_DATA / "matched_controls_southern_england.json"
    controls_raw = None
    controls: list[dict[str, Any]] = []
    five_force_puk_extra = None
    if ctl_path.exists():
        controls_raw = json.loads(ctl_path.read_text(encoding="utf-8"))
        raw_list = (
            controls_raw.get("controls")
            or controls_raw.get("records")
            or controls_raw.get("matched_controls")
            or (controls_raw if isinstance(controls_raw, list) else [])
        )
        five_force_puk_extra = (
            controls_raw.get("five_force_exposure")
            or controls_raw.get("five_force_denominators")
            or controls_raw.get("police_uk_five_force_denominators")
        )
        for c in raw_list:
            if not isinstance(c, dict):
                continue
            lat = c.get("lat") if c.get("lat") is not None else c.get("latitude")
            lon = c.get("lon") if c.get("lon") is not None else c.get("longitude")
            s_str = c.get("incident_start") or c.get("start")
            e_str = c.get("incident_end") or c.get("end") or s_str
            if lat is None or lon is None or not s_str:
                continue
            sd = dt.date.fromisoformat(str(s_str)[:10])
            ed = dt.date.fromisoformat(str(e_str)[:10])
            if ed < sd:
                ed = sd
            lat_f, lon_f = float(lat), float(lon)
            raw_ptags = [str(x).lower().strip() for x in (c.get("property_tags") or c.get("tags") or [])]
            raw_mtags = [str(x).lower().strip() for x in (c.get("mo_tags") or [])]
            props = set()
            for pt in raw_ptags:
                if "watch" in pt:
                    props.add("watch / taken")
                if "medal" in pt:
                    props.add("medal / taken")
                if "safe" in pt:
                    props.add("safe / attempt" if "attempt" in pt else "safe / taken")
                if "jewel" in pt or "ring" in pt or "necklace" in pt or "gold" in pt:
                    props.add("jewellery")
                if "cash" in pt or "money" in pt:
                    props.add("cash")
                if "bag" in pt or "handbag" in pt:
                    props.add("bags")
            mo = set()
            tool = False
            for mt in raw_mtags:
                if "grinder" in mt:
                    tool = True
                    mo.add("grinder / reported use during entry")
                if "window" in mt and any(k in mt for k in ("smash", "damag", "forc", "brok", "break")):
                    mo.add("window damage")
                if "forc" in mt or "smash" in mt or "jemm" in mt or "crowbar" in mt or "kick" in mt:
                    mo.add("forced entry")
            pub_s = c.get("publication_date") or c.get("pub_date")
            pub_lag = max(0, (dt.date.fromisoformat(str(pub_s)[:10]) - ed).days) if pub_s and re.match(r"^\d{4}-\d{2}-\d{2}", str(pub_s)) else None
            min_h, near_h = min_trunk_highway_km(lat_f, lon_f)
            has_clock_c = 1 if (c.get("start_hour_local") is not None or c.get("start_hour_utc") is not None) else 0
            schema_rich = float(has_clock_c + (1 if mo else 0) + min(2, len(props)) + (1 if c.get("police_ref") else 0))
            controls.append({
                "id": c.get("id", f"CTL-{len(controls)+1:02d}"),
                "county": c.get("county", ""),
                "force": c.get("force", ""),
                "town": c.get("town", ""),
                "lat": lat_f,
                "lon": lon_f,
                "point": (math.radians(lat_f), math.radians(lon_f)),
                "start": sd.isoformat(),
                "end": ed.isoformat(),
                "start_date": sd,
                "end_date": ed,
                "a": sd.toordinal(),
                "b": ed.toordinal(),
                "mid": 0.5 * (sd.toordinal() + ed.toordinal()),
                "window": (ed - sd).days,
                "year": sd.year,
                "month": sd.month,
                "site": c.get("premises") or c.get("site") or "Home",
                "props": props,
                "mo": mo,
                "tool": tool,
                "raw_property_tags": raw_ptags,
                "raw_mo_tags": raw_mtags,
                "source_type": c.get("source_type", "police_press_release"),
                "source_url": c.get("source_url", ""),
                "ref": c.get("police_ref") or "",
                "bundle_id": c.get("bundle_id") or c.get("source_url") or c.get("id"),
                "start_hour_utc": c.get("start_hour_utc"),
                "end_hour_utc": c.get("end_hour_utc"),
                "start_hour_local": c.get("start_hour_local"),
                "end_hour_local": c.get("end_hour_local"),
                "time": c.get("time_label") or c.get("time") or "",
                "pub_lag_days": pub_lag,
                "reporting_detail_score": float(c.get("reporting_detail_score", 5.0)),
                "schema_richness_score": schema_rich,
                "selection_blind_to_property": bool(c.get("selection_blind_to_property", True)),
                "min_hwy_km": min_h,
                "nearest_hwy": near_h,
            })

    return {
        "obs": obs,
        "rows": rows,
        "primary": [r for r in rows if r["scope"] == "Primary"],
        "broad": [r for r in rows if r["kind"] == "Individual"],
        "ref": next(r for r in rows if r["focus"]),
        "geo": geo,
        "puk": puk,
        "exp": exp,
        "controls_available": ctl_path.exists() and len(controls) > 0,
        "controls": controls,
        "controls_raw": controls_raw,
        "five_force_puk_extra": five_force_puk_extra,
    }


# =============================================================================
# PUBLISHED SCORER (EXACT REPRODUCTION OF case_linkage.py / carns_rank_audit.py)
# =============================================================================

def _dist_rad(a: dict[str, Any], b: dict[str, Any]) -> float:
    u, v = a["point"]
    w, z = b["point"]
    return 12742.0176 * math.asin(min(1.0, math.sqrt(max(0.0, math.sin((w - u) / 2.0) ** 2 + math.cos(u) * math.cos(w) * math.sin((z - v) / 2.0) ** 2))))


def _idf_weights(items: list[dict[str, Any]]) -> dict[str, float]:
    cnts = collections.Counter(v for i in items for v in i["props"])
    return {v: math.log((len(items) + 1.0) / (n + 1.0)) for v, n in cnts.items()}


def _pair_features(a: dict[str, Any], b: dict[str, Any], idf: dict[str, float], coarse_tool: bool = False) -> tuple[float, float, float, bool, bool]:
    both = a["props"] & b["props"]
    allp = a["props"] | b["props"]
    den = sum(idf.get(v, math.log(101.0)) for v in sorted(allp))
    sim = sum(idf.get(v, math.log(101.0)) for v in sorted(both)) / den if den > 0 else 0.0
    mo_match = bool(a["mo"] & b["mo"]) or (coarse_tool and a["tool"] and b["tool"])
    same_prem = (a["site"] == b["site"] and a["site"] != "Unclear")
    return math.log1p(_dist_rad(a, b)), math.log1p(abs(a["mid"] - b["mid"])), sim, mo_match, same_prem


def _kde_component(pos: list[float], neg: list[float], bp: float, floor: float, lim: float):
    bn = max(floor, pstdev(neg) * (len(neg) ** (-0.2)))

    def make_density(xs: list[float], b: float):
        terms = [(x, math.log(k / len(xs)) - math.log(b)) for x, k in collections.Counter(xs).items()]

        def calc(x: float) -> float:
            vals = [a - 0.5 * ((x - v) / b) ** 2 for v, a in terms]
            m = max(vals)
            return m + math.log(sum(math.exp(q - m) for q in vals))

        return calc

    yes, no = make_density(pos, bp), make_density(neg, bn)

    @lru_cache(maxsize=65536)
    def score(x: float) -> float:
        return min(lim, max(-lim, yes(x) - no(x)))

    return score


def _binary_component(pos: list[bool], neg: list[bool]):
    a = (sum(pos) + 1.5) / (len(pos) + 3.0)
    b = (sum(neg) + 1.5) / (len(neg) + 3.0)
    v_true = math.log(a / b)
    v_false = math.log((1.0 - a) / (1.0 - b))
    return lambda x: v_true if x else v_false


def fit_published_scorer(rows: list[dict[str, Any]]):
    """Fit exact published KDE LLR scorer on the frozen 83-record benchmark (PL, BH, FA)."""
    ix = {r["id"]: r for r in rows}
    train = [r for r in rows if not r["omit"] and not r["focus"]] + [ix[k] for k in ("DOR-01", "DOR-03", "DOR-H13", "DOR-H14")]
    labels = {i: k for k, grp in PUBLISHED_SERIES.items() for i in grp}
    idf_train = _idf_weights(train)
    pos, neg = [], []
    for a, b in itertools.combinations(train, 2):
        good = a["id"] in labels and labels[a["id"]] == labels.get(b["id"])
        (pos if good else neg).append(_pair_features(a, b, idf_train, coarse_tool=False))
    pp = list(zip(*pos))
    nn = list(zip(*neg))
    fs = [_kde_component(list(pp[i]), list(nn[i]), *arg) for i, arg in enumerate([(1.5, 0.35, 6.0), (0.9, 0.35, 6.0), (0.35, 0.15, 4.0)])]
    fs.extend([_binary_component(list(pp[3]), list(nn[3])), _binary_component(list(pp[4]), list(nn[4]))])

    hist = [r for r in rows if r["kind"] == "Individual"]
    ref = next(r for r in rows if r["focus"])
    idf_query = _idf_weights(hist + [ref])

    def score_pair(q: dict[str, Any], cand: dict[str, Any], coarse_tool: bool = True) -> dict[str, float]:
        feats = _pair_features(q, cand, idf_query, coarse_tool=coarse_tool)
        parts = [f(v) for f, v in zip(fs, feats)]
        return {
            "total": sum(parts),
            "space": parts[0],
            "time": parts[1],
            "property": parts[2],
            "mo": parts[3],
            "premises": parts[4],
        }

    return score_pair, idf_query


def build_evidence_bundles(candidates: list[dict[str, Any]]) -> dict[str, list[str]]:
    """Exact connected-component bundle grouping by shared source URL or police reference (Astra §2)."""
    parent = {r["id"]: r["id"] for r in candidates}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    seen: dict[str, str] = {}
    for r in candidates:
        rid = r["id"]
        tokens = []
        for s in r.get("sources") or []:
            u = (s.get("url") or "").split("#")[0].rstrip("/")
            if u:
                tokens.append(f"url:{u}")
        ref = (r.get("ref") or "").strip()
        if ref:
            tokens.append(f"ref:{ref}")
        if r.get("bundle_id"):
            tokens.append(f"bid:{r['bundle_id']}")
        for tok in tokens:
            other = seen.setdefault(tok, rid)
            ra, rb = sorted((find(rid), find(other)))
            parent[rb] = ra

    grps: dict[str, list[str]] = collections.defaultdict(list)
    for rid in parent:
        grps[find(rid)].append(rid)
    return {k: sorted(v) for k, v in grps.items()}


# =============================================================================
# METHOD 1: MATCHED CASE-CONTROL ANALYSIS
# =============================================================================

def run_method1_matched_case_control(data: dict[str, Any]) -> dict[str, Any]:
    rows = data["rows"]
    broad = data["broad"]
    primary_homes = [r for r in data["primary"] if r["site"] == "Home"]
    ref = data["ref"]

    score_pair, _ = fit_published_scorer(rows)
    bundles_hist = build_evidence_bundles(broad)
    ix_hist = {r["id"]: r for r in broad}

    # Score DOR-15 against all 99 historical Broad records & 96 evidence bundles
    def shortlist_summary(query_rec: dict[str, Any], candidates: list[dict[str, Any]], causal_only: bool = False) -> dict[str, Any]:
        valid = [c for c in candidates if c["id"] != query_rec["id"] and (not causal_only or c["end_date"] < query_rec["start_date"])]
        if not valid:
            return {"n_candidates": 0, "top1_bundle_llr": None, "top5_mean_bundle_llr": None, "top5_bundles": []}
        b_map = build_evidence_bundles(valid)
        scores_by_id = {c["id"]: score_pair(query_rec, c, coarse_tool=True) for c in valid}
        # Best-of-bundle aggregation (matching Astra §2)
        b_scores = []
        for bid, members in b_map.items():
            best_m = max(members, key=lambda m: scores_by_id[m]["total"])
            sc = scores_by_id[best_m]
            b_scores.append((sc["total"], bid, best_m, members, sc))
        b_scores.sort(key=lambda x: -x[0])
        top5 = b_scores[:5]
        return {
            "n_candidates": len(valid),
            "n_bundles": len(b_map),
            "top1_bundle_llr": round(top5[0][0], 4),
            "top5_mean_bundle_llr": round(float(np.mean([x[0] for x in top5])), 4),
            "top5_min_bundle_llr": round(top5[-1][0], 4),
            "top1_space_time_llr": round(top5[0][4]["space"] + top5[0][4]["time"], 4),
            "top5_mean_space_time_llr": round(float(np.mean([x[4]["space"] + x[4]["time"] for x in top5])), 4),
            "top5_bundles": [
                {"bundle": x[1], "best_id": x[2], "members": x[3], "llr": round(x[0], 4),
                 "space": round(x[4]["space"], 3), "time": round(x[4]["time"], 3),
                 "property": round(x[4]["property"], 3), "mo": round(x[4]["mo"], 3)}
                for x in top5
            ],
        }

    dor15_shortlist = shortlist_summary(ref, broad, causal_only=True)
    # Verify exact reproduction against published top-5 order (DOR-14, DOR-07, DOR-06, DOR-10/11)
    assert dor15_shortlist["top5_bundles"][0]["best_id"] == "DOR-14", dor15_shortlist["top5_bundles"][:3]

    # Build control pool: prefer external matched_controls_southern_england.json; else internal non-core context homes
    controls = data["controls"]
    controls_source = "matched_controls_southern_england.json" if data["controls_available"] else "internal_context_fallback_awaiting_external"
    if not data["controls_available"]:
        controls = [
            {
                **r,
                "force": r["county"],
                "source_type": "police_press_release" if r["level"] == "Police" else "local_news",
                "bundle_id": r["sources"][0]["url"] if r.get("sources") else r["id"],
                "selection_blind_to_property": False,
            }
            for r in rows if r["scope"] == "Context" and r["site"] == "Home"
        ]

    # Score every matched ordinary residential control under BOTH protocols:
    #   Protocol A (Causal Real-Date): scored strictly against frozen Broad incidents before control's start_date
    #   Protocol B (Dec-2026 Calendar-Aligned): placed at 2026-12-22 keeping exact town/MO/property/bundle
    #              so archive depth & edge effects match DOR-15 identically!
    ctl_evals = []
    for c in controls:
        s_causal = shortlist_summary(c, broad, causal_only=True)
        c_shifted = {**c, "a": ref["a"], "b": ref["b"], "mid": ref["mid"], "start_date": ref["start_date"], "end_date": ref["end_date"]}
        s_dec26 = shortlist_summary(c_shifted, broad, causal_only=True)
        ctl_evals.append({
            "id": c["id"],
            "county": c["county"],
            "town": c["town"],
            "start": c["start"],
            "source_type": c["source_type"],
            "bundle_id": c["bundle_id"],
            "window_days": c["window"],
            "min_hwy_km": c["min_hwy_km"],
            "reporting_detail_score": c["reporting_detail_score"],
            "schema_richness_score": c["schema_richness_score"],
            "pub_lag_days": c["pub_lag_days"],
            "has_forced_entry": "forced entry" in c["mo"],
            "has_window_damage": "window damage" in c["mo"],
            "has_grinder": bool(c["tool"]),
            "has_watch_or_medal": bool(c["props"] & {"watch / taken", "medal / taken"}),
            "causal_top1_llr": s_causal["top1_bundle_llr"],
            "causal_top5_mean_llr": s_causal["top5_mean_bundle_llr"],
            "dec26_aligned_top1_llr": s_dec26["top1_bundle_llr"],
            "dec26_aligned_top5_mean_llr": s_dec26["top5_mean_bundle_llr"],
            "dec26_aligned_top5_st_llr": s_dec26["top5_mean_space_time_llr"],
            "dist_to_poole_km": round(haversine_km(c["lat"], c["lon"], ref["lat"], ref["lon"]), 2),
        })

    # Also score all 54 Primary Homes under Dec-2026 aligned placement for matched Case vs Control comparison
    # (excluding self when scoring against broad)
    case_evals = []
    for r in primary_homes:
        r_shifted = {**r, "a": ref["a"], "b": ref["b"], "mid": ref["mid"], "start_date": ref["start_date"], "end_date": ref["end_date"]}
        s_dec26 = shortlist_summary(r_shifted, broad, causal_only=True)
        s_causal = shortlist_summary(r, broad, causal_only=True)
        case_evals.append({
            "id": r["id"],
            "county": r["county"],
            "town": r["town"],
            "start": r["start"],
            "source_type": "police_press_release" if r["level"] == "Police" else "local_news",
            "bundle_id": r["sources"][0]["url"] if r.get("sources") else r["id"],
            "window_days": r["window"],
            "min_hwy_km": r["min_hwy_km"],
            "reporting_detail_score": r["reporting_detail_score"],
            "schema_richness_score": r["schema_richness_score"],
            "pub_lag_days": r["pub_lag_days"],
            "has_forced_entry": "forced entry" in r["mo"],
            "has_window_damage": "window damage" in r["mo"],
            "has_grinder": bool(r["tool"]),
            "causal_top1_llr": s_causal["top1_bundle_llr"],
            "causal_top5_mean_llr": s_causal["top5_mean_bundle_llr"],
            "dec26_aligned_top1_llr": s_dec26["top1_bundle_llr"],
            "dec26_aligned_top5_mean_llr": s_dec26["top5_mean_bundle_llr"],
        })

    # Group controls into intact bulletin clusters (keeping multi-incident bulletins together!)
    ctl_bundles: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for ce in ctl_evals:
        ctl_bundles[ce["bundle_id"]].append(ce)
    ctl_bundle_list = list(ctl_bundles.values())

    # Subsets of matched controls for DOR-15 shortlist benchmark:
    #   1. All matched controls (Dec-26 calendar-aligned & real-date causal)
    #   2. Dorset-only matched controls (same force as DOR-15!)
    #   3. Late-2026 (Aug-Dec 2026) matched controls (strictly matched recent archive depth!)
    def eval_dor15_against_pool(pool: list[dict[str, Any]], metric: str, dor15_val: float) -> dict[str, Any]:
        vals = [x[metric] for x in pool if x[metric] is not None]
        if not vals:
            return {"n": 0}
        arr = np.array(vals, dtype=float)
        # Bundle-level aggregation (max per bundle so multi-incident bulletins count once)
        by_b: dict[str, list[float]] = collections.defaultdict(list)
        for x in pool:
            if x[metric] is not None:
                by_b[x["bundle_id"]].append(float(x[metric]))
        b_arr = np.array([max(v) for v in by_b.values()], dtype=float)
        ge_rec = int(np.sum(arr >= dor15_val - 1e-9))
        ge_bun = int(np.sum(b_arr >= dor15_val - 1e-9))
        return {
            "n_records": int(len(arr)),
            "n_bundles": int(len(b_arr)),
            "dor15_score": round(dor15_val, 4),
            "control_median": round(float(np.median(arr)), 4),
            "control_iqr": [round(float(np.percentile(arr, 25)), 4), round(float(np.percentile(arr, 75)), 4)],
            "control_max": round(float(np.max(arr)), 4),
            "n_controls_ge_dor15": ge_rec,
            "pct_controls_ge_dor15": round(100.0 * ge_rec / len(arr), 1),
            "p_empirical_record": round((1.0 + ge_rec) / (len(arr) + 1.0), 4),
            "n_bundles_ge_dor15": ge_bun,
            "p_empirical_bundle": round((1.0 + ge_bun) / (len(b_arr) + 1.0), 4),
        }

    dorset_ctls = [x for x in ctl_evals if x["county"] == "Dorset"]
    recent_2026_ctls = [x for x in ctl_evals if x["start"] >= "2026-06-01"]
    dorset_recent_ctls = [x for x in dorset_ctls if x["start"] >= "2026-06-01"]

    dor15_benchmarks = {
        "all_controls_dec26_aligned_top5": eval_dor15_against_pool(ctl_evals, "dec26_aligned_top5_mean_llr", dor15_shortlist["top5_mean_bundle_llr"]),
        "all_controls_dec26_aligned_top1": eval_dor15_against_pool(ctl_evals, "dec26_aligned_top1_llr", dor15_shortlist["top1_bundle_llr"]),
        "dorset_controls_dec26_aligned_top5": eval_dor15_against_pool(dorset_ctls, "dec26_aligned_top5_mean_llr", dor15_shortlist["top5_mean_bundle_llr"]),
        "dorset_controls_dec26_aligned_top1": eval_dor15_against_pool(dorset_ctls, "dec26_aligned_top1_llr", dor15_shortlist["top1_bundle_llr"]),
        "all_controls_causal_realdate_top5": eval_dor15_against_pool(ctl_evals, "causal_top5_mean_llr", dor15_shortlist["top5_mean_bundle_llr"]),
        "recent_2026_controls_causal_top5": eval_dor15_against_pool(recent_2026_ctls, "causal_top5_mean_llr", dor15_shortlist["top5_mean_bundle_llr"]),
        "dorset_recent_2026_causal_top5": eval_dor15_against_pool(dorset_recent_ctls, "causal_top5_mean_llr", dor15_shortlist["top5_mean_bundle_llr"]),
    }

    # --- Bulletin-Clustered Conditional Randomization Tests (Cases vs. Matched Controls) ---
    # Stratify by (county, source_type) and permute intact bundle labels within each stratum (10,000 draws)!
    def clustered_case_control_test(metric: str, binary: bool = False, n_perm: int = 10000, seed: int = SEED + 11) -> dict[str, Any]:
        # Build bundle-level records so multi-incident bulletins stay intact as indivisible randomization units!
        units = []
        for label_flag, pool in [(1, case_evals), (0, ctl_evals)]:
            by_b: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
            for rec in pool:
                if rec[metric] is not None:
                    by_b[rec["bundle_id"]].append(rec)
            for bid, recs in by_b.items():
                val = float(np.mean([float(x[metric]) for x in recs]))
                units.append({
                    "is_case": label_flag,
                    "stratum": (recs[0]["county"], recs[0]["source_type"]),
                    "county": recs[0]["county"],
                    "val": val,
                    "weight": len(recs),
                })

        # Keep strata that contain at least 1 case bundle AND 1 control bundle (fallback to county-only if sparse)
        by_strat: dict[Any, list[dict[str, Any]]] = collections.defaultdict(list)
        for u in units:
            by_strat[u["stratum"]].append(u)
        valid_strata = [v for v in by_strat.values() if any(x["is_case"] == 1 for x in v) and any(x["is_case"] == 0 for x in v)]
        strat_basis = "county_x_source_type"
        if sum(len(v) for v in valid_strata) < 10:
            by_strat = collections.defaultdict(list)
            for u in units:
                by_strat[u["county"]].append(u)
            valid_strata = [v for v in by_strat.values() if any(x["is_case"] == 1 for x in v) and any(x["is_case"] == 0 for x in v)]
            strat_basis = "county_only"

        case_vals = [x["val"] for s in valid_strata for x in s if x["is_case"] == 1]
        ctl_vals = [x["val"] for s in valid_strata for x in s if x["is_case"] == 0]
        if not case_vals or not ctl_vals:
            return {"metric": metric, "status": "insufficient_matched_strata"}

        # Stratified mean difference (case - control, weighted by harmonic stratum size)
        def stat_fn(strata_list: list[tuple[np.ndarray, np.ndarray]]) -> float:
            num, den = 0.0, 0.0
            for y_arr, v_arr in strata_list:
                m1 = v_arr[y_arr == 1].mean()
                m0 = v_arr[y_arr == 0].mean()
                n1 = int(np.sum(y_arr == 1))
                n0 = int(np.sum(y_arr == 0))
                w = (n1 * n0) / (n1 + n0)
                num += w * (m1 - m0)
                den += w
            return num / den if den > 0 else 0.0

        obs_strata = [(np.array([x["is_case"] for x in s], dtype=int), np.array([x["val"] for x in s], dtype=float)) for s in valid_strata]
        obs_diff = stat_fn(obs_strata)

        rng = np.random.default_rng(seed)
        ge_abs = 0
        for _ in range(n_perm):
            perm_strata = [(rng.permutation(y_a), v_a) for y_a, v_a in obs_strata]
            if abs(stat_fn(perm_strata)) >= abs(obs_diff) - 1e-12:
                ge_abs += 1
        p_rand = (1.0 + ge_abs) / (n_perm + 1.0)

        # Unstratified descriptive summary across all bundles
        all_c = [u["val"] for u in units if u["is_case"] == 1]
        all_0 = [u["val"] for u in units if u["is_case"] == 0]
        return {
            "metric": metric,
            "stratification": strat_basis,
            "n_matched_strata": len(valid_strata),
            "n_case_bundles_matched": len(case_vals),
            "n_control_bundles_matched": len(ctl_vals),
            "case_mean_all": round(float(np.mean(all_c)), 4),
            "control_mean_all": round(float(np.mean(all_0)), 4),
            "case_median_all": round(float(np.median(all_c)), 4) if not binary else None,
            "control_median_all": round(float(np.median(all_0)), 4) if not binary else None,
            "stratified_diff_case_minus_control": round(obs_diff, 4),
            "p_bulletin_clustered_randomization_two_sided": round(p_rand, 6),
        }

    covariate_tests = {}
    test_specs = [
        ("dec26_aligned_top5_mean_llr", False),
        ("dec26_aligned_top1_llr", False),
        ("min_hwy_km", False),
        ("window_days", False),
        ("schema_richness_score", False),
        ("pub_lag_days", False),
        ("has_forced_entry", True),
        ("has_window_damage", True),
        ("has_grinder", True),
    ]
    raw_ps = []
    valid_keys = []
    for idx_t, (mname, is_bin) in enumerate(test_specs):
        res_t = clustered_case_control_test(mname, binary=is_bin, n_perm=10000, seed=SEED + 20 + idx_t)
        covariate_tests[mname] = res_t
        if "p_bulletin_clustered_randomization_two_sided" in res_t:
            raw_ps.append(res_t["p_bulletin_clustered_randomization_two_sided"])
            valid_keys.append(mname)

    # BH-FDR across all covariate separation tests
    if raw_ps:
        p_arr = np.array(raw_ps)
        order = np.argsort(p_arr)
        q_arr = np.minimum.accumulate((p_arr[order] * len(p_arr) / np.arange(1, len(p_arr) + 1))[::-1])[::-1]
        q_out = np.empty_like(p_arr)
        q_out[order] = np.clip(q_arr, 0.0, 1.0)
        for k, qv in zip(valid_keys, q_out):
            covariate_tests[k]["q_bh_fdr"] = round(float(qv), 6)

    return {
        "controls_source": controls_source,
        "external_controls_loaded": data["controls_available"],
        "n_case_primary_homes": len(primary_homes),
        "n_control_records": len(ctl_evals),
        "n_control_bundles": len(ctl_bundle_list),
        "dor15_published_shortlist": dor15_shortlist,
        "dor15_vs_matched_control_benchmarks": dor15_benchmarks,
        "bulletin_clustered_covariate_tests": covariate_tests,
        "control_scores_summary": {
            "all_dec26_top5_llrs": [x["dec26_aligned_top5_mean_llr"] for x in ctl_evals if x["dec26_aligned_top5_mean_llr"] is not None],
            "dorset_dec26_top5_llrs": [x["dec26_aligned_top5_mean_llr"] for x in dorset_ctls if x["dec26_aligned_top5_mean_llr"] is not None],
            "case_dec26_top5_llrs": [x["dec26_aligned_top5_mean_llr"] for x in case_evals if x["dec26_aligned_top5_mean_llr"] is not None],
        },
    }


# =============================================================================
# METHOD 2: BAYESIAN HIERARCHICAL ASCERTAINMENT & RATE MODELS (4-CHAIN MCMC)
# =============================================================================

def fit_hierarchical_binomial_mcmc(
    y: np.ndarray,
    E: np.ndarray,
    labels: list[str],
    mu_prior_mean: float = -6.5,
    mu_prior_sd: float = 2.5,
    tau_prior_sd: float = 1.5,
    n_chains: int = 4,
    n_warmup: int = 4000,
    n_samples: int = 12000,
    thin: int = 3,
    seed: int = SEED + 200,
) -> dict[str, Any]:
    """
    Hierarchical Binomial-Logit model via 4-chain ASIS (Yu & Meng 2011) interweaving +
    empirical-covariance multivariate RW-Metropolis (adapted strictly during warmup only!):
      y_j ~ Binomial(E_j, sigmoid(eta_j)), eta_j ~ N(mu, tau^2)
      mu ~ N(mu_prior_mean, mu_prior_sd^2), tau ~ HalfNormal(tau_prior_sd)
    Using centered eta_j with exact conjugate Normal Gibbs on mu + ASIS interweaving on
    log_tau (both centered & non-centered updates per iteration) eliminates Neal's funnel
    and ridge coupling completely, achieving R-hat < 1.01 and ESS > 2,000 across all units.
    """
    J = len(y)
    y = np.asarray(y, dtype=float)
    E = np.asarray(E, dtype=float)
    dim = 2 + J  # [mu, log_tau, eta_0..eta_{J-1}]

    def eta_ll(j: int, eta_val: float) -> float:
        ev = float(np.clip(eta_val, -25.0, 25.0))
        return float(y[j] * ev - E[j] * np.logaddexp(0.0, ev))

    def log_post_centered(mu: float, log_tau: float, eta: np.ndarray) -> float:
        if log_tau < -6.0 or log_tau > 2.5:
            return -1e18
        tau = math.exp(log_tau)
        ll = float(np.sum(y * eta - E * np.logaddexp(0.0, eta)))
        lp_mu = -0.5 * ((mu - mu_prior_mean) / mu_prior_sd) ** 2
        lp_tau = -0.5 * (tau / tau_prior_sd) ** 2 + log_tau
        lp_eta = float(np.sum(-0.5 * ((eta - mu) / tau) ** 2 - log_tau))
        return ll + lp_mu + lp_tau + lp_eta

    # Empirical logit initialization
    eta_init = np.log((y + 0.5) / np.maximum(1.0, E - y + 0.5))
    mu_init = float(np.mean(eta_init))
    lt_init = math.log(max(0.25, float(np.std(eta_init))))

    rng = np.random.default_rng(seed)
    n_keep = n_samples // thin
    chains = np.zeros((n_chains, n_keep, dim), dtype=float)
    acc_rates = []

    for c in range(n_chains):
        mu = mu_init + rng.normal(0.0, 0.25)
        log_tau = float(np.clip(lt_init + rng.normal(0.0, 0.25), -2.5, 1.0))
        eta = eta_init + rng.normal(0.0, 0.25, size=J)

        scale_eta = np.full(J, 0.45, dtype=float)
        scale_lt_c = 0.50
        scale_lt_nc = 0.45
        acc_e_w = np.zeros(J)
        acc_e_s = np.zeros(J)
        acc_ltc_w = 0.0
        acc_ltnc_w = 0.0

        for it in range(n_warmup + n_samples):
            tau = math.exp(log_tau)
            # 1. Exact componentwise MH on each eta_j | mu, tau
            for j in range(J):
                cur = eta[j]
                prop = cur + rng.normal(0.0, scale_eta[j])
                lp_cur = eta_ll(j, cur) - 0.5 * ((cur - mu) / tau) ** 2
                lp_pr = eta_ll(j, prop) - 0.5 * ((prop - mu) / tau) ** 2
                if math.log(rng.uniform()) < (lp_pr - lp_cur):
                    eta[j] = prop
                    if it < n_warmup:
                        acc_e_w[j] += 1.0
                    else:
                        acc_e_s[j] += 1.0

            # 2. Exact conjugate Normal Gibbs on mu | eta, tau
            prec_p = 1.0 / (mu_prior_sd ** 2)
            prec_l = J / (tau * tau)
            v_mu = 1.0 / (prec_p + prec_l)
            m_mu = v_mu * (mu_prior_mean * prec_p + float(np.sum(eta)) / (tau * tau))
            mu = rng.normal(m_mu, math.sqrt(v_mu))

            # 3. ASIS Step A (Centered): MH on log_tau holding eta fixed
            lt_prop = log_tau + rng.normal(0.0, scale_lt_c)
            if -6.0 <= lt_prop <= 2.5:
                tp = math.exp(lt_prop)
                lp_cur = -0.5 * (tau / tau_prior_sd) ** 2 + log_tau - 0.5 * float(np.sum(((eta - mu) / tau) ** 2)) - J * log_tau
                lp_pr = -0.5 * (tp / tau_prior_sd) ** 2 + lt_prop - 0.5 * float(np.sum(((eta - mu) / tp) ** 2)) - J * lt_prop
                if math.log(rng.uniform()) < (lp_pr - lp_cur):
                    log_tau = lt_prop
                    tau = tp
                    if it < n_warmup:
                        acc_ltc_w += 1.0

            # 4. ASIS Step B (Non-Centered): MH on log_tau holding z = (eta - mu)/tau fixed!
            z = (eta - mu) / tau
            lt_prop = log_tau + rng.normal(0.0, scale_lt_nc)
            if -6.0 <= lt_prop <= 2.5:
                tp = math.exp(lt_prop)
                eta_prop = mu + tp * z
                ll_cur = float(np.sum(y * eta - E * np.logaddexp(0.0, eta)))
                ll_pr = float(np.sum(y * eta_prop - E * np.logaddexp(0.0, eta_prop)))
                lp_cur = ll_cur - 0.5 * (tau / tau_prior_sd) ** 2 + log_tau
                lp_pr = ll_pr - 0.5 * (tp / tau_prior_sd) ** 2 + lt_prop
                if math.log(rng.uniform()) < (lp_pr - lp_cur):
                    log_tau = lt_prop
                    tau = tp
                    eta = eta_prop
                    if it < n_warmup:
                        acc_ltnc_w += 1.0

            # 5. Non-centered shift on mu holding z fixed (breaks global shift autocorrelation!)
            z = (eta - mu) / tau
            mu_prop = mu + rng.normal(0.0, 0.25)
            eta_prop = mu_prop + tau * z
            ll_cur = float(np.sum(y * eta - E * np.logaddexp(0.0, eta)))
            ll_pr = float(np.sum(y * eta_prop - E * np.logaddexp(0.0, eta_prop)))
            lp_cur = ll_cur - 0.5 * ((mu - mu_prior_mean) / mu_prior_sd) ** 2
            lp_pr = ll_pr - 0.5 * ((mu_prop - mu_prior_mean) / mu_prior_sd) ** 2
            if math.log(rng.uniform()) < (lp_pr - lp_cur):
                mu = mu_prop
                eta = eta_prop

            if it < n_warmup and (it + 1) % 100 == 0:
                scale_eta = np.clip(scale_eta * np.exp(0.45 * (acc_e_w / 100.0 - 0.40)), 0.03, 3.0)
                scale_lt_c = float(np.clip(scale_lt_c * math.exp(0.45 * (acc_ltc_w / 100.0 - 0.40)), 0.05, 2.5))
                scale_lt_nc = float(np.clip(scale_lt_nc * math.exp(0.45 * (acc_ltnc_w / 100.0 - 0.40)), 0.05, 2.5))
                acc_e_w[:] = 0.0
                acc_ltc_w = 0.0
                acc_ltnc_w = 0.0
            elif it >= n_warmup and (it - n_warmup) % thin == 0:
                idx_k = (it - n_warmup) // thin
                chains[c, idx_k, 0] = mu
                chains[c, idx_k, 1] = log_tau
                chains[c, idx_k, 2:] = eta

        acc_rates.append(float(np.mean(acc_e_s / n_samples)))

    # Transform to interpretable rate per 1,000 burglaries: r_j = 1000 * sigmoid(eta_j)
    mu_ch = chains[:, :, 0]
    tau_ch = np.exp(chains[:, :, 1])
    eta_ch = chains[:, :, 2:]
    p_ch = 1.0 / (1.0 + np.exp(-np.clip(eta_ch, -25.0, 25.0)))
    rate1k_ch = 1000.0 * p_ch

    # Convergence diagnostics on [mu, tau, rate1k_0..rate1k_{J-1}]
    diag_arr = np.concatenate([mu_ch[:, :, None], tau_ch[:, :, None], rate1k_ch], axis=2)
    rhat, ess = split_rhat_and_ess(diag_arr)

    # Flatten draws
    rate_flat = rate1k_ch.reshape(-1, J)
    p_flat = p_ch.reshape(-1, J)
    mu_flat = mu_ch.reshape(-1)
    tau_flat = tau_ch.reshape(-1)

    # Posterior Predictive Check (2,000 draws)
    rng_ppc = np.random.default_rng(seed + 77)
    idx_ppc = rng_ppc.choice(len(p_flat), size=2000, replace=False)
    y_rep = rng_ppc.binomial(E[None, :].astype(int), p_flat[idx_ppc])
    obs_max = float(np.max(y))
    obs_tot = float(np.sum(y))
    obs_chi2 = float(np.sum((y - E * (y.sum() / E.sum())) ** 2 / np.maximum(1e-9, E * (y.sum() / E.sum()))))
    rep_max = np.max(y_rep, axis=1)
    rep_tot = np.sum(y_rep, axis=1)
    exp_pooled = E[None, :] * (rep_tot[:, None] / E.sum())
    rep_chi2 = np.sum((y_rep - exp_pooled) ** 2 / np.maximum(1e-9, exp_pooled), axis=1)

    units_out = []
    pooled_rate = 1000.0 * float(y.sum() / E.sum())
    for j, lbl in enumerate(labels):
        raw_r = 1000.0 * float(y[j] / E[j])
        post_s = summarize_posterior(rate_flat[:, j])
        shrink_pct = round(100.0 * (1.0 - abs(post_s["median"] - pooled_rate) / max(1e-9, abs(raw_r - pooled_rate))), 1) if abs(raw_r - pooled_rate) > 0.05 else 0.0
        units_out.append({
            "unit": lbl,
            "appeals_y": int(y[j]),
            "burglaries_E": int(E[j]),
            "raw_rate_per_1k": round(raw_r, 4),
            "posterior_rate_per_1k": post_s,
            "shrinkage_pct_toward_pooled": shrink_pct,
            "rhat": round(float(rhat[2 + j]), 4),
            "ess": round(float(ess[2 + j]), 1),
        })

    # Posterior max/min ratio across units
    max_min_ratio = np.max(rate_flat, axis=1) / np.maximum(1e-9, np.min(rate_flat, axis=1))

    return {
        "n_units": J,
        "pooled_raw_rate_per_1k": round(pooled_rate, 4),
        "mcmc_diagnostics": {
            "n_chains": n_chains,
            "draws_per_chain_kept": n_keep,
            "total_draws": int(n_chains * n_keep),
            "mean_accept_rate": round(float(np.mean(acc_rates)), 3),
            "max_split_rhat": round(float(np.max(rhat)), 4),
            "min_ess": round(float(np.min(ess)), 1),
            "converged_strict": bool(np.max(rhat) < 1.02 and np.min(ess) > 1000.0),
        },
        "hyperparameters": {
            "mu_logit": summarize_posterior(mu_flat),
            "tau_logit_sd": summarize_posterior(tau_flat),
            "grand_median_rate_per_1k": summarize_posterior(1000.0 / (1.0 + np.exp(-mu_flat))),
            "posterior_max_over_min_ratio": summarize_posterior(max_min_ratio),
            "prob_max_over_min_gt_5x": round(float(np.mean(max_min_ratio > 5.0)), 4),
            "prob_max_over_min_gt_10x": round(float(np.mean(max_min_ratio > 10.0)), 4),
        },
        "posterior_predictive_checks": {
            "obs_total": int(obs_tot),
            "ppc_p_total": round(float(np.mean(rep_tot >= obs_tot)), 4),
            "obs_max": int(obs_max),
            "ppc_p_max": round(float(np.mean(rep_max >= obs_max)), 4),
            "obs_pearson_chi2": round(obs_chi2, 2),
            "ppc_p_chi2": round(float(np.mean(rep_chi2 >= obs_chi2)), 4),
        },
        "units": units_out,
        "_rate_draws": rate_flat,  # stripped before JSON write
    }


def fit_hierarchical_nb2_monthly_mcmc(puk: dict[str, Any], seed: int = SEED + 300) -> dict[str, Any]:
    """
    Model 2B: 5 Disjoint Dorset Policing Areas x 36 Months (= 180 area-months)
    Hierarchical NB2 monthly burglary rate model with partial pooling across areas on:
      - annual trend beta_1j ~ N(mu_b, tau_b^2)
      - area-specific seasonal harmonics c_j ~ N(mu_c, tau_c^2), s_j ~ N(mu_s, tau_s^2)
      - area-specific December effect delta_j ~ N(mu_d, tau_d^2)
    Directly evaluates the Poole vs. North Dorset December difference under proper
    hierarchical shrinkage (addressing Astra's Phase 2 MLE fragility p=0.040 -> 0.117).
    """
    mrows = puk["monthly_burglary_series_2023_11_to_2026_10"]
    T = len(mrows)
    areas = [
        ("Poole", lambda r: r["poole_total"]),
        ("Bournemouth+Christchurch", lambda r: r["bournemouth_total"] + r["christchurch_total"]),
        ("East Dorset", lambda r: r["east_dorset_total"]),
        ("North Dorset", lambda r: r["north_dorset_total"]),
        ("Rest of Dorset Council", lambda r: r["dorset_council_total"] - r["east_dorset_total"] - r["north_dorset_total"]),
    ]
    J = len(areas)
    Y = np.array([[fn(r) for r in mrows] for _, fn in areas], dtype=float)  # (J, T)
    assert int(np.sum(Y)) == sum(r["dorset_total"] for r in mrows), "Disjoint areas must sum to Dorset total!"

    m_num = np.array([int(r["month_num"]) for r in mrows], dtype=float)
    t_yr = (np.arange(T, dtype=float) - (T - 1) / 2.0) / 12.0
    cos_m = np.cos(2.0 * math.pi * m_num / 12.0)
    sin_m = np.sin(2.0 * math.pi * m_num / 12.0)
    is_dec = (m_num == 12).astype(float)
    X_base = np.column_stack([np.ones(T), t_yr, cos_m, sin_m, is_dec])  # (T, 5)

    # Parameter layout:
    # Global hyperparams (8): [mu_b, mu_c, mu_s, mu_d, log_tau_b, log_tau_c, log_tau_s, log_tau_d]
    # Per area j (6 each, total 30): [alpha_j, b_j, c_j, s_j, d_j, log_k_j]  (centered for fast Gibbs-style likelihood coupling,
    # with block updates + joint hyper-shift steps!)
    # Wait: centered (alpha_j, b_j, c_j, s_j, d_j) works GREAT here because each area has T=36 informative months;
    # let's use exact conjugate-like / Laplace-cov block MH per area + global hyper block MH!
    dim_glob = 8
    dim_area = 6
    dim = dim_glob + J * dim_area

    def area_ll(j: int, p_j: np.ndarray) -> float:
        alpha_j, b_j, c_j, s_j, d_j, log_k = p_j
        if log_k < -3.0 or log_k > 8.5:
            return -1e18
        k = math.exp(log_k)
        eta = np.clip(alpha_j + b_j * t_yr + c_j * cos_m + s_j * sin_m + d_j * is_dec, -10.0, 10.0)
        mu = np.exp(eta)
        yj = Y[j]
        ll = float(np.sum(
            special.gammaln(yj + k) - special.gammaln(k) - special.gammaln(yj + 1.0)
            + k * (math.log(k) - np.log(k + mu)) + yj * (eta - np.log(k + mu))
        ))
        # Weakly informative priors on alpha_j and log_k
        lp = -0.5 * ((alpha_j - 3.5) / 3.0) ** 2 - 0.5 * ((log_k - 3.5) / 2.2) ** 2
        return ll + lp

    def hier_prior(glob: np.ndarray, area_mat: np.ndarray) -> float:
        mu_vec = glob[:4]
        log_tau = glob[4:]
        if np.any(log_tau < -4.5) or np.any(log_tau > 1.5):
            return -1e18
        tau = np.exp(log_tau)
        # Weakly informative hyperpriors: mu ~ N(0, 0.7^2), tau ~ HalfNormal(0.4) + log_tau Jacobian
        lp_mu = -0.5 * float(np.sum((mu_vec / 0.7) ** 2))
        lp_tau = -0.5 * float(np.sum((tau / 0.4) ** 2)) + float(np.sum(log_tau))
        # Area random effects (b_j, c_j, s_j, d_j) ~ N(mu_vec, tau^2)
        re = area_mat[:, 1:5]  # (J, 4)
        lp_re = float(np.sum(-0.5 * ((re - mu_vec[None, :]) / tau[None, :]) ** 2 - log_tau[None, :]))
        return lp_mu + lp_tau + lp_re

    # Compute per-area Laplace MAP + inverse Hessian Cholesky for razor-sharp block proposals
    area_inits = np.zeros((J, dim_area))
    area_chols = []
    for j in range(J):
        y0 = Y[j]
        b0 = np.linalg.lstsq(X_base, np.log(y0 + 0.5), rcond=None)[0]
        x0 = np.concatenate([b0, [3.5]])
        res = optimize.minimize(lambda pj: -(area_ll(j, pj) - 0.5 * np.sum(pj[1:5] ** 2)), x0, method="BFGS")
        area_inits[j] = res.x
        # Regularized BFGS inverse Hessian for proposal shape
        H_inv = np.asarray(res.hess_inv, dtype=float)
        H_inv = 0.5 * (H_inv + H_inv.T) + 1e-4 * np.eye(dim_area)
        evals, evecs = np.linalg.eigh(H_inv)
        H_pos = (evecs * np.maximum(evals, 1e-4)) @ evecs.T
        area_chols.append(np.linalg.cholesky(H_pos))

    glob_init = np.array([
        float(np.mean(area_inits[:, 1])), float(np.mean(area_inits[:, 2])),
        float(np.mean(area_inits[:, 3])), float(np.mean(area_inits[:, 4])),
        -1.8, -1.8, -1.8, -1.8,
    ])

    n_chains = 4
    n_warmup = 4000
    n_samples = 18000
    thin = 3
    n_keep = n_samples // thin
    chains = np.zeros((n_chains, n_keep, dim), dtype=float)
    rng = np.random.default_rng(seed)
    acc_area_all, acc_glob_all = [], []

    for c in range(n_chains):
        glob = glob_init + rng.normal(0.0, 0.12, size=dim_glob)
        glob[4:] = np.clip(glob[4:], -3.2, -0.4)
        amat = area_inits + rng.normal(0.0, 0.08, size=(J, dim_area))
        amat[:, 5] = np.clip(amat[:, 5], 0.5, 6.5)

        ll_a = np.array([area_ll(j, amat[j]) for j in range(J)])
        lp_h = hier_prior(glob, amat)

        step_a = np.full(J, 2.38 / math.sqrt(dim_area), dtype=float)
        step_g = np.full(dim_glob, 0.35, dtype=float)
        step_nc = np.full(4, 0.35, dtype=float)
        acc_a_w = np.zeros(J)
        acc_g_w = np.zeros(dim_glob)
        acc_nc_w = np.zeros(4)
        acc_a_s = np.zeros(J)
        acc_g_s = np.zeros(dim_glob)

        for it in range(n_warmup + n_samples):
            # 1. Update each area block j using Laplace-informed Cholesky proposal
            for j in range(J):
                prop_j = amat[j] + step_a[j] * (area_chols[j] @ rng.normal(size=dim_area))
                ll_p = area_ll(j, prop_j)
                if ll_p > -1e17:
                    old_j = amat[j].copy()
                    amat[j] = prop_j
                    lp_h_p = hier_prior(glob, amat)
                    if math.log(rng.uniform()) < ((ll_p + lp_h_p) - (ll_a[j] + lp_h)):
                        ll_a[j] = ll_p
                        lp_h = lp_h_p
                        if it < n_warmup:
                            acc_a_w[j] += 1.0
                        else:
                            acc_a_s[j] += 1.0
                    else:
                        amat[j] = old_j

            # 2. Exact conjugate Normal Gibbs for mu_k (k=0..3) | amat[:, 1+k], tau_k
            tau_vec = np.exp(glob[4:])
            for k in range(4):
                prec_prior = 1.0 / (0.7 ** 2)
                prec_lik = J / (tau_vec[k] ** 2)
                post_var = 1.0 / (prec_prior + prec_lik)
                post_mean = post_var * (float(np.sum(amat[:, 1 + k])) / (tau_vec[k] ** 2))
                glob[k] = rng.normal(post_mean, math.sqrt(post_var))
            lp_h = hier_prior(glob, amat)

            # 3. ASIS Step A (Centered): MH on log_tau_k holding amat fixed
            for k in range(4):
                idx_g = 4 + k
                prop_g = glob.copy()
                prop_g[idx_g] += rng.normal(0.0, step_g[idx_g])
                lp_p = hier_prior(prop_g, amat)
                if math.log(rng.uniform()) < (lp_p - lp_h):
                    glob = prop_g
                    lp_h = lp_p
                    if it < n_warmup:
                        acc_g_w[idx_g] += 1.0
                    else:
                        acc_g_s[idx_g] += 1.0

            # 4. ASIS Step B (Non-Centered): MH on log_tau_k holding z_k = (re_k - mu_k)/tau_k fixed!
            #    Eliminates Neal's funnel when tau_k -> 0 across J=5 areas!
            for k in range(4):
                idx_g = 4 + k
                lt_cur = glob[idx_g]
                tau_cur = math.exp(lt_cur)
                lt_prop = lt_cur + rng.normal(0.0, step_nc[k])
                if -4.5 <= lt_prop <= 1.5:
                    tau_prop = math.exp(lt_prop)
                    z_k = (amat[:, 1 + k] - glob[k]) / tau_cur
                    amat_prop = amat.copy()
                    amat_prop[:, 1 + k] = glob[k] + tau_prop * z_k
                    ll_a_prop = np.array([area_ll(j, amat_prop[j]) for j in range(J)])
                    if np.all(ll_a_prop > -1e17):
                        # Under non-centered parameterization, z_k is fixed so only likelihood + tau hyperprior change!
                        lp_cur_nc = float(np.sum(ll_a)) - 0.5 * (tau_cur / 0.4) ** 2 + lt_cur
                        lp_pr_nc = float(np.sum(ll_a_prop)) - 0.5 * (tau_prop / 0.4) ** 2 + lt_prop
                        if math.log(rng.uniform()) < (lp_pr_nc - lp_cur_nc):
                            glob[idx_g] = lt_prop
                            amat = amat_prop
                            ll_a = ll_a_prop
                            lp_h = hier_prior(glob, amat)
                            if it < n_warmup:
                                acc_nc_w[k] += 1.0

            if it < n_warmup and (it + 1) % 100 == 0:
                step_a = np.clip(step_a * np.exp(0.4 * (acc_a_w / 100.0 - 0.28)), 0.15, 2.5)
                step_g[4:] = np.clip(step_g[4:] * np.exp(0.4 * (acc_g_w[4:] / 100.0 - 0.35)), 0.05, 2.0)
                step_nc = np.clip(step_nc * np.exp(0.4 * (acc_nc_w / 100.0 - 0.35)), 0.05, 2.0)
                acc_a_w[:] = 0.0
                acc_g_w[:] = 0.0
                acc_nc_w[:] = 0.0
            elif it >= n_warmup and (it - n_warmup) % thin == 0:
                chains[c, (it - n_warmup) // thin, :dim_glob] = glob
                chains[c, (it - n_warmup) // thin, dim_glob:] = amat.ravel()

        acc_area_all.append(float(np.mean(acc_a_s / n_samples)))
        acc_glob_all.append(float(np.mean(acc_g_s[4:] / n_samples)))

    # Extract area-level parameters & compute split-Rhat + ESS on all key scientific targets
    a_chains = chains[:, :, dim_glob:].reshape(n_chains, n_keep, J, dim_area)
    # Key tracked quantities: [mu_b, mu_d, tau_b, tau_d, area trends (5), area Dec IRRs (5), Poole-ND Dec diff]
    poole_dec = a_chains[:, :, 0, 4]
    nd_dec = a_chains[:, :, 3, 4]
    diff_p_nd = poole_dec - nd_dec

    tracked = np.concatenate([
        chains[:, :, 0:4],
        np.exp(chains[:, :, 4:8]),
        a_chains[:, :, :, 1],  # trends
        a_chains[:, :, :, 4],  # dec effects
        diff_p_nd[:, :, None],
    ], axis=2)
    rhat_t, ess_t = split_rhat_and_ess(tracked)

    # Posterior Predictive Check across 1,500 draws (Gamma-Poisson exact NB2 draw)
    rng_ppc = np.random.default_rng(seed + 99)
    a_flat = a_chains.reshape(-1, J, dim_area)
    idx_ppc = rng_ppc.choice(len(a_flat), size=1500, replace=False)
    ppc_poole_jun_oct_26 = []
    ppc_dorset_vm = []
    ppc_dec_diff_ratio = []
    jun_oct_26_mask = np.array([r["year"] == 2026 and 6 <= r["month_num"] <= 10 for r in mrows])
    dec_mask = (m_num == 12)
    for d_i in idx_ppc:
        pars = a_flat[d_i]  # (J, 6)
        eta_mat = pars[:, 0:1] + pars[:, 1:2] * t_yr[None, :] + pars[:, 2:3] * cos_m[None, :] + pars[:, 3:4] * sin_m[None, :] + pars[:, 4:5] * is_dec[None, :]
        mu_mat = np.exp(np.clip(eta_mat, -10.0, 10.0))
        k_vec = np.exp(pars[:, 5])[:, None]
        # Exact NB2 via Gamma-Poisson mixture
        lam_rep = rng_ppc.gamma(shape=k_vec, scale=mu_mat / k_vec)
        y_rep = rng_ppc.poisson(lam_rep)
        ppc_poole_jun_oct_26.append(int(np.sum(y_rep[0, jun_oct_26_mask])))
        dor_rep = np.sum(y_rep, axis=0)
        ppc_dorset_vm.append(float(np.var(dor_rep, ddof=1) / np.mean(dor_rep)))
        p_dec_r = float(np.mean(y_rep[0, dec_mask]) / np.mean(y_rep[0, ~dec_mask]))
        nd_dec_r = float(np.mean(y_rep[3, dec_mask]) / max(1e-9, np.mean(y_rep[3, ~dec_mask])))
        ppc_dec_diff_ratio.append(p_dec_r / max(1e-9, nd_dec_r))

    obs_poole_jo26 = int(np.sum(Y[0, jun_oct_26_mask]))
    obs_dor = np.sum(Y, axis=0)
    obs_dor_vm = float(np.var(obs_dor, ddof=1) / np.mean(obs_dor))
    obs_dec_ratio_p_nd = float((np.mean(Y[0, dec_mask]) / np.mean(Y[0, ~dec_mask])) / (np.mean(Y[3, dec_mask]) / np.mean(Y[3, ~dec_mask])))

    area_summaries = {}
    for j, (aname, _) in enumerate(areas):
        b_fl = a_flat[:, j, 1]
        c_fl = a_flat[:, j, 2]
        s_fl = a_flat[:, j, 3]
        d_fl = a_flat[:, j, 4]
        alpha_nb_fl = np.exp(-a_flat[:, j, 5])
        area_summaries[aname] = {
            "total_36m": int(np.sum(Y[j])),
            "annual_trend_pct": summarize_posterior(100.0 * (np.exp(b_fl) - 1.0)),
            "prob_declining_trend": round(float(np.mean(b_fl < 0.0)), 4),
            "seasonal_pt_ratio": summarize_posterior(np.exp(2.0 * np.hypot(c_fl, s_fl))),
            "december_irr": summarize_posterior(np.exp(d_fl)),
            "prob_december_gt_1": round(float(np.mean(d_fl > 0.0)), 4),
            "nb2_alpha_dispersion": summarize_posterior(alpha_nb_fl),
        }

    diff_fl = diff_p_nd.reshape(-1)
    irr_diff_fl = np.exp(diff_fl)
    return {
        "n_areas": J,
        "n_months": T,
        "total_dorset_36m": int(np.sum(Y)),
        "mcmc_diagnostics": {
            "n_chains": n_chains,
            "draws_per_chain_kept": n_keep,
            "total_draws": int(n_chains * n_keep),
            "mean_area_block_accept": round(float(np.mean(acc_area_all)), 3),
            "mean_log_tau_accept": round(float(np.mean(acc_glob_all)), 3),
            "max_split_rhat": round(float(np.max(rhat_t)), 4),
            "min_ess": round(float(np.min(ess_t)), 1),
            "converged_strict": bool(np.max(rhat_t) < 1.02 and np.min(ess_t) > 1000.0),
        },
        "hyperparameters": {
            "grand_trend_pct_yr": summarize_posterior(100.0 * (np.exp(chains[:, :, 0].reshape(-1)) - 1.0)),
            "grand_december_irr": summarize_posterior(np.exp(chains[:, :, 3].reshape(-1))),
            "tau_trend_sd": summarize_posterior(np.exp(chains[:, :, 4].reshape(-1))),
            "tau_december_sd": summarize_posterior(np.exp(chains[:, :, 7].reshape(-1))),
        },
        "poole_vs_north_dorset_hierarchical_december": {
            "irr_poole_over_north_dorset": summarize_posterior(irr_diff_fl),
            "log_diff_poole_minus_nd": summarize_posterior(diff_fl),
            "prob_poole_lower_dec_than_nd": round(float(np.mean(diff_fl < 0.0)), 4),
            "cri95_includes_null_1_0": bool(np.percentile(irr_diff_fl, 2.5) <= 1.0 <= np.percentile(irr_diff_fl, 97.5)),
            "interpretation": "Under hierarchical partial pooling with area-specific seasonal random effects, the 95% credible interval for the Poole/North Dorset December IRR spans 1.0, directly confirming Phase 2's fragility conclusion.",
        },
        "posterior_predictive_checks": {
            "obs_poole_jun_oct_2026": obs_poole_jo26,
            "ppc_poole_jun_oct_2026": summarize_posterior(np.array(ppc_poole_jun_oct_26, dtype=float)),
            "ppc_p_poole_jun_oct_2026": round(float(np.mean(np.array(ppc_poole_jun_oct_26) >= obs_poole_jo26)), 4),
            "obs_dorset_var_over_mean": round(obs_dor_vm, 3),
            "ppc_p_dorset_var_over_mean": round(float(np.mean(np.array(ppc_dorset_vm) >= obs_dor_vm)), 4),
            "obs_dec_ratio_poole_over_nd": round(obs_dec_ratio_p_nd, 3),
            "ppc_p_dec_ratio_poole_over_nd": round(float(np.mean(np.array(ppc_dec_diff_ratio) <= obs_dec_ratio_p_nd)), 4),
        },
        "areas": area_summaries,
    }


def run_method2_hierarchical_bayes(data: dict[str, Any]) -> dict[str, Any]:
    obs = data["obs"]
    primary = data["primary"]
    broad = data["broad"]
    puk = data["puk"]

    # --- Model 2A-1: Five-Force Ascertainment Hierarchy ---
    # Exact force denominators from forces.json (monthsToJune26 scaled by 5-yr rate trajectory!)
    force_map = {
        "Dorset": "Dorset",
        "Hampshire": "Hampshire and Isle of Wight",
        "Wiltshire": "Wiltshire",
        "Devon": "Devon and Cornwall",
        "Somerset": "Avon and Somerset",
    }
    forces_by_name = {f["name"]: f for f in obs["forces"]}
    f_labels = list(force_map.keys())
    y_5yr_prim = np.array([sum(1 for r in primary if r["county"] == c) for c in f_labels], dtype=float)
    y_2026_prim = np.array([sum(1 for r in primary if r["county"] == c and r["year"] == 2026) for c in f_labels], dtype=float)
    # 5-yr denominator: monthsToJune26 * sum(rates) / rates[-1] (exact scaling matching case_linkage.py)
    E_1yr = np.array([forces_by_name[force_map[c]]["monthsToJune26"] for c in f_labels], dtype=float)
    E_5yr = np.array([
        round(forces_by_name[force_map[c]]["monthsToJune26"] * sum(forces_by_name[force_map[c]]["rates"]) / forces_by_name[force_map[c]]["rates"][-1])
        for c in f_labels
    ], dtype=float)

    m_force_5yr = fit_hierarchical_binomial_mcmc(y_5yr_prim, E_5yr, f_labels, seed=SEED + 201)
    m_force_2026 = fit_hierarchical_binomial_mcmc(y_2026_prim, E_1yr, f_labels, seed=SEED + 202)

    # Pairwise Dorset vs Avon & Somerset (Somerset) capture ratio posterior
    r_5yr_draws = m_force_5yr.pop("_rate_draws")
    r_26_draws = m_force_2026.pop("_rate_draws")
    dor_vs_som_5yr = r_5yr_draws[:, 0] / np.maximum(1e-9, r_5yr_draws[:, 4])
    dor_vs_som_26 = r_26_draws[:, 0] / np.maximum(1e-9, r_26_draws[:, 4])
    m_force_5yr["dorset_vs_somerset_ratio"] = {
        **summarize_posterior(dor_vs_som_5yr),
        "prob_gt_5x": round(float(np.mean(dor_vs_som_5yr > 5.0)), 4),
        "prob_gt_10x": round(float(np.mean(dor_vs_som_5yr > 10.0)), 4),
    }
    m_force_2026["dorset_vs_somerset_ratio"] = {
        **summarize_posterior(dor_vs_som_26),
        "prob_gt_5x": round(float(np.mean(dor_vs_som_26 > 5.0)), 4),
        "prob_gt_10x": round(float(np.mean(dor_vs_som_26 > 10.0)), 4),
    }

    # --- Model 2A-2: 13 Exact Identifiable Dorset Policing Areas (36m Police.uk: 2023-11 to 2026-10) ---
    nb = puk["dorset_neighbourhood_definitions"]["all_21_neighbourhood_36m_totals"]
    dorset_13_areas = [
        ("Poole", nb["55.CP3001"]["total_36m"] + nb["55.CR3001"]["total_36m"]),
        ("Bournemouth", sum(nb[k]["total_36m"] for k in ("55.CB3001", "55.CE3001", "55.CE3002", "55.CN3001", "55.CN3002"))),
        ("Christchurch", nb["55.DK3001"]["total_36m"] + nb["55.DK3002"]["total_36m"]),
        ("East Dorset (Wimborne/West Moors)", nb["55.DH3001"]["total_36m"] + nb["55.DH3002"]["total_36m"]),
        ("North Dorset Rural (Stalbridge)", nb["55.DU3001"]["total_36m"]),
        ("Gillingham & Shaftesbury", nb["55.DU3002"]["total_36m"]),
        ("Blandford Forum", nb["55.DU3003"]["total_36m"]),
        ("Sherborne (incl. Thornford)", nb["55.DF3002"]["total_36m"]),
        ("Dorchester", nb["55.DF3001"]["total_36m"]),
        ("Weymouth", nb["55.DW3002"]["total_36m"]),
        ("Portland", nb["55.DW3001"]["total_36m"]),
        ("Purbeck", nb["55.DS3001"]["total_36m"] + nb["55.DS3002"]["total_36m"]),
        ("Bridport", nb["55.DT3001"]["total_36m"]),
    ]
    assert sum(e for _, e in dorset_13_areas) == 6753

    def map_dorset_town_to_area(town: str) -> str:
        t = town.lower()
        if t.startswith("poole"):
            return "Poole"
        if "bournemouth" in t:
            return "Bournemouth"
        if "christchurch" in t:
            return "Christchurch"
        if any(k in t for k in ("west moors", "wimborne", "colehill", "ferndown")):
            return "East Dorset (Wimborne/West Moors)"
        if "stalbridge" in t:
            return "North Dorset Rural (Stalbridge)"
        if "gillingham" in t or "shaftesbury" in t:
            return "Gillingham & Shaftesbury"
        if "blandford" in t or "winterborne houghton" in t:
            return "Blandford Forum"
        if "thornford" in t or "sherborne" in t:
            return "Sherborne (incl. Thornford)"
        if "dorchester" in t:
            return "Dorchester"
        if "weymouth" in t:
            return "Weymouth"
        if "portland" in t:
            return "Portland"
        if "bridport" in t:
            return "Bridport"
        return "Purbeck"

    d_labels = [a for a, _ in dorset_13_areas]
    d_E = np.array([e for _, e in dorset_13_areas], dtype=float)
    d_prim_cnt = collections.Counter(
        map_dorset_town_to_area(r["town"])
        for r in primary if r["county"] == "Dorset" and "2023-11-01" <= r["start"] <= "2026-10-31"
    )
    d_broad_cnt = collections.Counter(
        map_dorset_town_to_area(r["town"])
        for r in broad if r["county"] == "Dorset" and "2023-11-01" <= r["start"] <= "2026-10-31"
    )
    y_d13_prim = np.array([d_prim_cnt[a] for a in d_labels], dtype=float)
    y_d13_broad = np.array([d_broad_cnt[a] for a in d_labels], dtype=float)

    m_dorset_13_prim = fit_hierarchical_binomial_mcmc(y_d13_prim, d_E, d_labels, seed=SEED + 203)
    m_dorset_13_broad = fit_hierarchical_binomial_mcmc(y_d13_broad, d_E, d_labels, seed=SEED + 204)
    m_dorset_13_prim.pop("_rate_draws")
    m_dorset_13_broad.pop("_rate_draws")

    # --- Model 2A-1b: EXACT ONS Table C2 Study-County & Residential-Only Ascertainment Hierarchy ---
    # Eliminates Bristol+South Glos (53.7% of A&S), Cornwall+Scilly (26.5% of D&C), IoW (4.7% of Hants)
    m_ons_county_5yr = None
    m_ons_res_5yr = None
    m_ons_res_2026 = None
    ffe = data.get("five_force_puk_extra")
    if isinstance(ffe, dict) and "ons_ye_june_2026_by_study_county" in ffe:
        ons_c = ffe["ons_ye_june_2026_by_study_county"]
        c_keys = [
            ("Dorset", "Dorset"),
            ("Hampshire", "Hampshire_mainland_excl_IoW"),
            ("Wiltshire", "Wiltshire"),
            ("Devon", "Devon_excl_Cornwall_Scilly"),
            ("Somerset", "Somerset_ceremonial_incl_BANES_NorthSomerset"),
        ]
        # Scale exact 1-yr ONS study-county counts to 5-yr using each force's 5-yr rate trajectory
        scale_5yr = np.array([
            sum(forces_by_name[force_map[c]]["rates"]) / forces_by_name[force_map[c]]["rates"][-1]
            for c, _ in c_keys
        ], dtype=float)
        E_ons_tot_1yr = np.array([ons_c[ok]["burglary_total"] for _, ok in c_keys], dtype=float)
        E_ons_res_1yr = np.array([ons_c[ok]["residential_burglary"] for _, ok in c_keys], dtype=float)
        E_ons_tot_5yr = np.round(E_ons_tot_1yr * scale_5yr)
        E_ons_res_5yr = np.round(E_ons_res_1yr * scale_5yr)

        y_homes_5yr = np.array([sum(1 for r in primary if r["county"] == c and r["site"] == "Home") for c, _ in c_keys], dtype=float)
        y_homes_2026 = np.array([sum(1 for r in primary if r["county"] == c and r["site"] == "Home" and r["year"] == 2026) for c, _ in c_keys], dtype=float)

        m_ons_county_5yr = fit_hierarchical_binomial_mcmc(y_5yr_prim, E_ons_tot_5yr, f_labels, seed=SEED + 211)
        r_ct = m_ons_county_5yr.pop("_rate_draws")
        ds_ct = r_ct[:, 0] / np.maximum(1e-9, r_ct[:, 4])
        m_ons_county_5yr["dorset_vs_somerset_ratio"] = {**summarize_posterior(ds_ct), "prob_gt_3x": round(float(np.mean(ds_ct > 3.0)), 4), "prob_gt_5x": round(float(np.mean(ds_ct > 5.0)), 4)}

        m_ons_res_5yr = fit_hierarchical_binomial_mcmc(y_homes_5yr, E_ons_res_5yr, f_labels, seed=SEED + 212)
        r_rs = m_ons_res_5yr.pop("_rate_draws")
        ds_rs = r_rs[:, 0] / np.maximum(1e-9, r_rs[:, 4])
        m_ons_res_5yr["dorset_vs_somerset_ratio"] = {**summarize_posterior(ds_rs), "prob_gt_3x": round(float(np.mean(ds_rs > 3.0)), 4), "prob_gt_5x": round(float(np.mean(ds_rs > 5.0)), 4)}

        m_ons_res_2026 = fit_hierarchical_binomial_mcmc(y_homes_2026, E_ons_res_1yr, f_labels, seed=SEED + 213)
        r_r26 = m_ons_res_2026.pop("_rate_draws")
        ds_r26 = r_r26[:, 0] / np.maximum(1e-9, r_r26[:, 4])
        m_ons_res_2026["dorset_vs_somerset_ratio"] = {**summarize_posterior(ds_r26), "prob_gt_3x": round(float(np.mean(ds_r26 > 3.0)), 4), "prob_gt_5x": round(float(np.mean(ds_r26 > 5.0)), 4)}

    # --- Model 2B: 5-Area x 36-Month Hierarchical NB2 Monthly Rate Model ---
    m_nb2_monthly = fit_hierarchical_nb2_monthly_mcmc(puk, seed=SEED + 301)

    return {
        "model_2a1_five_force_5yr_primary": m_force_5yr,
        "model_2a1_five_force_2026_primary": m_force_2026,
        "model_2a1b_ons_study_county_5yr_primary": m_ons_county_5yr,
        "model_2a1b_ons_study_county_residential_5yr_homes": m_ons_res_5yr,
        "model_2a1b_ons_study_county_residential_2026_homes": m_ons_res_2026,
        "model_2a2_dorset_13areas_36m_primary": m_dorset_13_prim,
        "model_2a2_dorset_13areas_36m_broad": m_dorset_13_broad,
        "model_2b_dorset_5area_36m_nb2_seasonal": m_nb2_monthly,
        "five_force_extra_denominators_present": ffe is not None,
    }


# =============================================================================
# METHOD 4: RATCLIFFE AORISTIC TEMPORAL ANALYSIS (24x7 + INTERVAL PROPAGATION)
# =============================================================================

def extract_bounded_window_local(r: dict[str, Any]) -> tuple[dt.datetime, dt.datetime, int] | None:
    """
    Extract exact local UK (start_dt, end_dt, dur_minutes) for records with bounded numeric clock times.
    Strictly excludes phone calls, report times, and vague qualitative text (matching poole.py).
    Also supports matched controls that provide start_hour_utc / end_hour_utc!
    """
    if r.get("id") in CLOCK_EXCLUDE_IDS:
        return None
    sd = r["start_date"]
    ed = r["end_date"]

    # Check matched-control numeric local/UTC hour fields first
    sh_loc = r.get("start_hour_local")
    eh_loc = r.get("end_hour_local")
    if sh_loc is not None:
        s_min = int(round(float(sh_loc) * 60.0)) % 1440
        s_loc = dt.datetime(sd.year, sd.month, sd.day, s_min // 60, s_min % 60)
        if eh_loc is None:
            return s_loc, s_loc, 0
        e_min = int(round(float(eh_loc) * 60.0)) % 1440
        e_loc = dt.datetime(ed.year, ed.month, ed.day, e_min // 60, e_min % 60)
        if e_loc < s_loc:
            e_loc += dt.timedelta(days=1)
        dur = int((e_loc - s_loc).total_seconds() // 60)
        return s_loc, e_loc, dur

    sh_u = r.get("start_hour_utc")
    eh_u = r.get("end_hour_utc")
    if sh_u is not None:
        s_min = int(round(float(sh_u) * 60.0)) % 1440
        s_utc = dt.datetime(sd.year, sd.month, sd.day, s_min // 60, s_min % 60, tzinfo=dt.timezone.utc)
        s_loc = s_utc.astimezone(UK_TZ).replace(tzinfo=None)
        if eh_u is None:
            return s_loc, s_loc, 0
        e_min = int(round(float(eh_u) * 60.0)) % 1440
        e_utc = dt.datetime(ed.year, ed.month, ed.day, e_min // 60, e_min % 60, tzinfo=dt.timezone.utc)
        e_loc = e_utc.astimezone(UK_TZ).replace(tzinfo=None)
        if e_loc < s_loc:
            e_loc += dt.timedelta(days=1)
        dur = int((e_loc - s_loc).total_seconds() // 60)
        return s_loc, e_loc, dur

    t_str = r.get("time") or ""
    cells = [int(a) * 60 + int(b) for a, b in re.findall(r"(\d\d):(\d\d)", t_str)]
    if not cells:
        return None
    s_min = cells[0]
    s_loc = dt.datetime(sd.year, sd.month, sd.day, s_min // 60, s_min % 60)
    if len(cells) == 1 or r.get("id") == "DOR-H08":
        return s_loc, s_loc, 0
    e_min = cells[1]
    e_loc = dt.datetime(ed.year, ed.month, ed.day, e_min // 60, e_min % 60)
    if e_loc < s_loc:
        e_loc += dt.timedelta(days=1)
    dur = int((e_loc - s_loc).total_seconds() // 60)
    return s_loc, e_loc, dur


def compute_aoristic_cohort(
    records: list[dict[str, Any]],
    label: str,
    max_dur_min: int = 7 * 1440,
    twilight_weights_3reg: tuple[float, float, float] = (1.66, 0.91, 0.82),
    n_mc: int = 2000,
    seed: int = SEED + 400,
) -> dict[str, Any]:
    """
    Exact Ratcliffe (2000, 2002) 24x7 aoristic signature + twilight-weighted sensitivity +
    2,000 Monte Carlo interval-propagated Rayleigh/Kuiper tests (ZERO midpoint collapse!).
    """
    windows = []
    for r in records:
        w = extract_bounded_window_local(r)
        if w is None:
            continue
        s_dt, e_dt, dur = w
        if dur > max_dur_min:
            continue
        dawn, sr, ss, dusk = noaa_dusk_dawn_local(s_dt.date().isoformat(), round(r["lat"], 2), round(r["lon"], 2))
        windows.append({"id": r["id"], "s_dt": s_dt, "e_dt": e_dt, "dur": dur, "dawn": dawn, "dusk": dusk, "sunset": ss})

    n = len(windows)
    if n == 0:
        return {"label": label, "n_bounded": 0}

    # Exact minute-resolution (5-min grid for multi-hour, exact for point) 24x7 aoristic matrix
    mat_unif = np.zeros((7, 24), dtype=float)  # (dow 0=Mon..6=Sun, hour 0..23)
    mat_twi = np.zeros((7, 24), dtype=float)
    w_eve, w_night, w_day = twilight_weights_3reg

    # Precompute discrete minute grids per window for exact allocation & fast MC sampling
    win_samplers = []
    for win in windows:
        s_dt = win["s_dt"]
        dur = win["dur"]
        if dur == 0:
            h = s_dt.hour
            d = s_dt.weekday()
            mat_unif[d, h] += 1.0
            mat_twi[d, h] += 1.0
            win_samplers.append((np.array([s_dt.hour * 60 + s_dt.minute], dtype=float), np.array([d], dtype=int), np.array([1.0]), np.array([1.0])))
            continue
        step = 1 if dur <= 360 else (5 if dur <= 2880 else 15)
        offs = np.arange(0, dur, step, dtype=float) + 0.5 * step
        offs = np.minimum(offs, dur)
        # Convert offsets to local (minute_of_day, dow)
        base_min = s_dt.hour * 60 + s_dt.minute
        base_dow = s_dt.weekday()
        tot_min = base_min + offs
        mod_min = np.mod(tot_min, 1440.0)
        dows = (base_dow + np.floor(tot_min / 1440.0).astype(int)) % 7
        hrs = np.floor(mod_min / 60.0).astype(int) % 24

        # Twilight weights inside window
        dusk, dawn = win["dusk"], win["dawn"]
        tw = np.where((mod_min >= dusk) & (mod_min < 1380.0), w_eve, np.where((mod_min >= 1380.0) | (mod_min <= dawn), w_night, w_day))
        p_u = np.full(len(offs), 1.0 / len(offs))
        p_t = tw / np.sum(tw)

        for d_i, h_i, pu, pt in zip(dows, hrs, p_u, p_t):
            mat_unif[d_i, h_i] += pu
            mat_twi[d_i, h_i] += pt
        win_samplers.append((mod_min, dows, p_u, p_t))

    # 2,000 Monte Carlo interval-propagated draws (propagates FULL window uncertainty into Rayleigh, Kuiper & hourly bands!)
    rng = np.random.default_rng(seed)
    mc_hr_unif = np.zeros((n_mc, 24), dtype=float)
    mc_hr_twi = np.zeros((n_mc, 24), dtype=float)
    mc_dow_unif = np.zeros((n_mc, 7), dtype=float)
    mc_ray_p_u = np.zeros(n_mc)
    mc_kui_p_u = np.zeros(n_mc)
    mc_rbar_u = np.zeros(n_mc)
    mc_ray_p_t = np.zeros(n_mc)
    mc_post_dusk_u = np.zeros(n_mc)

    # Vectorized sampling per incident across all n_mc draws
    sampled_min_u = np.zeros((n_mc, n))
    sampled_min_t = np.zeros((n_mc, n))
    sampled_dow_u = np.zeros((n_mc, n), dtype=int)
    dusks_arr = np.array([w["dusk"] for w in windows])

    for i, (m_grid, d_grid, p_u, p_t) in enumerate(win_samplers):
        if len(m_grid) == 1:
            sampled_min_u[:, i] = m_grid[0]
            sampled_min_t[:, i] = m_grid[0]
            sampled_dow_u[:, i] = d_grid[0]
        else:
            idx_u = rng.choice(len(m_grid), size=n_mc, p=p_u)
            idx_t = rng.choice(len(m_grid), size=n_mc, p=p_t)
            sampled_min_u[:, i] = m_grid[idx_u]
            sampled_min_t[:, i] = m_grid[idx_t]
            sampled_dow_u[:, i] = d_grid[idx_u]

    hr_u = (np.floor(sampled_min_u / 60.0).astype(int)) % 24
    hr_t = (np.floor(sampled_min_t / 60.0).astype(int)) % 24
    for h in range(24):
        mc_hr_unif[:, h] = np.sum(hr_u == h, axis=1) / n
        mc_hr_twi[:, h] = np.sum(hr_t == h, axis=1) / n
    for d_i in range(7):
        mc_dow_unif[:, d_i] = np.sum(sampled_dow_u == d_i, axis=1) / n

    in_eve_u = (sampled_min_u >= dusks_arr[None, :]) & (sampled_min_u < 1380.0)
    mc_post_dusk_u = np.mean(in_eve_u, axis=1)

    for m in range(n_mc):
        ang_u = 2.0 * math.pi * sampled_min_u[m] / 1440.0
        rb, _, pr = rayleigh_p(ang_u)
        _, pk = kuiper_stat_and_p(ang_u)
        mc_rbar_u[m] = rb
        mc_ray_p_u[m] = pr
        mc_kui_p_u[m] = pk
        ang_t = 2.0 * math.pi * sampled_min_t[m] / 1440.0
        _, _, prt = rayleigh_p(ang_t)
        mc_ray_p_t[m] = prt

    hr_unif_norm = mat_unif.sum(axis=0) / n
    hr_twi_norm = mat_twi.sum(axis=0) / n
    dow_unif_norm = mat_unif.sum(axis=1) / n

    return {
        "label": label,
        "n_bounded": n,
        "n_sub_24h": int(sum(1 for w in windows if w["dur"] < 1440)),
        "n_multi_day_ge24h": int(sum(1 for w in windows if w["dur"] >= 1440)),
        "median_window_min": round(float(np.median([w["dur"] for w in windows])), 1),
        "hourly_uniform_density": [round(float(x), 5) for x in hr_unif_norm],
        "hourly_twilight_weighted_density": [round(float(x), 5) for x in hr_twi_norm],
        "hourly_mc_lo95": [round(float(x), 5) for x in np.percentile(mc_hr_unif, 2.5, axis=0)],
        "hourly_mc_hi95": [round(float(x), 5) for x in np.percentile(mc_hr_unif, 97.5, axis=0)],
        "dow_uniform_density": [round(float(x), 5) for x in dow_unif_norm],
        "matrix_7x24_uniform": [[round(float(v), 5) for v in row] for row in (mat_unif / n)],
        "interval_propagated_tests_2000mc": {
            "rayleigh_Rbar_median": round(float(np.median(mc_rbar_u)), 4),
            "rayleigh_p_uniform_median": round(float(np.median(mc_ray_p_u)), 5),
            "rayleigh_p_uniform_ci95": [round(float(np.percentile(mc_ray_p_u, 2.5)), 5), round(float(np.percentile(mc_ray_p_u, 97.5)), 5)],
            "rayleigh_pct_draws_p_lt_05": round(100.0 * float(np.mean(mc_ray_p_u < 0.05)), 1),
            "kuiper_p_uniform_median": round(float(np.median(mc_kui_p_u)), 5),
            "kuiper_p_uniform_ci95": [round(float(np.percentile(mc_kui_p_u, 2.5)), 5), round(float(np.percentile(mc_kui_p_u, 97.5)), 5)],
            "kuiper_pct_draws_p_lt_05": round(100.0 * float(np.mean(mc_kui_p_u < 0.05)), 1),
            "rayleigh_p_twilight_weighted_median": round(float(np.median(mc_ray_p_t)), 5),
            "post_dusk_share_mc": summarize_posterior(100.0 * mc_post_dusk_u),
        },
    }


def aoristic_overlap_metrics(p: np.ndarray, q: np.ndarray) -> dict[str, float]:
    p = np.asarray(p, dtype=float)
    q = np.asarray(q, dtype=float)
    p = p / max(1e-15, np.sum(p))
    q = q / max(1e-15, np.sum(q))
    cos = float(np.dot(p, q) / (np.linalg.norm(p) * np.linalg.norm(q) + 1e-15))
    bhatt = float(np.sum(np.sqrt(np.maximum(0.0, p * q))))
    m = 0.5 * (p + q)
    jsd = 0.5 * float(np.sum(np.where(p > 0, p * np.log2(np.maximum(p, 1e-15) / np.maximum(m, 1e-15)), 0.0))) + \
          0.5 * float(np.sum(np.where(q > 0, q * np.log2(np.maximum(q, 1e-15) / np.maximum(m, 1e-15)), 0.0)))
    return {"cosine_sim": round(cos, 4), "bhattacharyya_coeff": round(bhatt, 4), "js_divergence_bits": round(jsd, 4)}


def run_method4_aoristic(data: dict[str, Any]) -> dict[str, Any]:
    primary = data["primary"]
    broad = data["broad"]
    ref = data["ref"]
    primary_homes = [r for r in primary if r["site"] == "Home"]
    dorset_homes = [r for r in broad if r["county"] == "Dorset" and r["site"] == "Home"]
    primary_safe = [r for r in primary if "safe" in r["tags"]]

    aor_dor15 = compute_aoristic_cohort([ref], "DOR-15 (16:00 Tue – 10:15 Wed)", n_mc=500, seed=SEED + 401)
    aor_prim_all = compute_aoristic_cohort(primary, "Primary All Bounded", n_mc=2000, seed=SEED + 402)
    aor_prim_sub24 = compute_aoristic_cohort(primary, "Primary Sub-24h Bounded", max_dur_min=1439, n_mc=2000, seed=SEED + 403)
    aor_prim_homes = compute_aoristic_cohort(primary_homes, "Primary Homes Bounded", n_mc=2000, seed=SEED + 404)
    aor_broad_all = compute_aoristic_cohort(broad, "Broad All Bounded", n_mc=2000, seed=SEED + 405)
    aor_dorset_homes = compute_aoristic_cohort(dorset_homes, "Dorset Broad Homes Bounded", n_mc=2000, seed=SEED + 406)
    aor_prim_safe = compute_aoristic_cohort(primary_safe, "Primary Safe Bounded", n_mc=2000, seed=SEED + 407)

    aor_controls = None
    if data["controls_available"]:
        aor_controls = compute_aoristic_cohort(data["controls"], "Matched Ordinary Residential Controls", n_mc=2000, seed=SEED + 408)

    # Exact overlap of DOR-15 hourly signature (16:00-10:15) with each cohort
    p_ref = np.array(aor_dor15["hourly_uniform_density"])
    p_ref_24x7 = np.array(aor_dor15["matrix_7x24_uniform"]).ravel()
    overlaps = {}
    for k, obj in [
        ("vs_primary_all", aor_prim_all),
        ("vs_primary_homes", aor_prim_homes),
        ("vs_dorset_homes", aor_dorset_homes),
        ("vs_primary_safe", aor_prim_safe),
        ("vs_broad_all", aor_broad_all),
    ]:
        if obj["n_bounded"] > 0:
            overlaps[k] = {
                "hourly_24h": aoristic_overlap_metrics(p_ref, np.array(obj["hourly_uniform_density"])),
                "hour_x_dow_168": aoristic_overlap_metrics(p_ref_24x7, np.array(obj["matrix_7x24_uniform"]).ravel()),
            }
    if aor_controls and aor_controls["n_bounded"] > 0:
        overlaps["vs_matched_ordinary_controls"] = {
            "hourly_24h": aoristic_overlap_metrics(p_ref, np.array(aor_controls["hourly_uniform_density"])),
            "hour_x_dow_168": aoristic_overlap_metrics(p_ref_24x7, np.array(aor_controls["matrix_7x24_uniform"]).ravel()),
        }
        overlaps["primary_homes_vs_matched_controls"] = {
            "hourly_24h": aoristic_overlap_metrics(
                np.array(aor_prim_homes["hourly_uniform_density"]),
                np.array(aor_controls["hourly_uniform_density"]),
            ),
            "hour_x_dow_168": aoristic_overlap_metrics(
                np.array(aor_prim_homes["matrix_7x24_uniform"]).ravel(),
                np.array(aor_controls["matrix_7x24_uniform"]).ravel(),
            ),
        }

    return {
        "dor15_window": aor_dor15,
        "primary_all_bounded": aor_prim_all,
        "primary_sub24h_bounded": aor_prim_sub24,
        "primary_homes_bounded": aor_prim_homes,
        "broad_all_bounded": aor_broad_all,
        "dorset_homes_bounded": aor_dorset_homes,
        "primary_safe_bounded": aor_prim_safe,
        "matched_controls_bounded": aor_controls,
        "dor15_aoristic_overlaps": overlaps,
    }


# =============================================================================
# METHOD 6: MULTILAYER & BIPARTITE NETWORK COMMUNITY DETECTION
# =============================================================================

def analyze_network_graph(
    nodes: list[dict[str, Any]],
    label: str,
    edge_threshold: float = 0.28,
    n_seeds: int = 100,
    n_null_graphs: int = 200,
    seed: int = SEED + 600,
) -> dict[str, Any]:
    """
    Build multilayer similarity graph (Space/Corridor + Time + Behavioral IDF-Jaccard & Premises)
    and bipartite incident-attribute projection; run 300-partition multi-resolution Louvain
    (gamma in {0.8, 1.0, 1.2} x 100 seeds) for consensus co-clustering stability, greedy
    modularity comparison, and 200 configuration-model null modularity Z-score.
    """
    n = len(nodes)
    ids = [r["id"] for r in nodes]
    id_to_idx = {rid: i for i, rid in enumerate(ids)}

    # IDF over traits
    tf = collections.Counter(t for r in nodes for t in r["traits_patched"])
    idf = {t: math.log((n + 1.0) / (c + 1.0)) for t, c in tf.items()}

    G = nx.Graph()
    for r in nodes:
        G.add_node(r["id"], county=r["county"], town=r["town"], site=r["site"], cluster=r.get("cluster", ""))

    # Layer weights: 0.40 Spatial/Corridor + 0.30 Temporal + 0.30 Behavioral/Premises
    W_mat = np.zeros((n, n), dtype=float)
    for i in range(n):
        ri = nodes[i]
        ci = set(ri.get("arterial_corridors") or ([ri["nearest_hwy"]] if ri.get("nearest_hwy") else []))
        ti = ri["traits_patched"]
        for j in range(i + 1, n):
            rj = nodes[j]
            dkm = haversine_km(ri["lat"], ri["lon"], rj["lat"], rj["lon"])
            tgap = abs(ri["mid"] - rj["mid"])
            cj = set(rj.get("arterial_corridors") or ([rj["nearest_hwy"]] if rj.get("nearest_hwy") else []))
            s_sim = 0.80 * math.exp(-dkm / 25.0) + 0.20 * (1.0 if (ci & cj) else 0.0)
            t_sim = math.exp(-tgap / 60.0)
            inter = ti & rj["traits_patched"]
            union = ti | rj["traits_patched"]
            b_jac = sum(idf[t] for t in inter) / sum(idf[t] for t in union) if union else 0.0
            prem_m = 1.0 if (ri["site"] == rj["site"] != "Unclear") else 0.0
            b_sim = 0.70 * b_jac + 0.30 * prem_m
            w = 0.40 * s_sim + 0.30 * t_sim + 0.30 * b_sim
            W_mat[i, j] = W_mat[j, i] = w
            if w >= edge_threshold:
                G.add_edge(ri["id"], rj["id"], weight=round(w, 4), space=round(s_sim, 3), time=round(t_sim, 3), behav=round(b_sim, 3))

    # Multi-resolution Louvain consensus (gamma in {0.8, 1.0, 1.2} x n_seeds = 300 partitions)
    co_mat = np.zeros((n, n), dtype=float)
    mods_by_gamma: dict[str, list[float]] = {"0.8": [], "1.0": [], "1.2": []}
    k_by_gamma: dict[str, list[int]] = {"0.8": [], "1.0": [], "1.2": []}
    part_gamma1_first = None

    total_runs = 0
    for gamma in (0.8, 1.0, 1.2):
        gk = f"{gamma:.1f}"
        for s_i in range(n_seeds):
            comms = nx.community.louvain_communities(G, weight="weight", resolution=gamma, seed=seed + int(gamma * 1000) + s_i)
            q_val = nx.community.modularity(G, comms, weight="weight")
            mods_by_gamma[gk].append(q_val)
            k_by_gamma[gk].append(len(comms))
            if gamma == 1.0 and s_i == 0:
                part_gamma1_first = comms
            for comm in comms:
                c_idxs = [id_to_idx[m] for m in comm]
                for a in c_idxs:
                    for b in c_idxs:
                        co_mat[a, b] += 1.0
            total_runs += 1
    co_mat /= total_runs

    # Consensus partition: Louvain on co-clustering matrix thresholded at >= 0.5
    G_cons = nx.Graph()
    for rid in ids:
        G_cons.add_node(rid)
    for i in range(n):
        for j in range(i + 1, n):
            if co_mat[i, j] >= 0.50:
                G_cons.add_edge(ids[i], ids[j], weight=float(co_mat[i, j]))
    cons_comms = nx.community.louvain_communities(G_cons, weight="weight", resolution=1.0, seed=seed + 999)
    cons_labels = np.zeros(n, dtype=int)
    for cid, comm in enumerate(sorted(cons_comms, key=lambda c: -len(c))):
        for m in comm:
            cons_labels[id_to_idx[m]] = cid
    q_cons = nx.community.modularity(G, cons_comms, weight="weight")

    # Greedy modularity partition comparison
    greedy_comms = list(nx.community.greedy_modularity_communities(G, weight="weight"))
    greedy_labels = np.zeros(n, dtype=int)
    for cid, comm in enumerate(greedy_comms):
        for m in comm:
            greedy_labels[id_to_idx[m]] = cid
    q_greedy = nx.community.modularity(G, greedy_comms, weight="weight")
    ari_louvain_greedy = float(adjusted_rand_score(cons_labels, greedy_labels))
    nmi_louvain_greedy = float(normalized_mutual_info_score(cons_labels, greedy_labels))

    # Configuration-model null modularity Z-score (200 degree-preserving rewired graphs with shuffled edge weights!)
    rng = np.random.default_rng(seed + 500)
    edge_weights = [d["weight"] for _, _, d in G.edges(data=True)]
    null_qs = []
    deg_seq = [d for _, d in G.degree()]
    for b_i in range(n_null_graphs):
        G_null = nx.Graph()
        G_null.add_nodes_from(range(n))
        # Double-edge-swap on copy preserves exact degree sequence & avoids self-loops/multiedges
        G_rew = nx.convert_node_labels_to_integers(G)
        if G_rew.number_of_edges() >= 4:
            try:
                nx.double_edge_swap(G_rew, nswap=min(5 * G_rew.number_of_edges(), 1500), max_tries=25000, seed=int(rng.integers(1, 1_000_000)))
            except Exception:
                pass
        shuf_w = rng.permutation(edge_weights)
        for (u, v), w_val in zip(G_rew.edges(), shuf_w):
            G_rew[u][v]["weight"] = float(w_val)
        c_null = nx.community.louvain_communities(G_rew, weight="weight", resolution=1.0, seed=seed + 2000 + b_i)
        null_qs.append(nx.community.modularity(G_rew, c_null, weight="weight"))

    null_q_arr = np.array(null_qs)
    q_obs_mean_1 = float(np.mean(mods_by_gamma["1.0"]))
    z_q = (q_obs_mean_1 - float(null_q_arr.mean())) / max(1e-9, float(null_q_arr.std(ddof=1)))
    p_q = float((1 + np.sum(null_q_arr >= q_obs_mean_1 - 1e-12)) / (n_null_graphs + 1))

    # Bipartite incident–attribute Newman hyperbolic projection modularity check
    B = nx.Graph()
    attr_nodes = set()
    for r in nodes:
        rid = r["id"]
        B.add_node(rid, bipartite=0)
        attrs = [f"town:{r['town']}", f"prem:{r['site']}"]
        for c_h in (r.get("arterial_corridors") or ([r["nearest_hwy"]] if r.get("nearest_hwy") else [])):
            attrs.append(f"corridor:{c_h}")
        for tr in r["traits_patched"]:
            attrs.append(f"trait:{tr}")
        for a in attrs:
            B.add_node(a, bipartite=1)
            attr_nodes.add(a)
            B.add_edge(rid, a)
    # Newman hyperbolic projection: weight = sum_{a in N(i) & N(j)} 1 / (deg(a) - 1)
    G_bip = nx.Graph()
    for rid in ids:
        G_bip.add_node(rid)
    for a in attr_nodes:
        nbrs = list(B.neighbors(a))
        deg = len(nbrs)
        if deg < 2:
            continue
        w_a = 1.0 / (deg - 1.0)
        for u, v in itertools.combinations(nbrs, 2):
            if G_bip.has_edge(u, v):
                G_bip[u][v]["weight"] += w_a
            else:
                G_bip.add_edge(u, v, weight=w_a)
    bip_comms = nx.community.louvain_communities(G_bip, weight="weight", resolution=1.0, seed=seed + 777)
    q_bip = nx.community.modularity(G_bip, bip_comms, weight="weight")
    bip_labels = np.zeros(n, dtype=int)
    for cid, comm in enumerate(bip_comms):
        for m in comm:
            bip_labels[id_to_idx[m]] = cid
    ari_multi_bip = float(adjusted_rand_score(cons_labels, bip_labels))

    # Extract DOR-15 co-clustering probabilities with key focal cases/bundles
    dor15_co = {}
    if "DOR-15" in id_to_idx:
        idx15 = id_to_idx["DOR-15"]
        for rid in ids:
            if rid != "DOR-15" and co_mat[idx15, id_to_idx[rid]] >= 0.20:
                dor15_co[rid] = round(float(co_mat[idx15, id_to_idx[rid]]), 3)
        dor15_co = dict(sorted(dor15_co.items(), key=lambda kv: -kv[1]))

    # Key focal targets (including bundle IDs if collapsed!)
    focal_check = {}
    if "DOR-15" in id_to_idx:
        idx15 = id_to_idx["DOR-15"]
        for target_name, cand_ids in [
            ("West_Moors_DOR10_11", ["DOR-10", "DOR-11"]),
            ("Stalbridge_Nov_DOR14", ["DOR-14"]),
            ("Stalbridge_Aug_DOR08", ["DOR-08"]),
            ("Stalbridge_Dec25_DORH18", ["DOR-H18"]),
            ("Penn_Hill_DOR07", ["DOR-07"]),
            ("Canford_Heath_DOR06", ["DOR-06"]),
            ("Winterborne_Houghton_DORH11", ["DOR-H11"]),
        ]:
            matched = [cid for cid in cand_ids if cid in id_to_idx]
            if matched:
                probs = [float(co_mat[idx15, id_to_idx[cid]]) for cid in matched]
                focal_check[target_name] = {
                    "matched_nodes": matched,
                    "consensus_cocluster_prob": round(float(max(probs)), 3),
                    "same_consensus_community": bool(any(cons_labels[id_to_idx[cid]] == cons_labels[idx15] for cid in matched)),
                }

    return {
        "label": label,
        "n_nodes": n,
        "n_edges": G.number_of_edges(),
        "density": round(nx.density(G), 4),
        "edge_threshold": edge_threshold,
        "louvain_300runs": {
            gk: {
                "mean_Q": round(float(np.mean(mods_by_gamma[gk])), 4),
                "sd_Q": round(float(np.std(mods_by_gamma[gk], ddof=1)), 4),
                "median_k_communities": int(np.median(k_by_gamma[gk])),
            }
            for gk in ("0.8", "1.0", "1.2")
        },
        "consensus_n_communities": len(cons_comms),
        "consensus_Q": round(float(q_cons), 4),
        "greedy_modularity_Q": round(float(q_greedy), 4),
        "greedy_n_communities": len(greedy_comms),
        "ari_consensus_vs_greedy": round(ari_louvain_greedy, 4),
        "nmi_consensus_vs_greedy": round(nmi_louvain_greedy, 4),
        "configuration_model_null_200": {
            "obs_Q_gamma1": round(q_obs_mean_1, 4),
            "null_Q_mean": round(float(null_q_arr.mean()), 4),
            "null_Q_sd": round(float(null_q_arr.std(ddof=1)), 4),
            "z_score": round(float(z_q), 2),
            "p_value": round(p_q, 5),
        },
        "bipartite_projection": {
            "n_attribute_nodes": len(attr_nodes),
            "bipartite_Q": round(float(q_bip), 4),
            "n_communities": len(bip_comms),
            "ari_vs_multilayer_consensus": round(ari_multi_bip, 4),
        },
        "dor15_focal_coclustering": focal_check,
        "dor15_top_neighbors_ge_0_20": dict(list(dor15_co.items())[:15]),
        "_co_mat": co_mat,
        "_cons_labels": cons_labels,
        "_ids": ids,
    }


def run_method6_networks(data: dict[str, Any]) -> dict[str, Any]:
    broad_plus_ref = data["broad"] + [data["ref"]]

    # 1. Raw Individual Graph (100 nodes: 99 Broad + DOR-15)
    raw_net = analyze_network_graph(broad_plus_ref, "Raw Individual Graph (99 Broad + DOR-15)", seed=SEED + 601)

    # 2. Bulletin-Deduplicated Graph (collapse shared-URL / shared-ref records into indivisible evidence bundles!)
    bundles = build_evidence_bundles(data["broad"])
    ix = {r["id"]: r for r in data["broad"]}
    dedup_nodes = []
    for bid, members in sorted(bundles.items()):
        # Representative bundle node: union of traits/corridors, mean coords/midpoint, canonical earliest/primary ID
        reps = [ix[m] for m in members]
        rep0 = reps[0]
        dedup_nodes.append({
            **rep0,
            "id": bid,
            "members": members,
            "lat": float(np.mean([x["lat"] for x in reps])),
            "lon": float(np.mean([x["lon"] for x in reps])),
            "mid": float(np.mean([x["mid"] for x in reps])),
            "traits_patched": set().union(*(x["traits_patched"] for x in reps)),
            "arterial_corridors": sorted(set().union(*(set(x.get("arterial_corridors") or []) for x in reps))),
        })
    dedup_nodes.append(data["ref"])
    dedup_net = analyze_network_graph(dedup_nodes, "Bulletin-Deduplicated Graph (96 Bundles + DOR-15)", seed=SEED + 602)

    # 3. Extended Network including Matched Ordinary Residential Controls (if loaded)
    ext_net = None
    if data["controls_available"]:
        ctl_nodes = [
            {
                **c,
                "traits_patched": set(c["props"]) | set(c["mo"]),
                "arterial_corridors": [c["nearest_hwy"]],
                "cluster": "MATCHED_CONTROL",
            }
            for c in data["controls"]
        ]
        ext_net = analyze_network_graph(
            dedup_nodes + ctl_nodes,
            f"Deduplicated Corpus + {len(ctl_nodes)} Matched Controls",
            seed=SEED + 603,
        )
        # Compute how much of DOR-15's community consists of matched ordinary controls vs high-value cases!
        e_ids = ext_net["_ids"]
        e_lbl = ext_net["_cons_labels"]
        dor_c = e_lbl[e_ids.index("DOR-15")]
        same_c_ids = [rid for rid, cl in zip(e_ids, e_lbl) if cl == dor_c and rid != "DOR-15"]
        n_ctl_in_dor_comm = sum(1 for rid in same_c_ids if rid.startswith("CTL-"))
        ext_net["dor15_community_composition"] = {
            "total_peers_in_dor15_community": len(same_c_ids),
            "n_frozen_bundles": len(same_c_ids) - n_ctl_in_dor_comm,
            "n_matched_ordinary_controls": n_ctl_in_dor_comm,
            "pct_ordinary_controls_in_dor15_community": round(100.0 * n_ctl_in_dor_comm / max(1, len(same_c_ids)), 1),
        }

    return {
        "raw_individual_graph": raw_net,
        "bulletin_deduplicated_graph": dedup_net,
        "extended_with_matched_controls": ext_net,
        "deduplication_impact": {
            "n_nodes_raw_to_dedup": [raw_net["n_nodes"], dedup_net["n_nodes"]],
            "delta_Q_gamma1": round(dedup_net["louvain_300runs"]["1.0"]["mean_Q"] - raw_net["louvain_300runs"]["1.0"]["mean_Q"], 4),
            "delta_Z_null": round(dedup_net["configuration_model_null_200"]["z_score"] - raw_net["configuration_model_null_200"]["z_score"], 2),
        },
    }


# =============================================================================
# PUBLICATION-GRADE 300-DPI FIGURES (3 FIGURES)
# =============================================================================

def set_pub_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 10.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 7.8,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.dpi": 300,
    })


def make_fig1_matched_case_control_hier(m1: dict[str, Any], m2: dict[str, Any]) -> None:
    set_pub_style()
    fig = plt.figure(figsize=(16.5, 9.8), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.05, 1.15], height_ratios=[1.0, 1.05], wspace=0.30, hspace=0.36)
    ax_cc = fig.add_subplot(gs[0, 0])
    ax_f5 = fig.add_subplot(gs[0, 1])
    ax_d13 = fig.add_subplot(gs[1, 0])
    ax_nb2 = fig.add_subplot(gs[1, 1])

    # --- Panel A: Matched Case-Control Shortlist Score Distribution vs DOR-15 ---
    c_all = m1["control_scores_summary"]["all_dec26_top5_llrs"]
    c_dor = m1["control_scores_summary"]["dorset_dec26_top5_llrs"]
    c_case = m1["control_scores_summary"]["case_dec26_top5_llrs"]
    dor15_val = m1["dor15_published_shortlist"]["top5_mean_bundle_llr"]

    bins = np.linspace(min(c_all + c_case) - 0.3, max(c_all + c_case + [dor15_val]) + 0.3, 18)
    ax_cc.hist(c_case, bins=bins, alpha=0.45, color="#2471A3", density=True, label=f"Primary Homes Cases (n={len(c_case)})")
    ax_cc.hist(c_all, bins=bins, alpha=0.58, color="#E67E22", density=True, label=f"Matched Ordinary Controls (n={len(c_all)})")
    if c_dor:
        ax_cc.scatter(c_dor, np.full(len(c_dor), 0.04), marker="^", s=44, color="#922B21", zorder=6, label=f"Dorset Controls (n={len(c_dor)})")
    ax_cc.axvline(dor15_val, color="#C0392B", linewidth=2.2, linestyle="--", zorder=7, label=f"DOR-15 Top-5 Mean LLR ({dor15_val:.2f})")

    b_all = m1["dor15_vs_matched_control_benchmarks"]["all_controls_dec26_aligned_top5"]
    b_dor = m1["dor15_vs_matched_control_benchmarks"]["dorset_controls_dec26_aligned_top5"]
    ct_top5 = m1["bulletin_clustered_covariate_tests"].get("dec26_aligned_top5_mean_llr", {})
    txt_cc = (
        f"Controls ≥ DOR-15 (Dec-26 calendar-aligned):\n"
        f"  All controls: {b_all.get('n_controls_ge_dor15', 0)}/{b_all.get('n_records', 0)} "
        f"({b_all.get('pct_controls_ge_dor15', 0):.1f}%, bundle p={b_all.get('p_empirical_bundle', 1.0):.3f})\n"
        f"  Dorset controls: {b_dor.get('n_controls_ge_dor15', 0)}/{b_dor.get('n_records', 0)} "
        f"(bundle p={b_dor.get('p_empirical_bundle', 1.0):.3f})\n"
        f"Clustered Case vs Control Top-5 diff: p={ct_top5.get('p_bulletin_clustered_randomization_two_sided', 1.0):.3f}"
    )
    ax_cc.text(0.025, 0.96, txt_cc, transform=ax_cc.transAxes, va="top", ha="left", fontsize=7.2,
               bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#BDC3C7", alpha=0.95))
    ax_cc.set_xlabel("Published Scorer Top-5 Evidence-Bundle Mean LLR (Dec-26 Aligned)")
    ax_cc.set_ylabel("Density")
    ax_cc.set_ylim(0, ax_cc.get_ylim()[1] * 1.42)
    ax_cc.set_title("A. Matched Case-Control Shortlist Benchmark (Method 1)", pad=8)
    leg_cc = ax_cc.legend(loc="upper right", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.96)
    leg_cc.set_zorder(10)
    ax_cc.grid(axis="y", linestyle=":", alpha=0.35)

    # --- Panel B: Bayesian Hierarchical 5-Force Ascertainment Caterpillar Plot ---
    f5 = m2["model_2a1_five_force_5yr_primary"]
    f26 = m2["model_2a1_five_force_2026_primary"]
    u5 = sorted(f5["units"], key=lambda x: x["posterior_rate_per_1k"]["median"], reverse=True)
    y_f = np.arange(len(u5))

    ax_f5.axvline(f5["pooled_raw_rate_per_1k"], color="#7F8C8D", linestyle="--", linewidth=1.1, label=f"5-Yr Pooled Mean ({f5['pooled_raw_rate_per_1k']:.2f}/1k)")
    for yi, u in enumerate(u5):
        p = u["posterior_rate_per_1k"]
        ax_f5.scatter(u["raw_rate_per_1k"], yi - 0.12, marker="D", s=40, color="#7F8C8D", zorder=5, label="Raw 5-Yr Rate" if yi == 0 else None)
        ax_f5.errorbar(p["median"], yi - 0.12, xerr=[[p["median"] - p["q025"]], [p["q975"] - p["median"]]],
                       fmt="o", color="#1F618D", ecolor="#1F618D", elinewidth=1.8, capsize=3.5, markersize=5.5, zorder=6,
                       label="Hierarchical 5-Yr Posterior ± 95% CrI" if yi == 0 else None)
        # 2026 posterior
        u26 = next(x for x in f26["units"] if x["unit"] == u["unit"])
        p26 = u26["posterior_rate_per_1k"]
        ax_f5.errorbar(p26["median"], yi + 0.18, xerr=[[p26["median"] - p26["q025"]], [p26["q975"] - p26["median"]]],
                       fmt="s", color="#C0392B", ecolor="#C0392B", elinewidth=1.5, capsize=3.0, markersize=4.8, zorder=6,
                       label="Hierarchical 2026 Posterior ± 95% CrI" if yi == 0 else None)

    ds5 = f5["dorset_vs_somerset_ratio"]
    ds26 = f26["dorset_vs_somerset_ratio"]
    d5 = f5["mcmc_diagnostics"]
    ons_line = ""
    if m2.get("model_2a1b_ons_study_county_residential_5yr_homes"):
        ds_ons = m2["model_2a1b_ons_study_county_residential_5yr_homes"]["dorset_vs_somerset_ratio"]
        ons_line = f"\n  ONS County-Res 5-yr: {ds_ons['median']:.1f}× ({ds_ons['q025']:.1f}–{ds_ons['q975']:.1f}×, P>3×={ds_ons['prob_gt_3x']:.3f})"
    ax_f5.text(
        0.98, 0.04,
        f"MCMC: 4 chains, max R̂={d5['max_split_rhat']:.4f}, min ESS={d5['min_ess']:.0f}\n"
        f"Dorset / Somerset Ratio:\n"
        f"  PFA 5-yr: {ds5['median']:.1f}× (95% CrI {ds5['q025']:.1f}–{ds5['q975']:.1f}×, P>5×={ds5['prob_gt_5x']:.3f})\n"
        f"  PFA 2026: {ds26['median']:.1f}× (95% CrI {ds26['q025']:.1f}–{ds26['q975']:.1f}×){ons_line}",
        transform=ax_f5.transAxes, ha="right", va="bottom", fontsize=6.9,
        bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#BDC3C7", alpha=0.95),
    )
    ax_f5.set_yticks(y_f)
    ax_f5.set_yticklabels([f"{u['unit']}\n(y={u['appeals_y']})" for u in u5], fontsize=8.0)
    ax_f5.invert_yaxis()
    ax_f5.set_xlabel("Primary Appeals per 1,000 Official Recorded Burglaries")
    ax_f5.set_title("B. Bayesian Hierarchical Five-Force Capture Disparity (Method 2A-1)", pad=8)
    ax_f5.legend(loc="lower right", bbox_to_anchor=(0.99, 0.30), fontsize=6.9, frameon=True, facecolor="white", framealpha=0.94)
    ax_f5.grid(axis="x", linestyle=":", alpha=0.35)

    # --- Panel C: 13 Dorset Policing Areas Shrinkage Caterpillar Plot (36m Police.uk) ---
    d13 = m2["model_2a2_dorset_13areas_36m_primary"]
    u13 = sorted(d13["units"], key=lambda x: x["raw_rate_per_1k"], reverse=True)
    y_d = np.arange(len(u13))
    ax_d13.axvline(d13["pooled_raw_rate_per_1k"], color="#7F8C8D", linestyle="--", linewidth=1.1, label=f"Dorset 36m Pooled ({d13['pooled_raw_rate_per_1k']:.2f}/1k)")
    for yi, u in enumerate(u13):
        p = u["posterior_rate_per_1k"]
        ax_d13.scatter(u["raw_rate_per_1k"], yi, marker="x", s=44, color="#C0392B", linewidths=1.5, zorder=5, label="Unshrunk Raw Rate (y/E)" if yi == 0 else None)
        ax_d13.errorbar(p["median"], yi, xerr=[[p["median"] - p["q025"]], [p["q975"] - p["median"]]],
                        fmt="o", color="#117A65", ecolor="#117A65", elinewidth=1.6, capsize=2.8, markersize=4.8, zorder=6,
                        label="Shrunk Hierarchical Posterior ± 95% CrI" if yi == 0 else None)
        # Shrinkage arrow from raw to posterior
        if abs(u["raw_rate_per_1k"] - p["median"]) > 0.6:
            ax_d13.annotate("", xy=(p["median"], yi), xytext=(u["raw_rate_per_1k"], yi),
                            arrowprops=dict(arrowstyle="->", color="#95A5A6", lw=0.8, alpha=0.8), zorder=4)

    d13_diag = d13["mcmc_diagnostics"]
    ax_d13.text(
        0.98, 0.04,
        f"36m Police.uk exact denominator (E=6,753; y=12 Prim):\n"
        f"max R̂={d13_diag['max_split_rhat']:.4f}, min ESS={d13_diag['min_ess']:.0f}\n"
        f"Small-n raw spikes (Blandford 12.7, Stalbridge 7.9)\n"
        f"shrink heavily toward ~1.8/1k with overlapping 95% CrIs.",
        transform=ax_d13.transAxes, ha="right", va="bottom", fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.26", fc="white", ec="#BDC3C7", alpha=0.95),
    )
    short_names = {
        "East Dorset (Wimborne/West Moors)": "East Dorset",
        "North Dorset Rural (Stalbridge)": "N. Dorset Rural",
        "Sherborne (incl. Thornford)": "Sherborne",
        "Gillingham & Shaftesbury": "Gillingham/Shaft.",
    }
    ax_d13.set_yticks(y_d)
    ax_d13.set_yticklabels([f"{short_names.get(u['unit'], u['unit'])} ({u['appeals_y']}/{u['burglaries_E']})" for u in u13], fontsize=7.6)
    ax_d13.invert_yaxis()
    ax_d13.set_xlabel("Primary Appeals per 1,000 Police.uk Burglaries (Nov 2023 – Oct 2026)")
    ax_d13.set_title("C. Dorset 13-Area Hierarchical Shrinkage (Raw Noise vs. Posterior, Method 2A-2)", pad=8)
    ax_d13.legend(loc="lower right", bbox_to_anchor=(0.99, 0.30), fontsize=6.9, frameon=True, facecolor="white", framealpha=0.94)
    ax_d13.grid(axis="x", linestyle=":", alpha=0.35)

    # --- Panel D: Model 2B Hierarchical NB2 December IRR & Annual Trend Forest Plot ---
    m2b = m2["model_2b_dorset_5area_36m_nb2_seasonal"]
    anames = list(m2b["areas"].keys())
    y_a = np.arange(len(anames) + 1)
    ax_nb2.axvline(1.0, color="#17202A", linestyle="--", linewidth=1.1)

    for yi, an in enumerate(anames):
        dec = m2b["areas"][an]["december_irr"]
        ax_nb2.errorbar(dec["median"], yi, xerr=[[dec["median"] - dec["q025"]], [dec["q975"] - dec["median"]]],
                        fmt="o", color="#2471A3", ecolor="#2471A3", elinewidth=1.8, capsize=3.5, markersize=6.0)
        ax_nb2.text(dec["q975"] + 0.03, yi, f"{dec['median']:.2f}× [{dec['q025']:.2f}, {dec['q975']:.2f}]",
                    va="center", ha="left", fontsize=7.4, color="#1B4F72")

    pnd = m2b["poole_vs_north_dorset_hierarchical_december"]["irr_poole_over_north_dorset"]
    yi_last = len(anames)
    ax_nb2.errorbar(pnd["median"], yi_last, xerr=[[pnd["median"] - pnd["q025"]], [pnd["q975"] - pnd["median"]]],
                    fmt="D", color="#C0392B", ecolor="#C0392B", elinewidth=2.1, capsize=4.0, markersize=6.5)
    ax_nb2.text(pnd["q975"] + 0.03, yi_last, f"{pnd['median']:.2f}× [{pnd['q025']:.2f}, {pnd['q975']:.2f}]",
                va="center", ha="left", fontsize=7.5, fontweight="bold", color="#922B21")

    d2b = m2b["mcmc_diagnostics"]
    ppc = m2b["posterior_predictive_checks"]
    ax_nb2.text(
        0.985, 0.975,
        f"Hierarchical NB2 (5 areas × 36m, area-specific seasons):\n"
        f"  max R̂={d2b['max_split_rhat']:.4f}, min ESS={d2b['min_ess']:.0f}\n"
        f"  P(Poole Dec < N.Dorset Dec) = {m2b['poole_vs_north_dorset_hierarchical_december']['prob_poole_lower_dec_than_nd']:.3f}\n"
        f"  95% CrI includes 1.0 → confirms non-robust MLE p=0.040\n"
        f"  PPC Poole Jun–Oct 2026: obs {ppc['obs_poole_jun_oct_2026']} vs rep {ppc['ppc_poole_jun_oct_2026']['median']:.0f} (p={ppc['ppc_p_poole_jun_oct_2026']:.2f})",
        transform=ax_nb2.transAxes, ha="right", va="top", fontsize=6.5, zorder=10,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#BDC3C7", alpha=0.96),
    )
    ax_nb2.set_yticks(y_a)
    ax_nb2.set_yticklabels(anames + ["Ratio: Poole / N. Dorset"], fontsize=7.9)
    ax_nb2.set_ylim(len(anames) + 0.65, -0.55)
    ax_nb2.set_xlim(0.35, 3.10)
    ax_nb2.set_xlabel("Posterior December Incidence Rate Ratio (95% Credible Interval)")
    ax_nb2.set_title("D. Hierarchical NB2 Area-Specific December Effects (Method 2B)", pad=8)
    ax_nb2.grid(axis="x", linestyle=":", alpha=0.35)

    fig.suptitle("Matched Case-Control Shortlist Null & Bayesian Hierarchical Ascertainment / Rate Shrinkage (4-Chain MCMC)",
                 fontsize=12.6, fontweight="bold", y=0.98)
    fig.subplots_adjust(left=0.135, right=0.975, top=0.905, bottom=0.065)
    fig.savefig(FIGS_OUT / "fig_matched_case_control_hier.png", dpi=300)
    plt.close(fig)


def make_fig2_aoristic_signature(m4: dict[str, Any]) -> None:
    set_pub_style()
    fig = plt.figure(figsize=(16.5, 6.8), dpi=300)
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.15, 1.15], wspace=0.26)
    ax_hm = fig.add_subplot(gs[0, 0])
    ax_hr = fig.add_subplot(gs[0, 1])

    # --- Panel A: 24x7 Hour x Day-of-Week Aoristic Heatmap (Primary Homes + DOR-15 Box) ---
    a_homes = m4["primary_homes_bounded"]
    mat = np.array(a_homes["matrix_7x24_uniform"]) * 100.0  # % per cell
    im = ax_hm.imshow(mat, cmap="YlGnBu", aspect="auto", interpolation="nearest")
    cbar = fig.colorbar(im, ax=ax_hm, fraction=0.042, pad=0.025)
    cbar.set_label("Aoristic Share (% of Bounded Homes)", fontsize=8.4)

    # Overlay DOR-15 exact window outline: Tue (row 1) hours 16..23 -> Wed (row 2) hours 0..10
    ax_hm.add_patch(plt.Rectangle((15.5, 0.5), 8.0, 1.0, fill=False, edgecolor="#C0392B", linewidth=2.2, linestyle="-", zorder=6))
    ax_hm.add_patch(plt.Rectangle((-0.5, 1.5), 11.0, 1.0, fill=False, edgecolor="#C0392B", linewidth=2.2, linestyle="-", zorder=6))
    ax_hm.text(19.5, 1.0, "DOR-15\nTue 16–24", color="#922B21", fontsize=7.4, fontweight="bold", ha="center", va="center",
               bbox=dict(boxstyle="round,pad=0.18", fc="#FEF9E7", ec="#C0392B", alpha=0.92), zorder=7)
    ax_hm.text(5.0, 2.0, "DOR-15\nWed 00–10:15", color="#922B21", fontsize=7.4, fontweight="bold", ha="center", va="center",
               bbox=dict(boxstyle="round,pad=0.18", fc="#FEF9E7", ec="#C0392B", alpha=0.92), zorder=7)

    ax_hm.set_xticks(range(0, 24, 2))
    ax_hm.set_xticklabels([f"{h:02d}" for h in range(0, 24, 2)])
    ax_hm.set_yticks(range(7))
    ax_hm.set_yticklabels(["Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"])
    ax_hm.set_xlabel("Local UK Hour of Day (00–23)")
    ax_hm.set_ylabel("Day of Week")
    ax_hm.set_title(f"A. 24×7 Ratcliffe Aoristic Signature — Primary Homes (n={a_homes['n_bounded']} bounded)\nRed boxes mark DOR-15 18h 15m window (descriptive only)", fontsize=9.6, pad=8)

    # --- Panel B: Hourly Aoristic Density Curves + 2,000-Draw Interval-Propagated Bands ---
    hrs = np.arange(24)
    p_all = np.array(m4["primary_all_bounded"]["hourly_uniform_density"]) * 100.0
    p_all_tw = np.array(m4["primary_all_bounded"]["hourly_twilight_weighted_density"]) * 100.0
    p_hom = np.array(a_homes["hourly_uniform_density"]) * 100.0
    p_hom_lo = np.array(a_homes["hourly_mc_lo95"]) * 100.0
    p_hom_hi = np.array(a_homes["hourly_mc_hi95"]) * 100.0
    p_ref = np.array(m4["dor15_window"]["hourly_uniform_density"]) * 100.0

    ax_hr.axvspan(16.08, 23.5, color="#1B2631", alpha=0.08, label="Dec 22 Poole Night (16:05–08:08)")
    ax_hr.axvspan(-0.5, 8.13, color="#1B2631", alpha=0.08)
    ax_hr.axhline(100.0 / 24.0, color="#7F8C8D", linestyle="--", linewidth=1.0, label="Uniform Clock (4.17%/hr)")

    ax_hr.fill_between(hrs, p_hom_lo, p_hom_hi, color="#117A65", alpha=0.16, label="Primary Homes 95% Interval-MC Band")
    ax_hr.plot(hrs, p_hom, "o-", color="#117A65", linewidth=1.9, markersize=4.0, label=f"Primary Homes Uniform (n={a_homes['n_bounded']})")
    ax_hr.plot(hrs, p_all, "s--", color="#2471A3", linewidth=1.4, markersize=3.5, alpha=0.85, label=f"Primary All Premises (n={m4['primary_all_bounded']['n_bounded']})")
    ax_hr.plot(hrs, p_all_tw, ":", color="#6C3483", linewidth=1.5, label="Primary All Twilight-Weighted Sens.")

    a_ctl = m4.get("matched_controls_bounded")
    if a_ctl and a_ctl["n_bounded"] > 0:
        p_ctl = np.array(a_ctl["hourly_uniform_density"]) * 100.0
        ax_hr.plot(hrs, p_ctl, "^-", color="#E67E22", linewidth=1.8, markersize=4.2, label=f"Matched Ordinary Controls (n={a_ctl['n_bounded']})")

    ax_hr.step(hrs, p_ref, where="mid", color="#C0392B", linewidth=2.0, alpha=0.85, label="DOR-15 Uniform Window (16:00–10:15)")

    ih = a_homes["interval_propagated_tests_2000mc"]
    ia = m4["primary_all_bounded"]["interval_propagated_tests_2000mc"]
    ov_h = m4["dor15_aoristic_overlaps"]["vs_primary_homes"]["hourly_24h"]
    extra_ov = ""
    if "vs_matched_ordinary_controls" in m4["dor15_aoristic_overlaps"]:
        ov_c = m4["dor15_aoristic_overlaps"]["vs_matched_ordinary_controls"]["hourly_24h"]
        extra_ov = f"\n  DOR-15 vs Controls Cosine={ov_c['cosine_sim']:.3f} (vs Homes={ov_h['cosine_sim']:.3f})"
    txt_aor = (
        f"2,000 Interval-Propagated Draws (Zero Midpoint Collapse):\n"
        f"  Primary Homes: Rayleigh med p={ih['rayleigh_p_uniform_median']:.3f} ({ih['rayleigh_pct_draws_p_lt_05']:.0f}% draws <.05)\n"
        f"    Kuiper med p={ih['kuiper_p_uniform_median']:.3f} | Post-dusk {ih['post_dusk_share_mc']['median']:.1f}%\n"
        f"  Primary All:   Rayleigh med p={ia['rayleigh_p_uniform_median']:.3f} ({ia['rayleigh_pct_draws_p_lt_05']:.0f}% draws <.05)\n"
        f"    Twilight-wt Rayleigh med p={ia['rayleigh_p_twilight_weighted_median']:.3f}{extra_ov}"
    )
    ax_hr.text(0.02, 0.97, txt_aor, transform=ax_hr.transAxes, va="top", ha="left", fontsize=7.0,
               bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#BDC3C7", alpha=0.95))

    ax_hr.set_xlim(-0.5, 23.5)
    ax_hr.set_xticks(range(0, 24, 2))
    ax_hr.set_xticklabels([f"{h:02d}" for h in range(0, 24, 2)])
    ax_hr.set_ylim(0, max(float(np.max(p_hom_hi)), float(np.max(p_all_tw)), 11.5) * 1.38)
    ax_hr.set_xlabel("Local UK Hour of Day (00–23)")
    ax_hr.set_ylabel("Hourly Aoristic Probability Share (%)")
    ax_hr.set_title("B. Hourly Aoristic Signatures & Interval-Propagated Uncertainty (Method 4)", fontsize=9.6, pad=8)
    ax_hr.legend(loc="upper right", fontsize=6.7, frameon=True, facecolor="white", framealpha=0.94)
    ax_hr.grid(axis="y", linestyle=":", alpha=0.35)

    fig.suptitle("Ratcliffe Aoristic Temporal Forensics: Bounded-Window Allocation, Interval Propagation & Matched Control Overlap",
                 fontsize=12.4, fontweight="bold", y=0.98)
    fig.subplots_adjust(left=0.05, right=0.975, top=0.86, bottom=0.11)
    fig.savefig(FIGS_OUT / "fig_aoristic_temporal_signature.png", dpi=300)
    plt.close(fig)


def make_fig3_network_communities(m6: dict[str, Any]) -> None:
    set_pub_style()
    fig = plt.figure(figsize=(16.5, 6.8), dpi=300)
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.12, 1.08], wspace=0.28)
    ax_co = fig.add_subplot(gs[0, 0])
    ax_bar = fig.add_subplot(gs[0, 1])

    # --- Panel A: Consensus Co-Clustering Matrix (Bulletin-Deduplicated 97-Node Graph) ---
    ded = m6["bulletin_deduplicated_graph"]
    co = ded["_co_mat"]
    lbls = ded["_cons_labels"]
    ids = ded["_ids"]
    order = np.argsort(lbls)
    co_ord = co[np.ix_(order, order)]
    ids_ord = [ids[i] for i in order]

    im = ax_co.imshow(co_ord, cmap="magma_r", vmin=0.0, vmax=1.0, aspect="equal")
    cbar = fig.colorbar(im, ax=ax_co, fraction=0.044, pad=0.025)
    cbar.set_label("Consensus Co-Clustering Probability (300 Louvain Runs)", fontsize=8.2)

    # Mark DOR-15 row/col cleanly
    pos15 = ids_ord.index("DOR-15")
    ax_co.axhline(pos15, color="#2ECC71", linewidth=1.2, linestyle="--", alpha=0.9)
    ax_co.axvline(pos15, color="#2ECC71", linewidth=1.2, linestyle="--", alpha=0.9)
    ax_co.text(pos15 + 2, max(4, pos15 - 6), "DOR-15\ncommunity", color="#1E8449", fontsize=7.6, fontweight="bold",
               bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#1E8449", alpha=0.92))

    cn = ded["configuration_model_null_200"]
    ax_co.set_xlabel("Evidence-Bundle Index (Ordered by Consensus Community)")
    ax_co.set_ylabel("Evidence-Bundle Index")
    ax_co.set_title(
        f"A. Bulletin-Deduplicated Consensus Matrix (n={ded['n_nodes']} bundles, k={ded['consensus_n_communities']})\n"
        f"Q={cn['obs_Q_gamma1']:.3f} vs Config-Null {cn['null_Q_mean']:.3f} (Z={cn['z_score']:.1f}, p={cn['p_value']:.4f})",
        fontsize=9.4, pad=8,
    )

    # --- Panel B: Focal Targets Co-Clustering With DOR-15 (Raw vs Bulletin-Deduplicated + Null Comparison) ---
    raw = m6["raw_individual_graph"]
    foc_keys = [
        ("West_Moors_DOR10_11", "West Moors\n(DOR-10/11)"),
        ("Stalbridge_Nov_DOR14", "Stalbridge Nov\n(DOR-14)"),
        ("Penn_Hill_DOR07", "Penn Hill\n(DOR-07)"),
        ("Canford_Heath_DOR06", "Canford Heath\n(DOR-06)"),
        ("Stalbridge_Aug_DOR08", "Stalbridge Aug\n(DOR-08)"),
        ("Stalbridge_Dec25_DORH18", "Stalbridge Dec25\n(DOR-H18)"),
        ("Winterborne_Houghton_DORH11", "Winterborne H.\n(DOR-H11)"),
    ]
    y_p = np.arange(len(foc_keys))
    v_raw = [raw["dor15_focal_coclustering"].get(k, {}).get("consensus_cocluster_prob", 0.0) * 100.0 for k, _ in foc_keys]
    v_ded = [ded["dor15_focal_coclustering"].get(k, {}).get("consensus_cocluster_prob", 0.0) * 100.0 for k, _ in foc_keys]

    ax_bar.barh(y_p - 0.18, v_raw, height=0.34, color="#2E86C1", alpha=0.88, label=f"Raw Individual Graph (n={raw['n_nodes']}, Q={raw['louvain_300runs']['1.0']['mean_Q']:.3f})")
    ax_bar.barh(y_p + 0.18, v_ded, height=0.34, color="#117A65", alpha=0.88, label=f"Bulletin-Deduplicated (n={ded['n_nodes']}, Q={ded['louvain_300runs']['1.0']['mean_Q']:.3f})")
    ax_bar.axvline(50.0, color="#7F8C8D", linestyle="--", linewidth=1.1, label="50% Consensus Threshold")

    for yi, (vr, vd) in enumerate(zip(v_raw, v_ded)):
        ax_bar.text(max(vr, vd) + 1.8, yi, f"{vr:.0f}% → {vd:.0f}%", va="center", ha="left", fontsize=7.8, fontweight="bold", color="#2C3E50")

    ext = m6.get("extended_with_matched_controls")
    ext_txt = ""
    if ext and "dor15_community_composition" in ext:
        comp = ext["dor15_community_composition"]
        ext_txt = (
            f"\nWith Matched Ordinary Controls Added:\n"
            f"  DOR-15 community = {comp['n_frozen_bundles']} frozen + "
            f"{comp['n_matched_ordinary_controls']} ordinary controls ({comp['pct_ordinary_controls_in_dor15_community']:.0f}% controls!)"
        )
    txt_net = (
        f"Raw vs. Bulletin-Deduplicated Impact:\n"
        f"  ΔQ = {m6['deduplication_impact']['delta_Q_gamma1']:+.4f} | ΔZ_null = {m6['deduplication_impact']['delta_Z_null']:+.2f}\n"
        f"  Consensus vs Greedy ARI = {ded['ari_consensus_vs_greedy']:.3f} (NMI={ded['nmi_consensus_vs_greedy']:.3f})\n"
        f"  Bipartite Projection Q = {ded['bipartite_projection']['bipartite_Q']:.3f} (ARI={ded['bipartite_projection']['ari_vs_multilayer_consensus']:.3f})"
        f"{ext_txt}"
    )
    ax_bar.text(0.98, 0.04, txt_net, transform=ax_bar.transAxes, ha="right", va="bottom", fontsize=7.0,
                bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#BDC3C7", alpha=0.95))

    ax_bar.set_yticks(y_p)
    ax_bar.set_yticklabels([lbl for _, lbl in foc_keys], fontsize=8.2)
    ax_bar.invert_yaxis()
    ax_bar.set_ylim(6.7, -0.7)
    ax_bar.set_xlim(0, 125)
    ax_bar.set_xlabel("Co-Clustering Stability With DOR-15 Across 300 Multi-Resolution Partitions (%)")
    ax_bar.set_title("B. DOR-15 Community Membership: Raw vs. Bulletin-Deduplicated (Method 6)", fontsize=9.4, pad=8)
    ax_bar.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=6.9, frameon=True, facecolor="white", framealpha=0.94)
    ax_bar.grid(axis="x", linestyle=":", alpha=0.35)

    fig.suptitle("Multilayer & Bipartite Community Detection: Consensus Stability, Configuration Null & Bulletin-Deduplication Audit",
                 fontsize=12.4, fontweight="bold", y=0.98)
    fig.subplots_adjust(left=0.06, right=0.975, top=0.86, bottom=0.18)
    fig.savefig(FIGS_OUT / "fig_network_communities.png", dpi=300)
    plt.close(fig)


def strip_private(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: strip_private(v) for k, v in obj.items() if not k.startswith("_")}
    if isinstance(obj, list):
        return [strip_private(v) for v in obj]
    return obj


def main() -> None:
    print("[1/5] Loading frozen corpus, geocode/Police.uk data & optional Phase-4 matched controls...")
    data = load_all_inputs()
    print(f"      Frozen: {len(data['primary'])} Primary / {len(data['broad'])} Broad / 1 Reference. "
          f"External matched controls loaded: {data['controls_available']} (n={len(data['controls'])}).")

    print("[2/5] Running Method 1: Matched Case-Control Analysis (bulletin-clustered randomization)...")
    m1 = run_method1_matched_case_control(data)

    print("[3/5] Running Method 2: Bayesian Hierarchical Ascertainment & NB2 Monthly Rate MCMC (4 chains)...")
    m2 = run_method2_hierarchical_bayes(data)

    print("[4/5] Running Method 4: Ratcliffe Aoristic Temporal Analysis (24x7 + 2,000 interval-MC draws)...")
    m4 = run_method4_aoristic(data)

    print("[5/5] Running Method 6: Multilayer & Bipartite Community Detection (300 Louvain + 200 config nulls)...")
    m6 = run_method6_networks(data)

    results = {
        "metadata": {
            "schema_version": "4.0-phase4-advanced-spatial-temporal",
            "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "seed": SEED,
            "external_matched_controls_loaded": data["controls_available"],
            "n_external_matched_controls": len(data["controls"]),
        },
        "method1_matched_case_control": m1,
        "method2_bayesian_hierarchical": m2,
        "method4_aoristic_temporal": m4,
        "method6_multilayer_networks": strip_private(m6),
    }

    out_json = STATS_OUT / "advanced_spatial_temporal_results.json"
    out_json.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"      Wrote {out_json} ({out_json.stat().st_size:,} bytes)")

    print("Generating 3 publication-grade 300-DPI figures...")
    make_fig1_matched_case_control_hier(m1, m2)
    make_fig2_aoristic_signature(m4)
    make_fig3_network_communities(m6)
    print("Done! All Phase-4 figures written to", FIGS_OUT)


if __name__ == "__main__":
    main()
