#!/usr/bin/env python3
"""
Spatiotemporal Point-Process, Corridor & Seasonality Forensics
==============================================================
Five-County Burglary Corpus & Reference Case DOR-15 (Poole area, 22–23 Dec 2026)

Read-only on all frozen workspace files (SHA256SUMS untouched).
Reads portable repository paths relative to REPO_ROOT and writes to:
  - results/spatial_temporal_results.json
  - figures/fig_spatial_corridors.png
  - figures/fig_knox_spacetime_heatmap.png
  - figures/fig_circadian_twilight.png
  - figures/fig_seasonality_hawkes.png

Statistical Guardrails:
  - Never infers offender residence or identity.
  - Strictly distinguishes exploratory vs confirmatory tests.
  - Applies Benjamini-Hochberg FDR and Holm-Bonferroni corrections across multi-scale matrices.
  - Accounts for interval-censored incident date & clock windows via exact bounds + Monte Carlo draws.
  - Separates the frozen 115-record snapshot (79 Primary / 99 Broad) cleanly from any optional
    expanded-corpus sensitivity run (data/deep_analysis/corpus_expansion_public.json).
"""

from __future__ import annotations

import collections
import datetime as dt
import itertools
import json
import math
import re
from pathlib import Path
from typing import Any
from zoneinfo import ZoneInfo

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D
import numpy as np
from scipy import optimize, special, stats
from scipy.spatial.distance import cdist
from sklearn.neighbors import KernelDensity

# =============================================================================
# CONSTANTS & PATHS
# =============================================================================

REPO_ROOT = Path(__file__).resolve().parents[2]
BASELINE_DATA = REPO_ROOT / "data" / "baseline"
STALBRIDGE_DATA = REPO_ROOT / "data" / "stalbridge"
DEEP_DATA = REPO_ROOT / "data" / "deep_analysis"
RESULTS_OUT = REPO_ROOT / "results"
FIGS_OUT = REPO_ROOT / "figures"

RESULTS_OUT.mkdir(parents=True, exist_ok=True)
FIGS_OUT.mkdir(parents=True, exist_ok=True)

SEED = 20261224
EARTH_RADIUS_KM = 6371.0088
STUDY_START = dt.date(2021, 12, 25)
STUDY_END = dt.date(2026, 12, 24)
STUDY_DAYS = (STUDY_END - STUDY_START).days + 1  # 1826 days (exact 5 years incl. 2024 leap)
UK_TZ = ZoneInfo("Europe/London")

# Strict clock exclusions matching stalbridge/poole.py (phone calls, report times, vague/multi-visit)
CLOCK_EXCLUDE_IDS = {
    "DEV-H07",  # Reported around 05:00
    "HAM-H15",  # Alarm response shortly before 02:00
    "HAM-H14",  # Afternoon, police called around 13:30
    "DEV-H06",  # 17:30-19:00 and around 22:00 (two visits)
    "HAM-H20",  # 17:00 to midnight on 6 Nov (8-day span)
    "WIL-H04",  # Police called shortly after 17:45
    "WIL-H09",  # Evening to around 07:00 next day
}

# Verified multi-vertex WGS84 polylines (lat, lon) for major arterial trunk roads in the 5 counties
HIGHWAYS: dict[str, list[tuple[float, float]]] = {
    "A31": [
        (50.753, -2.218),  # Bere Regis
        (50.780, -2.085),  # Almer / Corfe Mullen
        (50.799, -1.990),  # Wimborne bypass
        (50.805, -1.895),  # Ferndown / Tricketts Cross
        (50.838, -1.840),  # Ashley Heath / Verwood turn
        (50.847, -1.787),  # Ringwood
        (50.869, -1.685),  # Picket Post / New Forest
        (50.903, -1.615),  # Stoney Cross
        (50.923, -1.577),  # Cadnam (M27 J1)
        (51.055, -1.310),  # Winchester (M3 J10)
        (51.090, -1.162),  # Alresford
        (51.112, -1.048),  # Four Marks
        (51.150, -0.977),  # Alton
        (51.214, -0.799),  # Farnham
        (51.236, -0.570),  # Guildford
    ],
    "A35": [
        (50.799, -3.192),  # Honiton
        (50.781, -2.996),  # Axminster
        (50.733, -2.758),  # Bridport
        (50.708, -2.441),  # Dorchester bypass
        (50.753, -2.218),  # Bere Regis
        (50.745, -2.050),  # Upton / Lytchett Minster
        (50.727, -1.976),  # Poole (Holes Bay / Civic)
        (50.730, -1.880),  # Bournemouth (Wessex Way)
        (50.742, -1.780),  # Christchurch bypass
        (50.768, -1.690),  # Hinton / Holmsley
        (50.872, -1.575),  # Lyndhurst
        (50.919, -1.488),  # Totton / Southampton West
    ],
    "A338": [
        (50.727, -1.868),  # Bournemouth (A35)
        (50.765, -1.825),  # Blackwater / Hurn Airport
        (50.835, -1.833),  # Ashley Heath (A31)
        (50.847, -1.787),  # Ringwood
        (50.928, -1.788),  # Fordingbridge
        (50.992, -1.750),  # Downton
        (51.069, -1.794),  # Salisbury
        (51.148, -1.725),  # Porton / Boscombe Down
        (51.240, -1.665),  # Tidworth
        (51.421, -1.728),  # Marlborough
    ],
    "M27": [
        (50.923, -1.577),  # J1 Cadnam
        (50.946, -1.530),  # J2 Ower
        (50.949, -1.471),  # J3 Nursling / M271
        (50.955, -1.404),  # J4 Chilworth / M3
        (50.948, -1.362),  # J5 Southampton Airport / Eastleigh
        (50.916, -1.307),  # J7 Hedge End
        (50.893, -1.298),  # J8 Bursledon
        (50.869, -1.244),  # J9 Whiteley / Park Gate
        (50.863, -1.179),  # J10/J11 Fareham
        (50.846, -1.095),  # J12 Paulsgrove / Portsmouth (M275)
        (50.850, -0.985),  # A27 Havant
    ],
    "M3": [
        (50.955, -1.404),  # J14 M27 / Chilworth
        (50.971, -1.366),  # J13 Eastleigh
        (50.992, -1.366),  # J12 Chandler's Ford
        (51.053, -1.300),  # J10/J11 Winchester
        (51.168, -1.230),  # J8 Popham (A303)
        (51.258, -1.090),  # J6/J7 Basingstoke
        (51.275, -0.958),  # J5 Hook
        (51.296, -0.835),  # J4a Fleet
        (51.312, -0.758),  # J4 Farnborough / Frimley
        (51.348, -0.695),  # J3 Bagshot / Blackwater
    ],
    "A303": [
        (50.799, -3.192),  # Honiton
        (50.931, -2.912),  # Ilminster
        (50.960, -2.728),  # South Petherton / Cartgate
        (51.036, -2.567),  # Sparkford
        (51.055, -2.410),  # Wincanton (near Stalbridge!)
        (51.091, -2.267),  # Mere
        (51.102, -2.100),  # Chicklade
        (51.174, -1.780),  # Amesbury / Stonehenge
        (51.208, -1.495),  # Andover
        (51.176, -1.344),  # Bullington Cross (A34)
        (51.168, -1.230),  # Popham (M3 J8)
    ],
    "M5": [
        (50.692, -3.505),  # J31 Exeter South
        (50.720, -3.465),  # J30/J29 Exeter East
        (50.855, -3.385),  # J28 Cullompton
        (50.916, -3.350),  # J27 Tiverton / Uffculme
        (50.976, -3.208),  # J26 Wellington
        (51.015, -3.063),  # J25 Taunton
        (51.106, -3.005),  # J24 Bridgwater South / North Petherton
        (51.224, -2.950),  # J22 Burnham-on-Sea
        (51.349, -2.915),  # J21 Weston-super-Mare
        (51.430, -2.845),  # J20 Clevedon
        (51.472, -2.742),  # J19 Gordano
        (51.505, -2.685),  # J18 Avonmouth / M4
    ],
}

# Secondary trunk corridors for map orientation & 10-highway sensitivity check
SECONDARY_HIGHWAYS: dict[str, list[tuple[float, float]]] = {
    "A350": [
        (50.727, -1.976),  # Poole
        (50.856, -2.164),  # Blandford Forum
        (51.005, -2.198),  # Shaftesbury
        (51.205, -2.182),  # Warminster
        (51.320, -2.190),  # Trowbridge / Melksham
        (51.460, -2.118),  # Chippenham
        (51.515, -2.125),  # M4 J17
    ],
    "M4": [
        (51.540, -2.550),  # Bristol Almondsbury
        (51.515, -2.125),  # J17 Chippenham
        (51.535, -1.870),  # J16 Swindon West
        (51.530, -1.725),  # J15 Swindon East
        (51.470, -1.450),  # J14 Hungerford
    ],
    "A38": [
        (50.692, -3.505),  # Exeter M5 J31
        (50.585, -3.615),  # Chudleigh / Bovey Tracey
        (50.520, -3.720),  # Ashburton
        (50.455, -3.820),  # Buckfastleigh
        (50.392, -3.920),  # Ivybridge
        (50.388, -4.090),  # Plymouth Marsh Mills
        (50.380, -4.145),  # Plymouth Centre / Tamar
    ],
}

# Simplified accurate five-county land polygon (lon, lat) for map context & land-uniform null baseline
# Covers Devon, Somerset, Dorset, Wiltshire, Hampshire mainland (excluding sea)
STUDY_LAND_POLYGON_LONLAT: list[tuple[float, float]] = [
    (-4.52, 50.92),  # Hartland / NW Devon border
    (-4.23, 51.06),  # Bideford Bay
    (-4.12, 51.21),  # Ilfracombe / Combe Martin
    (-3.60, 51.22),  # Exmoor coast
    (-3.00, 51.22),  # Bridgwater Bay
    (-2.87, 51.44),  # Clevedon
    (-2.68, 51.50),  # Avonmouth
    (-2.35, 51.42),  # Bath / N Somerset
    (-2.27, 51.58),  # Sherston / NW Wilts
    (-1.90, 51.64),  # N Wilts / Purton
    (-1.62, 51.54),  # NE Wilts / Swindon East
    (-1.45, 51.34),  # Newbury border
    (-0.74, 51.34),  # Blackwater / Farnborough NE Hants
    (-0.75, 51.14),  # Alton / Farnham border
    (-0.88, 50.98),  # Petersfield East
    (-0.92, 50.80),  # Hayling / Havant coast
    (-1.08, 50.78),  # Portsmouth / Southsea
    (-1.24, 50.81),  # Lee-on-the-Solent / Hill Head
    (-1.38, 50.88),  # Southampton Water
    (-1.55, 50.75),  # Lymington
    (-1.78, 50.73),  # Christchurch Bay
    (-1.95, 50.68),  # Poole Bay / Sandbanks
    (-2.05, 50.61),  # Swanage / Purbeck
    (-2.45, 50.58),  # Weymouth / Portland
    (-2.76, 50.71),  # Bridport / Lyme Bay
    (-3.08, 50.69),  # Sidmouth
    (-3.45, 50.60),  # Dawlish
    (-3.52, 50.44),  # Torbay / Paignton
    (-3.70, 50.22),  # Start Point / South Hams
    (-4.14, 50.36),  # Plymouth Sound
    (-4.22, 50.56),  # Tamar Valley (Devon/Cornwall border)
    (-4.42, 50.74),  # Holsworthy / West Devon
    (-4.52, 50.92),  # Close loop
]

# Approximate county polygons (lon, lat) for visual boundaries on map
COUNTY_LABELS = [
    ("DEVON", -3.72, 50.76),
    ("SOMERSET", -2.92, 51.16),
    ("DORSET", -2.26, 50.79),
    ("WILTSHIRE", -1.94, 51.34),
    ("HAMPSHIRE", -1.23, 51.07),
]


# =============================================================================
# GEODESIC & ASTRONOMICAL UTILITIES
# =============================================================================

def haversine_km(lat1: np.ndarray | float, lon1: np.ndarray | float,
                 lat2: np.ndarray | float, lon2: np.ndarray | float) -> np.ndarray | float:
    """Exact spherical Haversine distance in km (mean Earth radius 6371.0088 km)."""
    phi1 = np.radians(lat1)
    phi2 = np.radians(lat2)
    dphi = phi2 - phi1
    dlam = np.radians(lon2 - lon1)
    a = np.sin(dphi / 2.0) ** 2 + np.cos(phi1) * np.cos(phi2) * np.sin(dlam / 2.0) ** 2
    return 2.0 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def haversine_matrix(coords: np.ndarray) -> np.ndarray:
    """Pairwise Haversine matrix (km) for (N, 2) array of [lat, lon] in degrees."""
    lat = np.radians(coords[:, 0])
    lon = np.radians(coords[:, 1])
    dlat = lat[:, None] - lat[None, :]
    dlon = lon[:, None] - lon[None, :]
    a = np.sin(dlat / 2.0) ** 2 + np.cos(lat[:, None]) * np.cos(lat[None, :]) * np.sin(dlon / 2.0) ** 2
    d = 2.0 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))
    np.fill_diagonal(d, 0.0)
    return d


def project_local_km(lat: np.ndarray, lon: np.ndarray, lat0: float = 50.95, lon0: float = -2.00) -> tuple[np.ndarray, np.ndarray]:
    """Local tangent-plane projection (km east, km north) accurate to <0.1% across Southern England."""
    x = np.radians(lon - lon0) * EARTH_RADIUS_KM * math.cos(math.radians(lat0))
    y = np.radians(lat - lat0) * EARTH_RADIUS_KM
    return x, y


def point_to_polyline_km(lat: float, lon: float, polyline: list[tuple[float, float]]) -> float:
    """Minimum geodesic distance (km) from a point to a piecewise-linear highway polyline."""
    # Project locally around the query point for exact sub-10m accuracy
    cos_lat = math.cos(math.radians(lat))
    km_per_deg_lat = EARTH_RADIUS_KM * math.pi / 180.0
    km_per_deg_lon = km_per_deg_lat * cos_lat

    pts_x = np.array([(plon - lon) * km_per_deg_lon for _, plon in polyline])
    pts_y = np.array([(plat - lat) * km_per_deg_lat for plat, _ in polyline])

    min_d2 = float("inf")
    for k in range(len(polyline) - 1):
        ax, ay = pts_x[k], pts_y[k]
        bx, by = pts_x[k + 1], pts_y[k + 1]
        dx, dy = bx - ax, by - ay
        seg_len2 = dx * dx + dy * dy
        if seg_len2 <= 1e-12:
            t = 0.0
        else:
            # Query point is at (0, 0), so projection of (0-a) onto (b-a) is -(a.d)/|d|^2
            t = max(0.0, min(1.0, -(ax * dx + ay * dy) / seg_len2))
        px = ax + t * dx
        py = ay + t * dy
        d2 = px * px + py * py
        if d2 < min_d2:
            min_d2 = d2
    return math.sqrt(min_d2)


def point_in_polygon(x: float, y: float, poly: list[tuple[float, float]]) -> bool:
    """Ray-casting point-in-polygon check."""
    inside = False
    n = len(poly)
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        if ((yi > y) != (yj > y)) and (x < (xj - xi) * (y - yi) / (yj - yi + 1e-15) + xi):
            inside = not inside
        j = i
    return inside


def _noaa_solar_params(jd: float) -> tuple[float, float]:
    """Return (declination_deg, equation_of_time_min) at given Julian Day."""
    jc = (jd - 2451545.0) / 36525.0
    geom_mean_long = (280.46646 + jc * (36000.76983 + jc * 0.0003032)) % 360.0
    geom_mean_anom = 357.52911 + jc * (35999.05029 - 0.0001537 * jc)
    eccent = 0.016708634 - jc * (0.000042037 + 0.0000001267 * jc)
    sun_eq_ctr = (
        math.sin(math.radians(geom_mean_anom)) * (1.914602 - jc * (0.004817 + 0.000014 * jc))
        + math.sin(math.radians(2 * geom_mean_anom)) * (0.019993 - 0.000101 * jc)
        + math.sin(math.radians(3 * geom_mean_anom)) * 0.000289
    )
    sun_true_long = geom_mean_long + sun_eq_ctr
    omega = 125.04 - 1934.136 * jc
    sun_app_long = sun_true_long - 0.00569 - 0.00478 * math.sin(math.radians(omega))
    mean_obliq = 23.0 + (26.0 + (21.448 - jc * (46.815 + jc * (0.00059 - jc * 0.001813))) / 60.0) / 60.0
    obliq_corr = mean_obliq + 0.00256 * math.cos(math.radians(omega))
    declin = math.degrees(math.asin(math.sin(math.radians(obliq_corr)) * math.sin(math.radians(sun_app_long))))
    var_y = math.tan(math.radians(obliq_corr / 2.0)) ** 2
    eq_time = 4.0 * math.degrees(
        var_y * math.sin(2.0 * math.radians(geom_mean_long))
        - 2.0 * eccent * math.sin(math.radians(geom_mean_anom))
        + 4.0 * eccent * var_y * math.sin(math.radians(geom_mean_anom)) * math.cos(2.0 * math.radians(geom_mean_long))
        - 0.5 * var_y * var_y * math.sin(4.0 * math.radians(geom_mean_long))
        - 1.25 * eccent * eccent * math.sin(2.0 * math.radians(geom_mean_anom))
    )
    return declin, eq_time


def noaa_solar_times_local(d: dt.date, lat: float, lon: float) -> dict[str, float]:
    """
    Exact NOAA sunrise, sunset, civil dawn (-6 deg), civil dusk (-6 deg) in UK local minutes [0, 1440).
    Performs one iteration of JD evaluation at event time for <10 second precision.
    """
    y, m, day = d.year, d.month, d.day
    if m <= 2:
        y -= 1
        m += 12
    A = y // 100
    B = 2 - A + A // 4
    jd_0h = int(365.25 * (y + 4716)) + int(30.6001 * (m + 1)) + day + B - 1524.5

    def solve_event(zenith: float, sign: float) -> float:
        # Initial estimate at 12:00 UTC
        decl, eot = _noaa_solar_params(jd_0h + 0.5)
        noon_utc = 720.0 - 4.0 * lon - eot
        cos_ha = (
            math.cos(math.radians(zenith)) / (math.cos(math.radians(lat)) * math.cos(math.radians(decl)))
            - math.tan(math.radians(lat)) * math.tan(math.radians(decl))
        )
        ha = math.degrees(math.acos(max(-1.0, min(1.0, cos_ha))))
        est_utc = noon_utc + sign * 4.0 * ha
        # Second pass at exact estimated UTC time
        decl, eot = _noaa_solar_params(jd_0h + est_utc / 1440.0)
        noon_utc = 720.0 - 4.0 * lon - eot
        cos_ha = (
            math.cos(math.radians(zenith)) / (math.cos(math.radians(lat)) * math.cos(math.radians(decl)))
            - math.tan(math.radians(lat)) * math.tan(math.radians(decl))
        )
        ha = math.degrees(math.acos(max(-1.0, min(1.0, cos_ha))))
        return noon_utc + sign * 4.0 * ha

    offset_min = (
        dt.datetime(d.year, d.month, d.day, 12, 0, tzinfo=dt.timezone.utc)
        .astimezone(UK_TZ)
        .utcoffset()
        .total_seconds()
        / 60.0
    )
    decl_noon, eot_noon = _noaa_solar_params(jd_0h + 0.5)
    noon_local = (720.0 - 4.0 * lon - eot_noon) + offset_min

    return {
        "civil_dawn": solve_event(96.0, -1.0) + offset_min,
        "sunrise": solve_event(90.833, -1.0) + offset_min,
        "solar_noon": noon_local,
        "sunset": solve_event(90.833, +1.0) + offset_min,
        "civil_dusk": solve_event(96.0, +1.0) + offset_min,
        "tz_offset_min": offset_min,
    }


def fmt_hhmm(minutes: float) -> str:
    m = int(round(minutes)) % 1440
    return f"{m // 60:02d}:{m % 60:02d}"


# =============================================================================
# MULTIPLE TESTING & CIRCULAR STATISTICS HELPERS
# =============================================================================

def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR q-values preserving input shape."""
    p = np.asarray(pvals, dtype=float)
    shape = p.shape
    flat = p.ravel()
    m = len(flat)
    order = np.argsort(flat)
    ranked = flat[order]
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = q
    return out.reshape(shape)


def holm_bonferroni(pvals: np.ndarray) -> np.ndarray:
    """Holm-Bonferroni step-down FWER-adjusted p-values preserving input shape."""
    p = np.asarray(pvals, dtype=float)
    shape = p.shape
    flat = p.ravel()
    m = len(flat)
    order = np.argsort(flat)
    ranked = flat[order]
    adj = ranked * (m - np.arange(m))
    adj = np.maximum.accumulate(adj)
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = adj
    return out.reshape(shape)


def rayleigh_test(angles_rad: np.ndarray) -> dict[str, float]:
    """Rayleigh test for circular uniformity (exact small-sample Berens/Zar approximation)."""
    n = len(angles_rad)
    if n < 2:
        return {"n": n, "R_bar": 0.0, "Z": 0.0, "mean_angle_rad": 0.0, "p_value": 1.0}
    c = float(np.sum(np.cos(angles_rad)))
    s = float(np.sum(np.sin(angles_rad)))
    R = math.hypot(c, s)
    R_bar = R / n
    Z = n * R_bar * R_bar
    mean_ang = math.atan2(s, c) % (2.0 * math.pi)
    # Zar (1999) / Greenwood & Durand finite-sample correction
    p = math.exp(-Z) * (
        1.0
        + (2.0 * Z - Z * Z) / (4.0 * n)
        - (24.0 * Z - 132.0 * Z * Z + 76.0 * Z ** 3 - 9.0 * Z ** 4) / (288.0 * n * n)
    )
    p = float(np.clip(p, 0.0, 1.0))
    return {"n": int(n), "R_bar": round(R_bar, 4), "Z": round(Z, 4), "mean_angle_rad": round(mean_ang, 4), "p_value": round(p, 6)}


def rao_spacing_test(angles_rad: np.ndarray, n_sim: int = 10000, seed: int = SEED) -> dict[str, float]:
    """Rao's spacing test U (in degrees) with exact Monte Carlo p-value."""
    n = len(angles_rad)
    if n < 3:
        return {"n": n, "U_deg": 0.0, "p_value": 1.0}
    ang_deg = np.sort(np.degrees(angles_rad) % 360.0)
    spacings = np.empty(n)
    spacings[:-1] = np.diff(ang_deg)
    spacings[-1] = 360.0 - ang_deg[-1] + ang_deg[0]
    lam = 360.0 / n
    u_obs = 0.5 * float(np.sum(np.abs(spacings - lam)))

    rng = np.random.default_rng(seed)
    sims = np.sort(rng.uniform(0.0, 360.0, size=(n_sim, n)), axis=1)
    sp = np.empty_like(sims)
    sp[:, :-1] = np.diff(sims, axis=1)
    sp[:, -1] = 360.0 - sims[:, -1] + sims[:, 0]
    u_sim = 0.5 * np.sum(np.abs(sp - lam), axis=1)
    p = (1 + int(np.sum(u_sim >= u_obs - 1e-12))) / (n_sim + 1)
    return {"n": int(n), "U_deg": round(u_obs, 3), "expected_U_deg": round(float(u_sim.mean()), 3), "p_value": round(p, 6)}


def kuiper_test(angles_rad: np.ndarray, n_sim: int = 10000, seed: int = SEED + 1) -> dict[str, float]:
    """Kuiper's V test for circular uniformity with exact Monte Carlo p-value."""
    n = len(angles_rad)
    if n < 3:
        return {"n": n, "V": 0.0, "V_star": 0.0, "p_value": 1.0}
    u = np.sort((angles_rad % (2.0 * math.pi)) / (2.0 * math.pi))
    idx = np.arange(1, n + 1)
    d_plus = float(np.max(idx / n - u))
    d_minus = float(np.max(u - (idx - 1) / n))
    v_obs = d_plus + d_minus
    v_star = v_obs * (math.sqrt(n) + 0.155 + 0.24 / math.sqrt(n))

    rng = np.random.default_rng(seed)
    us = np.sort(rng.uniform(0.0, 1.0, size=(n_sim, n)), axis=1)
    dp = np.max(idx[None, :] / n - us, axis=1)
    dm = np.max(us - (idx[None, :] - 1) / n, axis=1)
    v_sim = dp + dm
    p = (1 + int(np.sum(v_sim >= v_obs - 1e-12))) / (n_sim + 1)
    return {"n": int(n), "V": round(v_obs, 4), "V_star": round(v_star, 4), "p_value": round(p, 6)}


def exact_rate_ratio(k1: int, e1: float, k2: int, e2: float) -> dict[str, float]:
    """Exact conditional Poisson/Binomial test comparing two incidence rates k1/e1 vs k2/e2."""
    n = k1 + k2
    p0 = e1 / (e1 + e2)
    rate1 = k1 / e1 if e1 > 0 else 0.0
    rate2 = k2 / e2 if e2 > 0 else 0.0
    irr = rate1 / rate2 if rate2 > 0 else float("inf")
    if n == 0:
        return {"k1": k1, "e1": round(e1, 2), "k2": k2, "e2": round(e2, 2), "irr": 1.0, "ci95": [0.0, float("inf")], "p_two_sided": 1.0}
    res = stats.binomtest(k1, n, p=p0, alternative="two-sided")
    ci = res.proportion_ci(confidence_level=0.95, method="exact")
    # Convert binomial proportion CI for p = (IRR * e1) / (IRR * e1 + e2) back to IRR
    def p_to_irr(p_val: float) -> float:
        if p_val <= 0.0:
            return 0.0
        if p_val >= 1.0:
            return float("inf")
        return (p_val / (1.0 - p_val)) * (e2 / e1)
    return {
        "k1": int(k1),
        "e1": round(float(e1), 2),
        "k2": int(k2),
        "e2": round(float(e2), 2),
        "rate1_per_yr": round(rate1 * 365.25, 4),
        "rate2_per_yr": round(rate2 * 365.25, 4),
        "irr": round(float(irr), 4) if math.isfinite(irr) else None,
        "ci95": [round(p_to_irr(ci.low), 4), round(p_to_irr(ci.high), 4) if math.isfinite(p_to_irr(ci.high)) else None],
        "p_two_sided": round(float(res.pvalue), 6),
    }


# =============================================================================
# DATA LOADING & GEOCODE RESOLUTION
# =============================================================================

def load_towns_txt() -> dict[str, tuple[float, float]]:
    coords: dict[str, tuple[float, float]] = {}
    for line in (BASELINE_DATA / "towns.txt").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        name, lat_s, lon_s = line.rsplit(" ", 2)
        coords[name] = (float(lat_s), float(lon_s))
    return coords


def load_optional_geocoded_towns() -> tuple[dict[str, tuple[float, float]], dict[str, Any] | None]:
    """Load verified town-centre WGS84 coordinates (geocoded_towns.json) if available."""
    path = DEEP_DATA / "geocoded_towns.json"
    if not path.exists():
        return {}, None
    raw = json.loads(path.read_text(encoding="utf-8"))
    mapping: dict[str, tuple[float, float]] = {}

    if isinstance(raw, dict):
        by_ct = raw.get("by_county_town")
        if isinstance(by_ct, dict):
            for k, v in by_ct.items():
                if isinstance(v, dict) and v.get("lat") is not None and v.get("lon") is not None:
                    lat_f, lon_f = float(v["lat"]), float(v["lon"])
                    mapping[k] = (lat_f, lon_f)
                    if v.get("county") and v.get("town"):
                        mapping[f"{v['county']}|{v['town']}"] = (lat_f, lon_f)
                        mapping[f"{v['county']}::{v['town']}"] = (lat_f, lon_f)
                    if v.get("town") and v["town"] not in mapping:
                        mapping[v["town"]] = (lat_f, lon_f)
        by_id = raw.get("by_observation_id")
        if isinstance(by_id, dict):
            for obs_id, v in by_id.items():
                if isinstance(v, dict) and v.get("lat") is not None and v.get("lon") is not None:
                    mapping[f"ID::{obs_id}"] = (float(v["lat"]), float(v["lon"]))
    return mapping, raw


def load_frozen_corpus() -> dict[str, Any]:
    obs = json.loads((BASELINE_DATA / "observations.json").read_text(encoding="utf-8"))
    timing_path = STALBRIDGE_DATA / "timing.json"
    if timing_path.exists():
        _tmap = {x["id"]: x["time"] for x in json.loads(timing_path.read_text(encoding="utf-8"))}
        for _r in obs["rows"]:
            if _r["id"] in _tmap:
                assert _r["time"] == _tmap[_r["id"]], f"Timing mismatch on {_r['id']}"
    towns_txt = load_towns_txt()
    geo_override, geo_raw = load_optional_geocoded_towns()
    by_obs_id = geo_raw.get("by_observation_id", {}) if isinstance(geo_raw, dict) else {}

    rows = obs["rows"]
    for r in rows:
        r["scope"] = (
            "Reference" if r["focus"]
            else "Primary" if not r["omit"]
            else "Broad only" if r["kind"] == "Individual"
            else r["kind"]
        )
        r["start_date"] = dt.date.fromisoformat(r["start"])
        r["end_date"] = dt.date.fromisoformat(r["end"])
        r["a"] = (r["start_date"] - STUDY_START).days
        r["b"] = (r["end_date"] - STUDY_START).days
        r["mid"] = 0.5 * (r["a"] + r["b"])
        r["year"] = int(r["start"][:4])
        r["month"] = int(r["start"][5:7])

        # Exact coordinates: prefer geocoded_towns.json by ID or County::Town, else towns.txt
        id_key = f"ID::{r['id']}"
        ct_key = f"{r['county']}::{r['town']}"
        town_key = f"{r['county']}|{r['town']}"
        place_fallback = "Poole" if r["town"].startswith("Poole") else r["town"]
        if id_key in geo_override:
            r["lat"], r["lon"] = geo_override[id_key]
            r["coord_source"] = "geocoded_towns.json"
        elif ct_key in geo_override:
            r["lat"], r["lon"] = geo_override[ct_key]
            r["coord_source"] = "geocoded_towns.json"
        elif town_key in geo_override:
            r["lat"], r["lon"] = geo_override[town_key]
            r["coord_source"] = "geocoded_towns.json"
        elif r["town"] in geo_override:
            r["lat"], r["lon"] = geo_override[r["town"]]
            r["coord_source"] = "geocoded_towns.json"
        elif place_fallback in geo_override:
            r["lat"], r["lon"] = geo_override[place_fallback]
            r["coord_source"] = "geocoded_towns.json"
        elif place_fallback in towns_txt:
            r["lat"], r["lon"] = towns_txt[place_fallback]
            r["coord_source"] = "towns.txt"
        else:
            r["lat"], r["lon"] = None, None
            r["coord_source"] = "none"

        # Attach OSRM driving distance & drive time from Poole if supplied by geocoded_towns.json
        geo_meta = by_obs_id.get(r["id"])
        if isinstance(geo_meta, dict):
            r["road_km_from_poole"] = geo_meta.get("road_distance_km_from_poole")
            r["drive_min_from_poole"] = geo_meta.get("drive_minutes_from_poole")
        else:
            r["road_km_from_poole"] = None
            r["drive_min_from_poole"] = None

        # Also keep raw towns.txt coords for direct comparison
        if place_fallback in towns_txt:
            r["lat_txt"], r["lon_txt"] = towns_txt[place_fallback]
        else:
            r["lat_txt"], r["lon_txt"] = None, None

    primary = [r for r in rows if r["scope"] == "Primary"]
    broad = [r for r in rows if r["kind"] == "Individual"]
    ref = next(r for r in rows if r["focus"])

    def keep_one_per_source(rs: list[dict[str, Any]]) -> list[dict[str, Any]]:
        seen = set()
        out = []
        for r in sorted(rs, key=lambda x: (x["start"], x["id"])):
            u = r["sources"][0]["url"]
            if u not in seen:
                seen.add(u)
                out.append(r)
        return out

    one_per_source = keep_one_per_source(primary)

    return {
        "obs": obs,
        "rows": rows,
        "primary": primary,
        "broad": broad,
        "ref": ref,
        "one_per_source": one_per_source,
        "towns_txt": towns_txt,
        "geo_override_used": bool(geo_override),
        "geo_override_count": len(geo_override),
    }


# =============================================================================
# PILLAR 1: EXACT GEODESIC GEOMETRY vs 10 KM GRID AUDIT, SDE & HIGHWAY CORRIDORS
# =============================================================================

def standard_deviational_ellipse(lats: np.ndarray, lons: np.ndarray, weights: np.ndarray | None = None) -> dict[str, Any]:
    """Yuill's Standard Deviational Ellipse on local metric coordinates (km)."""
    n = len(lats)
    if n < 3:
        return {"n": n, "error": "insufficient_points"}
    w = np.ones(n, dtype=float) if weights is None else np.asarray(weights, dtype=float)
    w = w / np.sum(w)
    lat0 = float(np.sum(w * lats))
    lon0 = float(np.sum(w * lons))
    x, y = project_local_km(lats, lons, lat0=lat0, lon0=lon0)
    mx = float(np.sum(w * x))
    my = float(np.sum(w * y))
    dx, dy = x - mx, y - my
    # Weighted covariance matrix (population / Yuill convention)
    cxx = float(np.sum(w * dx * dx))
    cyy = float(np.sum(w * dy * dy))
    cxy = float(np.sum(w * dx * dy))
    cov = np.array([[cxx, cxy], [cxy, cyy]])
    evals, evecs = np.linalg.eigh(cov)
    # Sort descending
    idx = np.argsort(evals)[::-1]
    evals = np.maximum(evals[idx], 0.0)
    evecs = evecs[:, idx]
    sigma_maj = math.sqrt(float(evals[0]))
    sigma_min = math.sqrt(float(evals[1]))
    # Principal axis eigenvector (vx=East, vy=North) -> compass bearing clockwise from North [0, 180)
    vx, vy = float(evecs[0, 0]), float(evecs[1, 0])
    bearing_deg = (math.degrees(math.atan2(vx, vy)) % 180.0)
    ecc = math.sqrt(max(0.0, 1.0 - (sigma_min / sigma_maj) ** 2)) if sigma_maj > 0 else 0.0
    aniso = sigma_maj / sigma_min if sigma_min > 0 else float("inf")
    return {
        "n": int(n),
        "centroid_lat": round(lat0, 4),
        "centroid_lon": round(lon0, 4),
        "sigma_major_km": round(sigma_maj, 2),
        "sigma_minor_km": round(sigma_min, 2),
        "anisotropy_ratio": round(aniso, 3),
        "eccentricity": round(ecc, 4),
        "principal_bearing_deg_from_north": round(bearing_deg, 1),
        "axis_orientation_label": f"{bearing_deg:.1f}° / {(bearing_deg + 180.0) % 360.0:.1f}° (ENE–WSW)" if 45 <= bearing_deg <= 85 else f"{bearing_deg:.1f}° / {(bearing_deg + 180.0) % 360.0:.1f}°",
    }


def run_pillar1_geometry(data: dict[str, Any]) -> dict[str, Any]:
    broad = data["broad"]
    primary = data["primary"]
    ref = data["ref"]

    # --- 1A. 10 km Grid vs Exact Haversine Audit (4,851 Broad pairs + 3,081 Primary + 99 Reference) ---
    def audit_pairs(rows: list[dict[str, Any]], label: str) -> dict[str, Any]:
        coords = np.array([[r["lat"], r["lon"]] for r in rows], dtype=float)
        grids = np.array([r["grid"] for r in rows], dtype=float)
        d_geo = haversine_matrix(coords)
        d_grid = cdist(grids, grids)
        iu, ju = np.triu_indices(len(rows), 1)
        g_geo = d_geo[iu, ju]
        g_grd = d_grid[iu, ju]
        diff = g_grd - g_geo  # positive = grid overestimates distance
        abs_diff = np.abs(diff)

        reclass = {}
        for thresh in [10, 15, 20, 30, 50, 75]:
            in_grid = g_grd <= thresh
            in_geo = g_geo <= thresh
            fp = int(np.sum(in_grid & ~in_geo))   # grid<=T, exact>T
            fn = int(np.sum(~in_grid & in_geo))   # grid>T, exact<=T
            both = int(np.sum(in_grid & in_geo))
            union = both + fp + fn
            reclass[str(thresh)] = {
                "grid_le_thresh": int(np.sum(in_grid)),
                "exact_le_thresh": int(np.sum(in_geo)),
                "both": both,
                "grid_only_false_pos": fp,
                "exact_only_false_neg": fn,
                "total_reclassified": fp + fn,
                "pct_of_union_reclassified": round(100.0 * (fp + fn) / union, 2) if union > 0 else 0.0,
                "jaccard_agreement": round(both / union, 4) if union > 0 else 1.0,
            }

        # List notable reclassified strict-screen pairs (same site + shared role + hi<=90d) at 20/30/50 km
        strict_flips = []
        for k_idx, (i, j) in enumerate(zip(iu, ju)):
            ri, rj = rows[i], rows[j]
            same_site = (ri["site"] == rj["site"] != "Unclear")
            shared_role = any(" / " in t for t in (set(ri["traits"]) & set(rj["traits"])))
            hi_gap = max(ri["b"] - rj["a"], rj["b"] - ri["a"])
            if same_site and shared_role and hi_gap <= 90:
                for thresh in [20, 30, 50]:
                    if (g_grd[k_idx] <= thresh) != (g_geo[k_idx] <= thresh):
                        strict_flips.append({
                            "pair": [ri["id"], rj["id"]],
                            "towns": [ri["town"], rj["town"]],
                            "threshold_km": thresh,
                            "grid_km": round(float(g_grd[k_idx]), 2),
                            "exact_km": round(float(g_geo[k_idx]), 2),
                            "max_days": int(hi_gap),
                            "direction": "dropped_by_exact" if g_grd[k_idx] <= thresh else "gained_by_exact",
                        })

        # Largest absolute errors
        top_err_idx = np.argsort(abs_diff)[::-1][:10]
        worst_pairs = [
            {
                "pair": [rows[int(iu[k])]["id"], rows[int(ju[k])]["id"]],
                "towns": [rows[int(iu[k])]["town"], rows[int(ju[k])]["town"]],
                "grid_km": round(float(g_grd[k]), 2),
                "exact_km": round(float(g_geo[k]), 2),
                "error_km": round(float(diff[k]), 2),
            }
            for k in top_err_idx
        ]

        # Check towns.txt vs geocoded_towns.json shift if override used
        shift_summary = None
        if data["geo_override_used"]:
            coords_txt = np.array([[r["lat_txt"], r["lon_txt"]] for r in rows], dtype=float)
            pt_shifts = haversine_km(coords[:, 0], coords[:, 1], coords_txt[:, 0], coords_txt[:, 1])
            shift_summary = {
                "mean_point_shift_km": round(float(np.mean(pt_shifts)), 3),
                "max_point_shift_km": round(float(np.max(pt_shifts)), 3),
                "n_shifted_gt_0_5km": int(np.sum(pt_shifts > 0.5)),
            }

        return {
            "cohort": label,
            "n_records": len(rows),
            "n_pairs": int(len(iu)),
            "signed_bias_km": round(float(np.mean(diff)), 3),
            "mae_km": round(float(np.mean(abs_diff)), 3),
            "rmse_km": round(float(np.sqrt(np.mean(diff ** 2))), 3),
            "median_abs_err_km": round(float(np.median(abs_diff)), 3),
            "p95_abs_err_km": round(float(np.percentile(abs_diff, 95)), 3),
            "p99_abs_err_km": round(float(np.percentile(abs_diff, 99)), 3),
            "max_abs_err_km": round(float(np.max(abs_diff)), 3),
            "pearson_r": round(float(np.corrcoef(g_geo, g_grd)[0, 1]), 6),
            "boundary_reclassification": reclass,
            "strict_screen_90d_flips": strict_flips,
            "largest_errors": worst_pairs,
            "geocode_refinement_shift": shift_summary,
        }

    broad_audit = audit_pairs(broad, "Broad (99)")
    primary_audit = audit_pairs(primary, "Primary (79)")

    # Reference DOR-15 vs 99 Broad pairs
    ref_coords = np.array([ref["lat"], ref["lon"]], dtype=float)
    ref_grid = np.array(ref["grid"], dtype=float)
    ref_geo = np.array([haversine_km(ref_coords[0], ref_coords[1], r["lat"], r["lon"]) for r in broad])
    ref_grd = np.array([math.dist(ref_grid, r["grid"]) for r in broad])
    ref_diff = ref_grd - ref_geo
    ref_reclass = {}
    ref_flips = []
    for thresh in [10, 15, 20, 30, 50, 75]:
        ig = ref_grd <= thresh
        ie = ref_geo <= thresh
        fp = int(np.sum(ig & ~ie))
        fn = int(np.sum(~ig & ie))
        ref_reclass[str(thresh)] = {
            "grid_le_thresh": int(np.sum(ig)),
            "exact_le_thresh": int(np.sum(ie)),
            "grid_only_false_pos": fp,
            "exact_only_false_neg": fn,
            "total_reclassified": fp + fn,
        }
        if thresh in (20, 30, 50):
            for idx_b in np.where(ig != ie)[0]:
                r = broad[int(idx_b)]
                ref_flips.append({
                    "id": r["id"],
                    "town": r["town"],
                    "county": r["county"],
                    "threshold_km": thresh,
                    "grid_km": round(float(ref_grd[idx_b]), 2),
                    "exact_km": round(float(ref_geo[idx_b]), 2),
                    "direction": "dropped_by_exact" if ig[idx_b] else "gained_by_exact",
                })

    # Key reference distances from Poole (DOR-15)
    key_towns = ["Poole", "Poole · Canford Heath East", "Poole · Penn Hill", "Bournemouth", "Christchurch", "Wimborne", "Colehill", "West Moors",
                 "Ringwood", "Blandford Forum", "Stalbridge", "Weymouth", "Southampton", "Salisbury", "Plymouth"]
    key_ref_dists = {}
    for kt in key_towns:
        match = next((r for r in broad if r["town"] == kt), None)
        if match:
            g_km = haversine_km(ref["lat"], ref["lon"], match["lat"], match["lon"])
            gr_km = math.dist(ref["grid"], match["grid"])
            entry_d = {"exact_km": round(float(g_km), 2), "grid_km": round(float(gr_km), 2), "err_km": round(float(gr_km - g_km), 2)}
            if match.get("road_km_from_poole") is not None:
                entry_d["road_km"] = round(float(match["road_km_from_poole"]), 2)
                entry_d["drive_min"] = round(float(match["drive_min_from_poole"]), 1)
                if g_km > 1.0:
                    entry_d["detour_ratio"] = round(float(match["road_km_from_poole"]) / float(g_km), 3)
            key_ref_dists[kt] = entry_d

    # Road detour summary across all Broad records with road_km > 0 and exact_km > 5 km
    detours = [
        float(r["road_km_from_poole"]) / float(haversine_km(ref["lat"], ref["lon"], r["lat"], r["lon"]))
        for r in broad
        if r.get("road_km_from_poole") is not None and haversine_km(ref["lat"], ref["lon"], r["lat"], r["lon"]) > 5.0
    ]
    road_detour_summary = {
        "n_records_gt_5km": len(detours),
        "median_road_to_geodesic_ratio": round(float(np.median(detours)), 3) if detours else None,
        "mean_road_to_geodesic_ratio": round(float(np.mean(detours)), 3) if detours else None,
        "iqr": [round(float(np.percentile(detours, 25)), 3), round(float(np.percentile(detours, 75)), 3)] if detours else None,
    }

    ref_audit = {
        "n_pairs": len(broad),
        "signed_bias_km": round(float(np.mean(ref_diff)), 3),
        "mae_km": round(float(np.mean(np.abs(ref_diff))), 3),
        "rmse_km": round(float(np.sqrt(np.mean(ref_diff ** 2))), 3),
        "max_abs_err_km": round(float(np.max(np.abs(ref_diff))), 3),
        "boundary_reclassification": ref_reclass,
        "reclassified_pairs_20_30_50": ref_flips,
        "key_town_distances_from_poole": key_ref_dists,
        "osrm_road_detour_summary": road_detour_summary,
    }

    # Verify exact analysis.py primary strict-screen count (30 km / 90 d) grid vs exact Haversine
    def strict_count_30_90(rows: list[dict[str, Any]], use_exact: bool) -> int:
        coords = np.array([[r["lat"], r["lon"]] for r in rows], dtype=float)
        grids = np.array([r["grid"] for r in rows], dtype=float)
        dm = haversine_matrix(coords) if use_exact else cdist(grids, grids)
        cnt = 0
        for i, j in itertools.combinations(range(len(rows)), 2):
            ri, rj = rows[i], rows[j]
            if (ri["site"] == rj["site"] != "Unclear"
                and any(" / " in t for t in (set(ri["traits"]) & set(rj["traits"])))
                and max(ri["b"] - rj["a"], rj["b"] - ri["a"]) <= 90
                and dm[i, j] <= 30.0):
                cnt += 1
        return cnt

    strict_comparison = {
        "primary_30km_90d_grid": strict_count_30_90(primary, False),
        "primary_30km_90d_exact_haversine": strict_count_30_90(primary, True),
        "broad_30km_90d_grid": strict_count_30_90(broad, False),
        "broad_30km_90d_exact_haversine": strict_count_30_90(broad, True),
    }

    # --- 1B. Directional Anisotropy (Standard Deviational Ellipses + Pairwise Axial Bearings) ---
    county_counts = collections.Counter(r["county"] for r in primary)
    w_county_eq = np.array([1.0 / county_counts[r["county"]] for r in primary])

    sde_results = {
        "primary_all": standard_deviational_ellipse(np.array([r["lat"] for r in primary]), np.array([r["lon"] for r in primary])),
        "primary_county_equal_weighted": standard_deviational_ellipse(np.array([r["lat"] for r in primary]), np.array([r["lon"] for r in primary]), weights=w_county_eq),
        "broad_all": standard_deviational_ellipse(np.array([r["lat"] for r in broad]), np.array([r["lon"] for r in broad])),
        "primary_watch": standard_deviational_ellipse(
            np.array([r["lat"] for r in primary if "watch" in r["tags"]]),
            np.array([r["lon"] for r in primary if "watch" in r["tags"]]),
        ),
        "primary_safe": standard_deviational_ellipse(
            np.array([r["lat"] for r in primary if "safe" in r["tags"]]),
            np.array([r["lon"] for r in primary if "safe" in r["tags"]]),
        ),
        "primary_medal": standard_deviational_ellipse(
            np.array([r["lat"] for r in primary if "medal" in r["tags"]]),
            np.array([r["lon"] for r in primary if "medal" in r["tags"]]),
        ),
        "dorset_primary": standard_deviational_ellipse(
            np.array([r["lat"] for r in primary if r["county"] == "Dorset"]),
            np.array([r["lon"] for r in primary if r["county"] == "Dorset"]),
        ),
        "hampshire_primary": standard_deviational_ellipse(
            np.array([r["lat"] for r in primary if r["county"] == "Hampshire"]),
            np.array([r["lon"] for r in primary if r["county"] == "Hampshire"]),
        ),
    }

    # Axial bearing test (2*theta) for non-zero-distance Primary pairs within 50 km & 90 days
    pair_bearings = []
    for i, j in itertools.combinations(range(len(primary)), 2):
        ri, rj = primary[i], primary[j]
        dkm = haversine_km(ri["lat"], ri["lon"], rj["lat"], rj["lon"])
        hi_gap = max(ri["b"] - rj["a"], rj["b"] - ri["a"])
        if 1.0 <= dkm <= 50.0 and hi_gap <= 90:
            x1, y1 = project_local_km(np.array([ri["lat"]]), np.array([ri["lon"]]))
            x2, y2 = project_local_km(np.array([rj["lat"]]), np.array([rj["lon"]]))
            ang = math.atan2(float(x2[0] - x1[0]), float(y2[0] - y1[0])) % math.pi
            pair_bearings.append(ang)
    if len(pair_bearings) >= 3:
        axial_test = rayleigh_test(2.0 * np.array(pair_bearings))
        axial_test["mean_axis_deg_from_north"] = round(math.degrees(axial_test["mean_angle_rad"] / 2.0) % 180.0, 1)
    else:
        axial_test = {"n": len(pair_bearings), "note": "too_few_pairs"}

    # --- 1C. Major Arterial Trunk Road Corridor Proximity Analysis ---
    all_10_highways = {**HIGHWAYS, **SECONDARY_HIGHWAYS}
    for r in data["rows"]:
        if r["lat"] is not None:
            hdists = {hname: point_to_polyline_km(r["lat"], r["lon"], pts) for hname, pts in HIGHWAYS.items()}
            nearest_h = min(hdists, key=hdists.get)
            r["highway_dists_km"] = {k: round(v, 2) for k, v in hdists.items()}
            r["nearest_highway"] = nearest_h
            r["min_highway_km"] = round(hdists[nearest_h], 2)
            hd10 = {hname: point_to_polyline_km(r["lat"], r["lon"], pts) for hname, pts in all_10_highways.items()}
            nearest_10 = min(hd10, key=hd10.get)
            r["nearest_highway_10"] = nearest_10
            r["min_highway_10_km"] = round(hd10[nearest_10], 2)
        else:
            r["highway_dists_km"] = {}
            r["nearest_highway"] = None
            r["min_highway_km"] = None
            r["nearest_highway_10"] = None
            r["min_highway_10_km"] = None

    # Uniform land-area null across the 5-county polygon (10,000 points)
    rng = np.random.default_rng(SEED)
    lons_poly = [p[0] for p in STUDY_LAND_POLYGON_LONLAT]
    lats_poly = [p[1] for p in STUDY_LAND_POLYGON_LONLAT]
    lon_min, lon_max = min(lons_poly), max(lons_poly)
    lat_min, lat_max = min(lats_poly), max(lats_poly)
    land_pts = []
    while len(land_pts) < 10000:
        batch_lon = rng.uniform(lon_min, lon_max, size=4000)
        batch_lat = rng.uniform(lat_min, lat_max, size=4000)
        # Area correction cos(lat) rejection (tiny across 1.4 deg but exact!)
        keep_cos = rng.uniform(0.0, 1.0, size=4000) <= np.cos(np.radians(batch_lat))
        for la, lo, ok in zip(batch_lat, batch_lon, keep_cos):
            if ok and point_in_polygon(float(lo), float(la), STUDY_LAND_POLYGON_LONLAT):
                land_pts.append((float(la), float(lo)))
                if len(land_pts) == 10000:
                    break
    null_hw_dists = np.array([
        min(point_to_polyline_km(la, lo, pts) for pts in HIGHWAYS.values())
        for la, lo in land_pts
    ])

    prim_hw = np.array([r["min_highway_km"] for r in primary])
    broad_hw = np.array([r["min_highway_km"] for r in broad])
    mw_land_prim = stats.mannwhitneyu(prim_hw, null_hw_dists, alternative="two-sided")
    mw_land_broad = stats.mannwhitneyu(broad_hw, null_hw_dists, alternative="two-sided")

    # Within-corpus category contrasts (controls for settlement-near-highway confounding!)
    cat_specs = {
        "watch": [r["min_highway_km"] for r in primary if "watch" in r["tags"]],
        "non_watch": [r["min_highway_km"] for r in primary if "watch" not in r["tags"]],
        "safe": [r["min_highway_km"] for r in primary if "safe" in r["tags"]],
        "non_safe": [r["min_highway_km"] for r in primary if "safe" not in r["tags"]],
        "medal": [r["min_highway_km"] for r in primary if "medal" in r["tags"]],
        "non_medal": [r["min_highway_km"] for r in primary if "medal" not in r["tags"]],
        "grinder_broad": [r["min_highway_km"] for r in broad if "grinder" in r["tags"]],
        "non_grinder_broad": [r["min_highway_km"] for r in broad if "grinder" not in r["tags"]],
        "home": [r["min_highway_km"] for r in primary if r["site"] == "Home"],
        "business": [r["min_highway_km"] for r in primary if r["site"] == "Business"],
        "linked_cluster": [r["min_highway_km"] for r in broad if r["cluster"]],
        "unlinked": [r["min_highway_km"] for r in broad if not r["cluster"]],
    }

    def summarize_vec(vals: list[float] | np.ndarray) -> dict[str, Any]:
        v = np.asarray(vals, dtype=float)
        return {
            "n": int(len(v)),
            "median_km": round(float(np.median(v)), 2) if len(v) else None,
            "mean_km": round(float(np.mean(v)), 2) if len(v) else None,
            "iqr_km": [round(float(np.percentile(v, 25)), 2), round(float(np.percentile(v, 75)), 2)] if len(v) else None,
            "pct_within_5km": round(100.0 * float(np.mean(v <= 5.0)), 1) if len(v) else None,
            "pct_within_10km": round(100.0 * float(np.mean(v <= 10.0)), 1) if len(v) else None,
        }

    contrasts_list = [
        ("watch_vs_non_watch", "watch", "non_watch"),
        ("safe_vs_non_safe", "safe", "non_safe"),
        ("medal_vs_non_medal", "medal", "non_medal"),
        ("grinder_vs_non_grinder_broad", "grinder_broad", "non_grinder_broad"),
        ("home_vs_business", "home", "business"),
        ("linked_vs_unlinked_broad", "linked_cluster", "unlinked"),
    ]
    raw_ps = []
    contrast_out = {}
    for cname, g1, g2 in contrasts_list:
        v1, v2 = np.array(cat_specs[g1]), np.array(cat_specs[g2])
        u_stat, p_val = stats.mannwhitneyu(v1, v2, alternative="two-sided")
        raw_ps.append(float(p_val))
        contrast_out[cname] = {
            "group1": g1,
            "group2": g2,
            "n1": int(len(v1)),
            "n2": int(len(v2)),
            "median1_km": round(float(np.median(v1)), 2),
            "median2_km": round(float(np.median(v2)), 2),
            "diff_median_km": round(float(np.median(v1) - np.median(v2)), 2),
            "u_stat": round(float(u_stat), 1),
            "p_raw": round(float(p_val), 6),
        }
    fdr_q = bh_fdr(np.array(raw_ps))
    for (cname, _, _), qv in zip(contrasts_list, fdr_q):
        contrast_out[cname]["q_bh_fdr"] = round(float(qv), 6)

    # Disjoint category Kruskal-Wallis (Watch-only vs Safe-only vs Watch+Safe/Medal multi-tag)
    g_watch_only = [r["min_highway_km"] for r in primary if r["tags"] == ["watch"]]
    g_safe_only = [r["min_highway_km"] for r in primary if r["tags"] == ["safe"]]
    g_medal_any = [r["min_highway_km"] for r in primary if "medal" in r["tags"]]
    g_multi = [r["min_highway_km"] for r in primary if len(r["tags"]) >= 2 and "medal" not in r["tags"]]
    kw_stat, kw_p = stats.kruskal(g_watch_only, g_safe_only, g_medal_any, g_multi)

    nearest_hw_counts_prim = collections.Counter(r["nearest_highway"] for r in primary)
    nearest_hw_counts_broad = collections.Counter(r["nearest_highway"] for r in broad)

    # 10-highway sensitivity (adds A38 Exeter-Plymouth, A350 Poole-M4, M4 Bristol-Swindon)
    medal_10 = [r["min_highway_10_km"] for r in primary if "medal" in r["tags"]]
    non_medal_10 = [r["min_highway_10_km"] for r in primary if "medal" not in r["tags"]]
    grinder_10 = [r["min_highway_10_km"] for r in broad if "grinder" in r["tags"]]
    non_grinder_10 = [r["min_highway_10_km"] for r in broad if "grinder" not in r["tags"]]
    kw10_stat, kw10_p = stats.kruskal(
        [r["min_highway_10_km"] for r in primary if r["tags"] == ["watch"]],
        [r["min_highway_10_km"] for r in primary if r["tags"] == ["safe"]],
        medal_10,
        [r["min_highway_10_km"] for r in primary if len(r["tags"]) >= 2 and "medal" not in r["tags"]],
    )
    hw10_sensitivity = {
        "highways_evaluated": list(all_10_highways.keys()),
        "primary_all": summarize_vec([r["min_highway_10_km"] for r in primary]),
        "medal_vs_non_medal_p": round(float(stats.mannwhitneyu(medal_10, non_medal_10).pvalue), 6),
        "medal_median_km": round(float(np.median(medal_10)), 2),
        "non_medal_median_km": round(float(np.median(non_medal_10)), 2),
        "grinder_vs_non_grinder_broad_p": round(float(stats.mannwhitneyu(grinder_10, non_grinder_10).pvalue), 6),
        "grinder_median_km": round(float(np.median(grinder_10)), 2),
        "kruskal_wallis_disjoint_loot": {"H": round(float(kw10_stat), 4), "p_value": round(float(kw10_p), 6)},
        "nearest_highway_10_counts_primary": dict(collections.Counter(r["nearest_highway_10"] for r in primary).most_common()),
    }

    return {
        "coord_source": "geocoded_towns.json + towns.txt fallback" if data["geo_override_used"] else "towns.txt (71 verified town centres)",
        "grid_vs_exact_audit": {
            "broad_4851_pairs": broad_audit,
            "primary_3081_pairs": primary_audit,
            "reference_99_pairs": ref_audit,
            "strict_screen_30km_90d_recheck": strict_comparison,
        },
        "directional_anisotropy": {
            "sde": sde_results,
            "pairwise_50km_90d_axial_rayleigh": axial_test,
        },
        "highway_corridor_proximity": {
            "highways_evaluated": list(HIGHWAYS.keys()),
            "dor15_poole_highway_km": ref["highway_dists_km"],
            "dor15_nearest_highway": ref["nearest_highway"],
            "dor15_min_highway_km": ref["min_highway_km"],
            "primary_all": summarize_vec(prim_hw),
            "broad_all": summarize_vec(broad_hw),
            "land_uniform_five_county_null_10k": summarize_vec(null_hw_dists),
            "primary_vs_land_null_mw_p": round(float(mw_land_prim.pvalue), 8),
            "broad_vs_land_null_mw_p": round(float(mw_land_broad.pvalue), 8),
            "confounding_caveat": "Land-uniform baseline does NOT control for urban population clustering along arterial roads; within-corpus category contrasts are the valid test of differential corridor targeting.",
            "by_category": {k: summarize_vec(v) for k, v in cat_specs.items()},
            "within_corpus_contrasts": contrast_out,
            "kruskal_wallis_disjoint_loot": {"H": round(float(kw_stat), 4), "p_value": round(float(kw_p), 6)},
            "nearest_highway_counts_primary": dict(nearest_hw_counts_prim.most_common()),
            "nearest_highway_counts_broad": dict(nearest_hw_counts_broad.most_common()),
            "extended_10_highway_sensitivity": hw10_sensitivity,
        },
    }


# =============================================================================
# PILLAR 2: MULTI-SCALE KNOX MATRIX, MANTEL/PARTIAL MANTEL, DIGGLE D, NEAR-REPEAT
# =============================================================================

def pairwise_spacetime_matrices(rows: list[dict[str, Any]]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    coords = np.array([[r["lat"], r["lon"]] for r in rows], dtype=float)
    d_km = haversine_matrix(coords)
    a = np.array([r["a"] for r in rows], dtype=float)
    b = np.array([r["b"] for r in rows], dtype=float)
    t_min = np.maximum(np.maximum(a[:, None] - b[None, :], a[None, :] - b[:, None]), 0.0)
    t_mid = np.abs(0.5 * (a + b)[:, None] - 0.5 * (a + b)[None, :])
    t_max = np.maximum(b[:, None] - a[None, :], b[None, :] - a[:, None])
    np.fill_diagonal(t_min, 0.0)
    np.fill_diagonal(t_mid, 0.0)
    np.fill_diagonal(t_max, 0.0)
    return d_km, t_min, t_mid, t_max


def build_strata_indices(rows: list[dict[str, Any]], stratified: bool) -> list[np.ndarray]:
    if not stratified:
        return [np.arange(len(rows), dtype=np.int32)]
    groups: dict[tuple[str, int], list[int]] = collections.defaultdict(list)
    for i, r in enumerate(rows):
        groups[(r["county"], r["year"])].append(i)
    return [np.array(idxs, dtype=np.int32) for idxs in groups.values() if len(idxs) > 1]


def knox_matrix_test(
    rows: list[dict[str, Any]],
    spatial_cutoffs: list[float],
    temporal_cutoffs: list[float],
    gap_mode: str = "max",
    stratified: bool = True,
    pair_filter_mask: np.ndarray | None = None,
    n_perm: int = 10000,
    seed: int = SEED,
) -> dict[str, Any]:
    """
    Vectorized multi-scale Knox space-time test across all S x T cutoffs simultaneously,
    with exact BH-FDR, Holm-Bonferroni, and global max-Z omnibus permutation test.
    """
    n = len(rows)
    d_km, t_min, t_mid, t_max = pairwise_spacetime_matrices(rows)
    t_mat = {"min": t_min, "mid": t_mid, "max": t_max}[gap_mode]

    iu, ju = np.triu_indices(n, 1)
    d_pair = d_km[iu, ju]
    if pair_filter_mask is not None:
        base_mask = pair_filter_mask
    else:
        base_mask = np.ones(len(iu), dtype=bool)

    S = len(spatial_cutoffs)
    T = len(temporal_cutoffs)

    # Precompute pair index arrays for each spatial cutoff (only keep pairs <= max spatial cutoff)
    max_s = max(spatial_cutoffs)
    active = base_mask & (d_pair <= max_s)
    act_i = iu[active]
    act_j = ju[active]
    act_d = d_pair[active]

    # Spatial membership matrix: (S, M_active) uint8
    s_mat = np.array([(act_d <= sc) for sc in spatial_cutoffs], dtype=np.float32)

    # Observed counts (S, T)
    obs_t = t_mat[act_i, act_j]
    t_obs_mat = np.array([(obs_t <= tc) for tc in temporal_cutoffs], dtype=np.float32)  # (T, M_active)
    obs_counts = (s_mat @ t_obs_mat.T).astype(np.int64)  # (S, T)

    # Permutations in chunks for low memory + high speed
    strata = build_strata_indices(rows, stratified=stratified)
    shuffleable = sum(len(g) for g in strata)
    rng = np.random.default_rng(seed)

    sim_counts = np.zeros((n_perm, S, T), dtype=np.int32)
    chunk = 1000
    for start in range(0, n_perm, chunk):
        end = min(n_perm, start + chunk)
        csize = end - start
        perm = np.tile(np.arange(n, dtype=np.int32), (csize, 1))
        for grp in strata:
            perm[:, grp] = rng.permuted(perm[:, grp], axis=1)
        if len(act_i) > 0:
            pi = perm[:, act_i]  # (csize, M_active)
            pj = perm[:, act_j]
            sim_t = t_mat[pi, pj]  # (csize, M_active)
            for ti, tc in enumerate(temporal_cutoffs):
                hit = (sim_t <= tc).astype(np.float32)  # (csize, M_active)
                sim_counts[start:end, :, ti] = np.rint(hit @ s_mat.T).astype(np.int32)

    exp_mean = sim_counts.mean(axis=0)
    exp_sd = sim_counts.std(axis=0, ddof=1)
    p_raw = (1.0 + np.sum(sim_counts >= obs_counts[None, :, :], axis=0)) / (n_perm + 1.0)
    q_fdr = bh_fdr(p_raw)
    p_holm = holm_bonferroni(p_raw)

    # Global max-Z omnibus test across all S x T cells (controls for arbitrary cross-cell correlation!)
    valid_sd = exp_sd > 1e-9
    z_obs = np.where(valid_sd, (obs_counts - exp_mean) / np.where(valid_sd, exp_sd, 1.0), 0.0)
    z_sim = np.where(valid_sd[None, :, :], (sim_counts - exp_mean[None, :, :]) / np.where(valid_sd[None, :, :], exp_sd[None, :, :], 1.0), 0.0)
    max_z_obs = float(np.max(z_obs))
    max_z_sim = np.max(z_sim, axis=(1, 2))
    omnibus_p = float((1 + np.sum(max_z_sim >= max_z_obs - 1e-12)) / (n_perm + 1))

    cells = []
    for si, sc in enumerate(spatial_cutoffs):
        for ti, tc in enumerate(temporal_cutoffs):
            o = int(obs_counts[si, ti])
            e = float(exp_mean[si, ti])
            oe = (o / e) if e > 1e-9 else (1.0 if o == 0 else None)
            cells.append({
                "s_km": sc,
                "t_days": tc,
                "observed": o,
                "expected": round(e, 3),
                "sd_null": round(float(exp_sd[si, ti]), 3),
                "excess_ratio": round(oe, 4) if oe is not None else None,
                "excess_count": round(o - e, 3),
                "z_score": round(float(z_obs[si, ti]), 3),
                "p_raw": round(float(p_raw[si, ti]), 6),
                "q_bh_fdr": round(float(q_fdr[si, ti]), 6),
                "p_holm": round(float(p_holm[si, ti]), 6),
            })

    return {
        "n_records": n,
        "n_eligible_pairs_within_max_s": int(len(act_i)),
        "gap_mode": gap_mode,
        "null_model": "stratified_county_year" if stratified else "pooled_all",
        "shuffleable_records": int(shuffleable),
        "n_perm": n_perm,
        "spatial_cutoffs_km": spatial_cutoffs,
        "temporal_cutoffs_days": temporal_cutoffs,
        "n_cells_p_raw_lt_05": int(np.sum(p_raw < 0.05)),
        "n_cells_q_fdr_lt_05": int(np.sum(q_fdr < 0.05)),
        "n_cells_p_holm_lt_05": int(np.sum(p_holm < 0.05)),
        "global_max_z_omnibus": {
            "max_z_obs": round(max_z_obs, 3),
            "p_omnibus": round(omnibus_p, 6),
        },
        "cells": cells,
    }


def near_repeat_decay_table(
    rows: list[dict[str, Any]],
    s_bins: list[tuple[float, float]],
    t_bins: list[tuple[float, float]],
    gap_mode: str = "max",
    stratified: bool = True,
    pair_filter_mask: np.ndarray | None = None,
    n_perm: int = 10000,
    seed: int = SEED + 50,
) -> dict[str, Any]:
    """Ratcliffe/Townsley disjoint space x time ring near-repeat decay matrix."""
    n = len(rows)
    d_km, t_min, t_mid, t_max = pairwise_spacetime_matrices(rows)
    t_mat = {"min": t_min, "mid": t_mid, "max": t_max}[gap_mode]

    iu, ju = np.triu_indices(n, 1)
    d_pair = d_km[iu, ju]
    base_mask = np.ones(len(iu), dtype=bool) if pair_filter_mask is None else pair_filter_mask

    max_s = max(hi for _, hi in s_bins)
    active = base_mask & (d_pair <= max_s)
    act_i, act_j, act_d = iu[active], ju[active], d_pair[active]

    S = len(s_bins)
    T = len(t_bins)

    # Disjoint spatial rings: first bin inclusive on both ends [0, hi], subsequent (lo, hi]
    s_masks = []
    for idx_s, (lo, hi) in enumerate(s_bins):
        if idx_s == 0:
            s_masks.append((act_d >= lo) & (act_d <= hi))
        else:
            s_masks.append((act_d > lo) & (act_d <= hi))
    s_mat = np.array(s_masks, dtype=np.float32)

    def t_ring_masks(t_vals: np.ndarray) -> list[np.ndarray]:
        out = []
        for idx_t, (lo, hi) in enumerate(t_bins):
            if idx_t == 0:
                out.append((t_vals >= lo) & (t_vals <= hi))
            else:
                out.append((t_vals > lo) & (t_vals <= hi))
        return out

    obs_t = t_mat[act_i, act_j]
    t_obs_mat = np.array(t_ring_masks(obs_t), dtype=np.float32)
    obs_counts = (s_mat @ t_obs_mat.T).astype(np.int64)

    strata = build_strata_indices(rows, stratified=stratified)
    rng = np.random.default_rng(seed)
    sim_counts = np.zeros((n_perm, S, T), dtype=np.int32)
    chunk = 1000
    for start in range(0, n_perm, chunk):
        end = min(n_perm, start + chunk)
        csize = end - start
        perm = np.tile(np.arange(n, dtype=np.int32), (csize, 1))
        for grp in strata:
            perm[:, grp] = rng.permuted(perm[:, grp], axis=1)
        if len(act_i) > 0:
            sim_t = t_mat[perm[:, act_i], perm[:, act_j]]
            for ti, (lo, hi) in enumerate(t_bins):
                hit = ((sim_t >= lo) & (sim_t <= hi)) if ti == 0 else ((sim_t > lo) & (sim_t <= hi))
                sim_counts[start:end, :, ti] = np.rint(hit.astype(np.float32) @ s_mat.T).astype(np.int32)

    exp_mean = sim_counts.mean(axis=0)
    exp_sd = sim_counts.std(axis=0, ddof=1)
    p_raw = (1.0 + np.sum(sim_counts >= obs_counts[None, :, :], axis=0)) / (n_perm + 1.0)
    q_fdr = bh_fdr(p_raw)
    p_holm = holm_bonferroni(p_raw)

    rings = []
    for si, (slo, shi) in enumerate(s_bins):
        for ti, (tlo, thi) in enumerate(t_bins):
            o = int(obs_counts[si, ti])
            e = float(exp_mean[si, ti])
            oe = (o / e) if e > 1e-9 else (1.0 if o == 0 else None)
            rings.append({
                "s_ring": f"{slo}–{shi} km",
                "t_ring": f"{tlo}–{thi} d",
                "observed": o,
                "expected": round(e, 3),
                "sd_null": round(float(exp_sd[si, ti]), 3),
                "excess_ratio": round(oe, 4) if oe is not None else None,
                "p_raw": round(float(p_raw[si, ti]), 6),
                "q_bh_fdr": round(float(q_fdr[si, ti]), 6),
                "p_holm": round(float(p_holm[si, ti]), 6),
            })

    return {
        "n_records": n,
        "gap_mode": gap_mode,
        "null_model": "stratified_county_year" if stratified else "pooled_all",
        "spatial_rings": [f"{a}–{b} km" for a, b in s_bins],
        "temporal_rings": [f"{a}–{b} d" for a, b in t_bins],
        "n_rings_p_raw_lt_05": int(np.sum(p_raw < 0.05)),
        "n_rings_q_fdr_lt_05": int(np.sum(q_fdr < 0.05)),
        "rings": rings,
    }


def mantel_test(
    mat_x: np.ndarray,
    mat_y: np.ndarray,
    mat_z: np.ndarray | None = None,
    strata: list[np.ndarray] | None = None,
    n_perm: int = 10000,
    seed: int = SEED + 100,
) -> dict[str, Any]:
    """
    Mantel and Partial Mantel test (Pearson r & Spearman rho) via matrix row/column permutation.
    If strata is supplied, permutes only within strata (e.g., within county).
    """
    n = mat_x.shape[0]
    iu, ju = np.triu_indices(n, 1)

    def vec_stats(x: np.ndarray, y: np.ndarray, z: np.ndarray | None) -> tuple[float, float]:
        if z is not None:
            # Partial correlation controlling for z via OLS residualization
            z_c = z - z.mean()
            denom = float(np.dot(z_c, z_c))
            if denom > 1e-12:
                rx = x - (np.dot(x - x.mean(), z_c) / denom) * z_c
                ry = y - (np.dot(y - y.mean(), z_c) / denom) * z_c
            else:
                rx, ry = x, y
            r_p = float(np.corrcoef(rx, ry)[0, 1])
            # Rank partial correlation
            xr, yr, zr = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)
            zrc = zr - zr.mean()
            dz = float(np.dot(zrc, zrc))
            rxr = xr - (np.dot(xr - xr.mean(), zrc) / dz) * zrc if dz > 1e-12 else xr
            ryr = yr - (np.dot(yr - yr.mean(), zrc) / dz) * zrc if dz > 1e-12 else yr
            r_s = float(np.corrcoef(rxr, ryr)[0, 1])
            return r_p, r_s
        r_p = float(np.corrcoef(x, y)[0, 1])
        r_s = float(stats.spearmanr(x, y).statistic)
        return r_p, r_s

    x_obs = mat_x[iu, ju]
    y_obs = mat_y[iu, ju]
    z_obs = mat_z[iu, ju] if mat_z is not None else None
    r_obs, rho_obs = vec_stats(x_obs, y_obs, z_obs)

    # Precompute residuals of y and z (or standardized y) for fast permutation of mat_x
    if z_obs is not None:
        z_c = z_obs - z_obs.mean()
        denom_z = float(np.dot(z_c, z_c))
        y_res = y_obs - y_obs.mean() - (np.dot(y_obs - y_obs.mean(), z_c) / denom_z) * z_c
        y_res_norm = y_res / (np.linalg.norm(y_res) + 1e-15)
        zr = stats.rankdata(z_obs)
        zrc = zr - zr.mean()
        dzr = float(np.dot(zrc, zrc))
        yr = stats.rankdata(y_obs)
        yr_res = yr - yr.mean() - (np.dot(yr - yr.mean(), zrc) / dzr) * zrc
        yr_res_norm = yr_res / (np.linalg.norm(yr_res) + 1e-15)
    else:
        y_res = y_obs - y_obs.mean()
        y_res_norm = y_res / (np.linalg.norm(y_res) + 1e-15)
        yr = stats.rankdata(y_obs)
        yr_res = yr - yr.mean()
        yr_res_norm = yr_res / (np.linalg.norm(yr_res) + 1e-15)

    rng = np.random.default_rng(seed)
    ge_r = 0
    ge_abs_r = 0
    ge_rho = 0
    ge_abs_rho = 0
    rank_mat_x = np.zeros_like(mat_x)
    rx_u = stats.rankdata(x_obs)
    rank_mat_x[iu, ju] = rx_u
    rank_mat_x[ju, iu] = rx_u

    perm_base = np.arange(n, dtype=np.int32)
    for _ in range(n_perm):
        p = perm_base.copy()
        if strata is None:
            rng.shuffle(p)
        else:
            for grp in strata:
                p[grp] = rng.permutation(p[grp])
        xp = mat_x[p[iu], p[ju]]
        xpc = xp - xp.mean()
        if z_obs is not None:
            xpc = xpc - (np.dot(xpc, z_c) / denom_z) * z_c
        rp = float(np.dot(xpc, y_res_norm) / (np.linalg.norm(xpc) + 1e-15))
        if rp >= r_obs - 1e-12:
            ge_r += 1
        if abs(rp) >= abs(r_obs) - 1e-12:
            ge_abs_r += 1

        # Exact rank permutation on upper triangle
        xrp = rank_mat_x[p[iu], p[ju]]
        xrpc = xrp - xrp.mean()
        if z_obs is not None:
            xrpc = xrpc - (np.dot(xrpc, zrc) / dzr) * zrc
        rhop = float(np.dot(xrpc, yr_res_norm) / (np.linalg.norm(xrpc) + 1e-15))
        if rhop >= rho_obs - 1e-12:
            ge_rho += 1
        if abs(rhop) >= abs(rho_obs) - 1e-12:
            ge_abs_rho += 1

    return {
        "pearson_r": round(r_obs, 4),
        "p_pearson_upper": round((1 + ge_r) / (n_perm + 1), 6),
        "p_pearson_two_sided": round((1 + ge_abs_r) / (n_perm + 1), 6),
        "spearman_rho": round(rho_obs, 4),
        "p_spearman_upper": round((1 + ge_rho) / (n_perm + 1), 6),
        "p_spearman_two_sided": round((1 + ge_abs_rho) / (n_perm + 1), 6),
        "n_perm": n_perm,
    }


def diggle_spacetime_k_function(
    rows: list[dict[str, Any]],
    s_grid: list[float],
    t_grid: list[float],
    gap_mode: str = "max",
    stratified: bool = True,
    n_perm: int = 1000,
    seed: int = SEED + 200,
) -> dict[str, Any]:
    """
    Diggle et al. (1995) Space-Time K-function & D_0(s,t) = K_ST(s,t)/(K_S(s)*K_T(t)) - 1
    with 1,000-permutation 95% pointwise & global simultaneous simulation envelopes.
    Note: Working with normalized pair probabilities P_ST(s,t), P_S(s), P_T(t) is
    mathematically identical to Diggle's D_0(s,t) and invariant to study-area scaling.
    """
    n = len(rows)
    d_km, t_min, t_mid, t_max = pairwise_spacetime_matrices(rows)
    t_mat = {"min": t_min, "mid": t_mid, "max": t_max}[gap_mode]
    iu, ju = np.triu_indices(n, 1)
    M = len(iu)
    d_pair = d_km[iu, ju]
    t_pair = t_mat[iu, ju]

    S = len(s_grid)
    T = len(t_grid)
    s_masks = np.array([(d_pair <= s) for s in s_grid], dtype=np.float32)  # (S, M)
    t_masks_obs = np.array([(t_pair <= t) for t in t_grid], dtype=np.float32)  # (T, M)

    p_s = s_masks.mean(axis=1)        # (S,)
    p_t = t_masks_obs.mean(axis=1)    # (T,)
    p_st_obs = (s_masks @ t_masks_obs.T) / M  # (S, T)
    denom = np.outer(p_s, p_t)
    d_obs = p_st_obs - denom
    d0_obs = np.where(denom > 1e-12, p_st_obs / np.where(denom > 1e-12, denom, 1.0) - 1.0, 0.0)

    strata = build_strata_indices(rows, stratified=stratified)
    rng = np.random.default_rng(seed)
    d_sim = np.zeros((n_perm, S, T), dtype=np.float64)
    d0_sim = np.zeros((n_perm, S, T), dtype=np.float64)

    for b_idx in range(n_perm):
        perm = np.arange(n, dtype=np.int32)
        for grp in strata:
            perm[grp] = rng.permutation(perm[grp])
        tp = t_mat[perm[iu], perm[ju]]
        tm = np.array([(tp <= t) for t in t_grid], dtype=np.float32)
        p_st_b = (s_masks @ tm.T) / M
        d_sim[b_idx] = p_st_b - denom
        d0_sim[b_idx] = np.where(denom > 1e-12, p_st_b / np.where(denom > 1e-12, denom, 1.0) - 1.0, 0.0)

    # Diggle global omnibus statistic: sum of standardized D(s, t) across grid
    mean_d_sim = d_sim.mean(axis=0)
    sd_d_sim = d_sim.std(axis=0, ddof=1)
    valid = sd_d_sim > 1e-12
    z_obs_grid = np.where(valid, (d_obs - mean_d_sim) / np.where(valid, sd_d_sim, 1.0), 0.0)
    z_sim_grid = np.where(valid[None, :, :], (d_sim - mean_d_sim[None, :, :]) / np.where(valid[None, :, :], sd_d_sim[None, :, :], 1.0), 0.0)

    sum_z_obs = float(np.sum(z_obs_grid))
    sum_z_sim = np.sum(z_sim_grid, axis=(1, 2))
    p_sum_z = float((1 + np.sum(sum_z_sim >= sum_z_obs - 1e-12)) / (n_perm + 1))

    max_z_obs = float(np.max(z_obs_grid))
    max_z_sim = np.max(z_sim_grid, axis=(1, 2))
    p_max_z = float((1 + np.sum(max_z_sim >= max_z_obs - 1e-12)) / (n_perm + 1))

    # Global simultaneous 95% envelope scaling factor on z
    q95_max_abs_z = float(np.percentile(np.max(np.abs(z_sim_grid), axis=(1, 2)), 95))

    curves = {}
    for ti, t_val in enumerate(t_grid):
        curves[str(t_val)] = {
            "s_km": s_grid,
            "D0_obs": [round(float(x), 4) for x in d0_obs[:, ti]],
            "D0_null_mean": [round(float(x), 4) for x in d0_sim[:, :, ti].mean(axis=0)],
            "D0_env_lo95": [round(float(x), 4) for x in np.percentile(d0_sim[:, :, ti], 2.5, axis=0)],
            "D0_env_hi95": [round(float(x), 4) for x in np.percentile(d0_sim[:, :, ti], 97.5, axis=0)],
            "D_obs": [round(float(x), 6) for x in d_obs[:, ti]],
            "D_null_mean": [round(float(x), 6) for x in mean_d_sim[:, ti]],
            "D_env_lo95": [round(float(x), 6) for x in np.percentile(d_sim[:, :, ti], 2.5, axis=0)],
            "D_env_hi95": [round(float(x), 6) for x in np.percentile(d_sim[:, :, ti], 97.5, axis=0)],
            "p_pointwise": [round(float((1 + np.sum(d0_sim[:, si, ti] >= d0_obs[si, ti] - 1e-12)) / (n_perm + 1)), 4) for si in range(S)],
        }

    return {
        "n_records": n,
        "gap_mode": gap_mode,
        "null_model": "stratified_county_year" if stratified else "pooled_all",
        "n_perm": n_perm,
        "s_grid_km": s_grid,
        "t_grid_days": t_grid,
        "global_sum_z": {"stat": round(sum_z_obs, 3), "p_value": round(p_sum_z, 6)},
        "global_max_z": {"stat": round(max_z_obs, 3), "p_value": round(p_max_z, 6), "sim_q95_abs_z": round(q95_max_abs_z, 3)},
        "curves_by_t": curves,
    }


def run_pillar2_spacetime(data: dict[str, Any]) -> dict[str, Any]:
    primary = data["primary"]
    broad = data["broad"]
    one_src = data["one_per_source"]
    prim_watch = [r for r in primary if "watch" in r["tags"]]
    prim_safe = [r for r in primary if "safe" in r["tags"]]

    s_cutoffs = [5, 10, 15, 20, 30, 50, 75]
    t_cutoffs = [7, 14, 30, 60, 90, 180]

    # Strict-screen pair filter (same site != Unclear AND shared feature-role)
    def make_strict_mask(rows: list[dict[str, Any]]) -> np.ndarray:
        iu, ju = np.triu_indices(len(rows), 1)
        return np.array([
            (rows[i]["site"] == rows[j]["site"] != "Unclear")
            and bool(set(rows[i]["features"].keys()) & set(rows[j]["features"].keys()))
            and any(" / " in t for t in (set(rows[i]["traits"]) & set(rows[j]["traits"])))
            for i, j in zip(iu, ju)
        ], dtype=bool)

    strict_mask_prim = make_strict_mask(primary)

    # --- 2A. Multi-Scale Knox Matrix Suite ---
    knox_results: dict[str, Any] = {}

    # Primary All: all 3 gap modes x both nulls
    for gap_mode in ["min", "mid", "max"]:
        for strat in [True, False]:
            key = f"primary_all_{gap_mode}_{'strat' if strat else 'pooled'}"
            knox_results[key] = knox_matrix_test(primary, s_cutoffs, t_cutoffs, gap_mode=gap_mode, stratified=strat, n_perm=10000, seed=SEED + len(knox_results))

    # Strict role+site: all 3 gap modes x both nulls
    for gap_mode in ["min", "mid", "max"]:
        for strat in [True, False]:
            key = f"primary_strict_{gap_mode}_{'strat' if strat else 'pooled'}"
            knox_results[key] = knox_matrix_test(primary, s_cutoffs, t_cutoffs, gap_mode=gap_mode, stratified=strat, pair_filter_mask=strict_mask_prim, n_perm=10000, seed=SEED + 20 + len(knox_results))

    # Watch-only, Safe-only, One-per-source, Broad-all: max & mid x both nulls
    for name, subset in [("primary_watch", prim_watch), ("primary_safe", prim_safe), ("primary_one_per_source", one_src), ("broad_all", broad)]:
        for gap_mode in ["max", "mid"]:
            for strat in [True, False]:
                key = f"{name}_{gap_mode}_{'strat' if strat else 'pooled'}"
                knox_results[key] = knox_matrix_test(subset, s_cutoffs, t_cutoffs, gap_mode=gap_mode, stratified=strat, n_perm=10000, seed=SEED + 50 + len(knox_results))

    # --- 2B. Mantel & Partial Mantel Tests ---
    def run_mantel_suite(rows: list[dict[str, Any]], label: str) -> dict[str, Any]:
        n = len(rows)
        d_km, _, t_mid, t_max = pairwise_spacetime_matrices(rows)
        # Feature dissimilarity: 1 - Jaccard on traits
        d_feat = np.zeros((n, n), dtype=float)
        # IDF-weighted dissimilarity
        trait_freq = collections.Counter(t for r in rows for t in r["traits"])
        idf = {t: math.log((n + 1.0) / (c + 1.0)) for t, c in trait_freq.items()}
        d_feat_idf = np.zeros((n, n), dtype=float)
        same_county_dissim = np.zeros((n, n), dtype=float)
        for i in range(n):
            ti = set(rows[i]["traits"])
            for j in range(i + 1, n):
                tj = set(rows[j]["traits"])
                inter = ti & tj
                union = ti | tj
                jac = len(inter) / len(union) if union else 0.0
                d_feat[i, j] = d_feat[j, i] = 1.0 - jac
                w_inter = sum(idf[t] for t in inter)
                w_union = sum(idf[t] for t in union)
                d_feat_idf[i, j] = d_feat_idf[j, i] = 1.0 - (w_inter / w_union if w_union > 0 else 0.0)
                sc = 0.0 if rows[i]["county"] == rows[j]["county"] else 1.0
                same_county_dissim[i, j] = same_county_dissim[j, i] = sc

        # Within-county permutation strata
        c_strata_dict: dict[str, list[int]] = collections.defaultdict(list)
        for i, r in enumerate(rows):
            c_strata_dict[r["county"]].append(i)
        county_strata = [np.array(v, dtype=np.int32) for v in c_strata_dict.values() if len(v) > 1]

        log_s = np.log1p(d_km)
        log_t = np.log1p(t_max)

        return {
            "cohort": label,
            "n": n,
            "full_unstratified": {
                "space_vs_time_max": mantel_test(d_km, t_max, n_perm=10000, seed=SEED + 101),
                "space_vs_time_mid": mantel_test(d_km, t_mid, n_perm=10000, seed=SEED + 102),
                "log_space_vs_log_time": mantel_test(log_s, log_t, n_perm=10000, seed=SEED + 103),
                "space_vs_feature_jaccard": mantel_test(d_km, d_feat, n_perm=10000, seed=SEED + 104),
                "space_vs_feature_idf": mantel_test(d_km, d_feat_idf, n_perm=10000, seed=SEED + 105),
                "time_vs_feature_jaccard": mantel_test(t_max, d_feat, n_perm=10000, seed=SEED + 106),
                "partial_space_time_given_feature": mantel_test(d_km, t_max, mat_z=d_feat, n_perm=10000, seed=SEED + 107),
                "partial_log_space_time_given_feature": mantel_test(log_s, log_t, mat_z=d_feat, n_perm=10000, seed=SEED + 108),
                "partial_space_feature_given_time": mantel_test(d_km, d_feat, mat_z=t_max, n_perm=10000, seed=SEED + 109),
                "partial_time_feature_given_space": mantel_test(t_max, d_feat, mat_z=d_km, n_perm=10000, seed=SEED + 110),
                "partial_space_time_given_county": mantel_test(d_km, t_max, mat_z=same_county_dissim, n_perm=10000, seed=SEED + 111),
            },
            "within_county_stratified": {
                "space_vs_time_max": mantel_test(d_km, t_max, strata=county_strata, n_perm=10000, seed=SEED + 112),
                "log_space_vs_log_time": mantel_test(log_s, log_t, strata=county_strata, n_perm=10000, seed=SEED + 113),
                "space_vs_feature_jaccard": mantel_test(d_km, d_feat, strata=county_strata, n_perm=10000, seed=SEED + 114),
                "time_vs_feature_jaccard": mantel_test(t_max, d_feat, strata=county_strata, n_perm=10000, seed=SEED + 115),
                "partial_space_time_given_feature": mantel_test(d_km, t_max, mat_z=d_feat, strata=county_strata, n_perm=10000, seed=SEED + 116),
            },
        }

    mantel_results = {
        "primary": run_mantel_suite(primary, "Primary (79)"),
        "one_per_source": run_mantel_suite(one_src, "Primary One-Per-Source"),
        "broad": run_mantel_suite(broad, "Broad (99)"),
    }

    # --- 2C. Space-Time Ripley's K / Diggle D-Function ---
    diggle_s = [5, 10, 15, 20, 25, 30, 40, 50, 60, 75]
    diggle_t = [14, 30, 60, 90]
    diggle_results = {
        "primary_stratified": diggle_spacetime_k_function(primary, diggle_s, diggle_t, gap_mode="max", stratified=True, n_perm=1000, seed=SEED + 201),
        "primary_pooled": diggle_spacetime_k_function(primary, diggle_s, diggle_t, gap_mode="max", stratified=False, n_perm=1000, seed=SEED + 202),
        "one_per_source_stratified": diggle_spacetime_k_function(one_src, diggle_s, diggle_t, gap_mode="max", stratified=True, n_perm=1000, seed=SEED + 203),
        "broad_stratified": diggle_spacetime_k_function(broad, diggle_s, diggle_t, gap_mode="max", stratified=True, n_perm=1000, seed=SEED + 204),
    }

    # --- 2D. Near-Repeat Victimization Decay Table (Ratcliffe/Townsley style) ---
    s_rings = [(0, 5), (5, 15), (15, 30), (30, 50)]
    t_rings = [(0, 14), (15, 30), (31, 60), (61, 90), (91, 180)]
    s_rings_split0 = [(0, 0), (0, 5), (5, 15), (15, 30), (30, 50)]
    near_repeat = {
        "primary_all_max_strat": near_repeat_decay_table(primary, s_rings, t_rings, gap_mode="max", stratified=True, n_perm=10000, seed=SEED + 301),
        "primary_all_max_pooled": near_repeat_decay_table(primary, s_rings, t_rings, gap_mode="max", stratified=False, n_perm=10000, seed=SEED + 302),
        "primary_all_mid_strat": near_repeat_decay_table(primary, s_rings, t_rings, gap_mode="mid", stratified=True, n_perm=10000, seed=SEED + 303),
        "primary_one_per_source_max_strat": near_repeat_decay_table(one_src, s_rings, t_rings, gap_mode="max", stratified=True, n_perm=10000, seed=SEED + 304),
        "primary_strict_max_strat": near_repeat_decay_table(primary, s_rings, t_rings, gap_mode="max", stratified=True, pair_filter_mask=strict_mask_prim, n_perm=10000, seed=SEED + 305),
        "primary_all_same_town_split_max_strat": near_repeat_decay_table(primary, s_rings_split0, t_rings, gap_mode="max", stratified=True, n_perm=10000, seed=SEED + 306),
    }

    return {
        "knox_matrices": knox_results,
        "mantel_tests": mantel_results,
        "diggle_k_function": diggle_results,
        "near_repeat_decay": near_repeat,
    }


# =============================================================================
# PILLAR 3: CIRCADIAN, ASTRONOMICAL DARKNESS & SEASONALITY FORENSICS
# =============================================================================

def parse_clock_strict(r: dict[str, Any]) -> tuple[int, int] | None:
    """
    Exact clock interval extractor matching stalbridge/poole.py:
    returns (start_minute_0_1439, duration_minutes) or None.
    Strictly excludes phone calls, report times, witness requests, and vague text.
    """
    if r["id"] in CLOCK_EXCLUDE_IDS:
        return None
    t = r.get("time", "")
    cells = [int(a) * 60 + int(b) for a, b in re.findall(r"(\d\d):(\d\d)", t)]
    if not cells:
        return None
    start = cells[0]
    if len(cells) == 1 or r["id"] == "DOR-H08":
        return start, 0
    assert len(cells) == 2, (r["id"], t)
    days = (r["end_date"] - r["start_date"]).days
    length = days * 1440 + cells[1] - start
    if length < 0:
        # Defensive guard for any unusual wrap
        length += 1440
    return start, length


def interval_overlap_minutes(start_min: float, dur_min: float, reg_start: float, reg_end: float) -> float:
    """
    Exact overlap in minutes between clock interval [start_min, start_min + dur_min]
    and a daily periodic regime [reg_start, reg_end] (may wrap past 1440 if reg_end > 1440).
    For point estimates (dur_min == 0), returns 1.0 if inside regime else 0.0.
    """
    s0 = start_min % 1440.0
    if dur_min == 0:
        for shift in (-1440.0, 0.0, 1440.0):
            if reg_start + shift <= s0 <= reg_end + shift:
                return 1.0
        return 0.0
    e0 = s0 + dur_min
    total = 0.0
    for shift in (-1440.0, 0.0, 1440.0, 2880.0):
        lo = max(s0, reg_start + shift)
        hi = min(e0, reg_end + shift)
        if hi > lo:
            total += hi - lo
    return total


def analyze_circadian_cohort(rows: list[dict[str, Any]], label: str, n_mc: int = 10000, seed: int = SEED + 400) -> dict[str, Any]:
    """Full astronomical darkness, 3-regime, sunset-relative & circular analysis for a cohort."""
    eligible = []
    qualitative = collections.Counter()
    excluded_clock = []
    full_day_or_more = []

    for r in rows:
        parsed = parse_clock_strict(r)
        if parsed is None:
            t_low = (r.get("time") or "").lower()
            if r["id"] in CLOCK_EXCLUDE_IDS:
                excluded_clock.append(r["id"])
            elif any(k in t_low for k in ["evening", "overnight", "early hours", "slept", "night"]):
                qualitative["dark_qualitative"] += 1
            elif any(k in t_low for k in ["noon", "midday", "afternoon", "morning"]):
                qualitative["day_qualitative"] += 1
            else:
                qualitative["no_time"] += 1
            continue
        s, w = parsed
        if w >= 1440:
            full_day_or_more.append({"id": r["id"], "duration_min": w})
            continue
        # Solar times on incident start date (at exact lat/lon)
        sol = noaa_solar_times_local(r["start_date"], r["lat"], r["lon"])
        # Define exact 24h partition regimes (using continuous extended intervals where needed):
        # 1. Astronomical Dark: [sunset, sunrise + 1440] vs Daylight: [sunrise, sunset]
        # 2. Civil Dark: [civil_dusk, civil_dawn + 1440] vs Civil Light: [civil_dawn, civil_dusk]
        # 3. 3-Regime Civil Partition (exact sum = 1440 min):
        #    - Post-Dusk Evening: [civil_dusk, 23:00 (1380)]
        #    - Late Night: [23:00 (1380), civil_dawn + 1440]
        #    - Civil Daylight: [civil_dawn, civil_dusk]
        # 4. Fixed-Clock 3-Regime (Brief spec: Dusk->23:00, 23:00->06:00, 06:00->Dusk)
        #    (Note: in May-Jul civil_dawn < 06:00, so 06:00->dusk is slightly shorter than civil light)
        sunset = sol["sunset"]
        sunrise = sol["sunrise"]
        dusk = sol["civil_dusk"]
        dawn = sol["civil_dawn"]

        def regime_frac(rs: float, re_: float) -> float:
            if w == 0:
                return interval_overlap_minutes(s, 0, rs, re_)
            return interval_overlap_minutes(s, w, rs, re_) / w

        rec = {
            "id": r["id"],
            "date": r["start"],
            "start_min": s,
            "dur_min": w,
            "mid_min": (s + 0.5 * w) % 1440.0,
            "sunset": sunset,
            "sunrise": sunrise,
            "civil_dusk": dusk,
            "civil_dawn": dawn,
            # Date-specific baseline exposure probabilities (exact fraction of 24h)
            "base_astro_dark": (sunrise + 1440.0 - sunset) / 1440.0,
            "base_civil_dark": (dawn + 1440.0 - dusk) / 1440.0,
            "base_post_dusk_eve": max(0.0, 1380.0 - dusk) / 1440.0,
            "base_late_night_dawn": (dawn + 1440.0 - 1380.0) / 1440.0,
            "base_civil_light": (dusk - dawn) / 1440.0,
            "base_late_23_06": 420.0 / 1440.0,  # 7h = 23:00-06:00
            "base_day_06_dusk": (dusk - 360.0) / 1440.0,
            # Exact fractional overlap of this incident's window with each regime
            "frac_astro_dark": regime_frac(sunset, sunrise + 1440.0),
            "frac_civil_dark": regime_frac(dusk, dawn + 1440.0),
            "frac_post_dusk_eve": regime_frac(dusk, 1380.0),
            "frac_late_night_dawn": regime_frac(1380.0, dawn + 1440.0),
            "frac_civil_light": regime_frac(dawn, dusk),
            "frac_late_23_06": regime_frac(1380.0, 1800.0),  # 23:00 to 06:00 next day
            "frac_day_06_dusk": regime_frac(360.0, dusk),
        }
        eligible.append(rec)

    n = len(eligible)
    if n == 0:
        return {"label": label, "n_total": len(rows), "n_clock_eligible": 0}

    # Exact compatibility bounds (Strictly Inside / Partial / Strictly Outside)
    def regime_bounds(frac_key: str, base_key: str) -> dict[str, Any]:
        fracs = np.array([e[frac_key] for e in eligible])
        bases = np.array([e[base_key] for e in eligible])
        strict_in = int(np.sum(fracs >= 1.0 - 1e-9))
        partial = int(np.sum((fracs > 1e-9) & (fracs < 1.0 - 1e-9)))
        strict_out = int(np.sum(fracs <= 1e-9))
        exp_cnt = float(np.sum(bases))
        frac_sum = float(np.sum(fracs))
        return {
            "strictly_inside": strict_in,
            "partial_overlap": partial,
            "strictly_outside": strict_out,
            "compatible_upper": strict_in + partial,
            "expected_count_date_adjusted": round(exp_cnt, 2),
            "expected_pct_date_adjusted": round(100.0 * exp_cnt / n, 2),
            "fractional_allocated_count": round(frac_sum, 2),
            "fractional_allocated_pct": round(100.0 * frac_sum / n, 2),
            "rate_ratio_fractional": round(frac_sum / exp_cnt, 3) if exp_cnt > 0 else None,
        }

    # Monte Carlo 10,000 draws within each incident's clock interval
    rng = np.random.default_rng(seed)
    starts = np.array([e["start_min"] for e in eligible], dtype=float)
    durs = np.array([e["dur_min"] for e in eligible], dtype=float)
    sunsets = np.array([e["sunset"] for e in eligible], dtype=float)
    sunrises = np.array([e["sunrise"] for e in eligible], dtype=float)
    dusks = np.array([e["civil_dusk"] for e in eligible], dtype=float)
    dawns = np.array([e["civil_dawn"] for e in eligible], dtype=float)

    # Sample t_draw in [start, start + dur] then mod 1440
    draws_raw = starts[None, :] + rng.uniform(0.0, 1.0, size=(n_mc, n)) * durs[None, :]
    draws = np.mod(draws_raw, 1440.0)

    # Regime indicator matrices (n_mc, n)
    in_astro_dark = (draws >= sunsets[None, :]) | (draws <= sunrises[None, :])
    in_civil_dark = (draws >= dusks[None, :]) | (draws <= dawns[None, :])
    in_post_dusk_eve = (draws >= dusks[None, :]) & (draws < 1380.0)
    in_late_dawn = (draws >= 1380.0) | (draws <= dawns[None, :])
    in_civil_light = (draws > dawns[None, :]) & (draws < dusks[None, :])
    in_late_23_06 = (draws >= 1380.0) | (draws < 360.0)
    in_day_06_dusk = (draws >= 360.0) & (draws < dusks[None, :])

    # Poisson-Binomial null simulation for exact date-specific baseline p-value
    def mc_regime_test(ind_mat: np.ndarray, base_key: str) -> dict[str, Any]:
        obs_k = ind_mat.sum(axis=1)  # (n_mc,)
        bases = np.array([e[base_key] for e in eligible], dtype=float)
        # Simulate null counts from exact Poisson-Binomial(bases)
        null_k = (rng.uniform(0.0, 1.0, size=(n_mc, n)) < bases[None, :]).sum(axis=1)
        exp_k = float(np.sum(bases))
        # Exact upper-tail p-value for each MC realization via null empirical CDF
        null_sorted = np.sort(null_k)
        # For each obs_k[m], fraction of null >= obs_k[m]
        idx_ge = np.searchsorted(null_sorted, obs_k, side="left")
        p_upper_draws = (1.0 + (n_mc - idx_ge)) / (n_mc + 1.0)
        # Also exact p-value at median realized integer count & mean posterior predictive p
        med_k = float(np.median(obs_k))
        mean_k = float(np.mean(obs_k))
        p_at_med = float((1 + np.sum(null_k >= int(round(med_k)))) / (n_mc + 1))
        # Two-sided p-value around expected count
        p_two_med = float((1 + np.sum(np.abs(null_k - exp_k) >= abs(round(med_k) - exp_k) - 1e-9)) / (n_mc + 1))
        return {
            "mc_mean_count": round(mean_k, 2),
            "mc_median_count": round(med_k, 1),
            "mc_ci95_count": [int(np.percentile(obs_k, 2.5)), int(np.percentile(obs_k, 97.5))],
            "mc_mean_pct": round(100.0 * mean_k / n, 2),
            "mc_ci95_pct": [round(100.0 * float(np.percentile(obs_k, 2.5)) / n, 1), round(100.0 * float(np.percentile(obs_k, 97.5)) / n, 1)],
            "expected_count_date_adjusted": round(exp_k, 2),
            "expected_pct_date_adjusted": round(100.0 * exp_k / n, 2),
            "rate_ratio_mean": round(mean_k / exp_k, 3) if exp_k > 0 else None,
            "rate_ratio_ci95": [round(float(np.percentile(obs_k, 2.5)) / exp_k, 3), round(float(np.percentile(obs_k, 97.5)) / exp_k, 3)] if exp_k > 0 else None,
            "p_upper_at_median_draw": round(p_at_med, 6),
            "p_two_sided_at_median_draw": round(p_two_med, 6),
            "p_upper_mc_mean": round(float(np.mean(p_upper_draws)), 6),
            "p_upper_mc_ci95": [round(float(np.percentile(p_upper_draws, 2.5)), 6), round(float(np.percentile(p_upper_draws, 97.5)), 6)],
        }

    # Hourly bin density (0..23) averaged over 10,000 MC interval draws + 95% CI
    hour_bins = np.floor(draws / 60.0).astype(int) % 24
    hourly_counts = np.zeros((n_mc, 24), dtype=int)
    for h in range(24):
        hourly_counts[:, h] = np.sum(hour_bins == h, axis=1)

    # Sunset-relative hours [-12, +12) averaged over MC draws
    rel_sunset_hr = ((draws - sunsets[None, :] + 720.0) % 1440.0 - 720.0) / 60.0  # [-12, 12)
    rel_bins = np.arange(-12, 13, 1)
    rel_hist_mc = np.array([np.histogram(rel_sunset_hr[m], bins=rel_bins)[0] for m in range(min(2000, n_mc))])

    # Circular statistics on short windows (<= 4h), sharp windows (<= 1h), and all eligible midpoints + MC draws
    short_4h = [e for e in eligible if e["dur_min"] <= 240]
    sharp_1h = [e for e in eligible if e["dur_min"] <= 60]

    def circ_suite(sub: list[dict[str, Any]], mode: str = "clock") -> dict[str, Any]:
        if len(sub) < 3:
            return {"n": len(sub), "note": "too_few_records"}
        if mode == "clock":
            ang = np.array([2.0 * math.pi * e["mid_min"] / 1440.0 for e in sub])
        else:
            # Relative to local sunset (0 rad = sunset)
            ang = np.array([2.0 * math.pi * ((e["mid_min"] - e["sunset"]) % 1440.0) / 1440.0 for e in sub])
        ray = rayleigh_test(ang)
        ray_bimodal = rayleigh_test(2.0 * ang)
        rao = rao_spacing_test(ang, n_sim=10000, seed=seed + 11)
        kui = kuiper_test(ang, n_sim=10000, seed=seed + 12)
        if mode == "clock":
            mean_min = (ray["mean_angle_rad"] / (2.0 * math.pi)) * 1440.0
            ray["circular_mean_hhmm"] = fmt_hhmm(mean_min)
        else:
            mean_hr = ((ray["mean_angle_rad"] / (2.0 * math.pi)) * 24.0 + 12.0) % 24.0 - 12.0
            ray["circular_mean_hours_after_sunset"] = round(mean_hr, 2)
        return {"n": len(sub), "rayleigh": ray, "bimodal_2theta_rayleigh": ray_bimodal, "rao_spacing": rao, "kuiper": kui}

    # MC Rayleigh across all eligible (accounting for interval width!)
    mc_ang = 2.0 * math.pi * draws[:2000] / 1440.0
    mc_c = np.sum(np.cos(mc_ang), axis=1)
    mc_s = np.sum(np.sin(mc_ang), axis=1)
    mc_Rbar = np.hypot(mc_c, mc_s) / n
    mc_Z = n * mc_Rbar ** 2
    mc_p_ray = np.exp(-mc_Z)

    mc_ang_sun = 2.0 * math.pi * ((draws[:2000] - sunsets[None, :]) % 1440.0) / 1440.0
    mc_cs = np.sum(np.cos(mc_ang_sun), axis=1)
    mc_ss = np.sum(np.sin(mc_ang_sun), axis=1)
    mc_Rbar_sun = np.hypot(mc_cs, mc_ss) / n
    mc_Z_sun = n * mc_Rbar_sun ** 2
    mc_p_ray_sun = np.exp(-mc_Z_sun)

    # Exact 3-regime multinomial chi-square on short_4h midpoints vs date-adjusted expected shares
    short_obs_3 = [
        sum(1 for e in short_4h if e["civil_dusk"] <= e["mid_min"] < 1380.0),
        sum(1 for e in short_4h if e["mid_min"] >= 1380.0 or e["mid_min"] <= e["civil_dawn"]),
        sum(1 for e in short_4h if e["civil_dawn"] < e["mid_min"] < e["civil_dusk"]),
    ]
    short_exp_3 = [
        sum(e["base_post_dusk_eve"] for e in short_4h),
        sum(e["base_late_night_dawn"] for e in short_4h),
        sum(e["base_civil_light"] for e in short_4h),
    ]
    if len(short_4h) >= 5 and all(x > 0 for x in short_exp_3):
        chi3, p_chi3 = stats.chisquare(short_obs_3, f_exp=short_exp_3)
    else:
        chi3, p_chi3 = 0.0, 1.0

    # Pairwise regime comparison: Post-Dusk Evening (dusk->23:00) vs Late Night (23:00->dawn) vs Daylight
    eve_mc = in_post_dusk_eve.sum(axis=1)
    night_mc = in_late_dawn.sum(axis=1)
    day_mc = in_civil_light.sum(axis=1)
    exp_eve = sum(e["base_post_dusk_eve"] for e in eligible)
    exp_night = sum(e["base_late_night_dawn"] for e in eligible)
    exp_day = sum(e["base_civil_light"] for e in eligible)

    return {
        "label": label,
        "n_total": len(rows),
        "n_clock_eligible_lt24h": n,
        "n_short_le4h": len(short_4h),
        "n_sharp_le1h": len(sharp_1h),
        "n_full_day_or_longer": len(full_day_or_more),
        "n_excluded_non_incident_clock": len(excluded_clock),
        "qualitative_non_numeric_counts": dict(qualitative),
        "regime_bounds": {
            "astro_dark_sunset_to_sunrise": regime_bounds("frac_astro_dark", "base_astro_dark"),
            "civil_dark_dusk_to_dawn": regime_bounds("frac_civil_dark", "base_civil_dark"),
            "post_dusk_evening_dusk_to_23": regime_bounds("frac_post_dusk_eve", "base_post_dusk_eve"),
            "late_night_23_to_dawn": regime_bounds("frac_late_night_dawn", "base_late_night_dawn"),
            "civil_daylight_dawn_to_dusk": regime_bounds("frac_civil_light", "base_civil_light"),
            "late_night_fixed_23_to_06": regime_bounds("frac_late_23_06", "base_late_23_06"),
            "daytime_fixed_06_to_dusk": regime_bounds("frac_day_06_dusk", "base_day_06_dusk"),
        },
        "mc_interval_tests": {
            "n_mc": n_mc,
            "astro_dark_sunset_to_sunrise": mc_regime_test(in_astro_dark, "base_astro_dark"),
            "civil_dark_dusk_to_dawn": mc_regime_test(in_civil_dark, "base_civil_dark"),
            "post_dusk_evening_dusk_to_23": mc_regime_test(in_post_dusk_eve, "base_post_dusk_eve"),
            "late_night_23_to_dawn": mc_regime_test(in_late_dawn, "base_late_night_dawn"),
            "civil_daylight_dawn_to_dusk": mc_regime_test(in_civil_light, "base_civil_light"),
            "late_night_fixed_23_to_06": mc_regime_test(in_late_23_06, "base_late_23_06"),
            "daytime_fixed_06_to_dusk": mc_regime_test(in_day_06_dusk, "base_day_06_dusk"),
        },
        "three_regime_summary": {
            "short_4h_obs_eve_night_day": short_obs_3,
            "short_4h_exp_eve_night_day": [round(x, 2) for x in short_exp_3],
            "short_4h_chisq": round(float(chi3), 3),
            "short_4h_p_value": round(float(p_chi3), 6),
            "mc_rate_ratios_eve_night_day": {
                "post_dusk_eve": round(float(eve_mc.mean()) / exp_eve, 3) if exp_eve > 0 else None,
                "late_night_23_dawn": round(float(night_mc.mean()) / exp_night, 3) if exp_night > 0 else None,
                "civil_daylight": round(float(day_mc.mean()) / exp_day, 3) if exp_day > 0 else None,
            },
            "eve_vs_day_exact_at_mc_mean": exact_rate_ratio(int(round(eve_mc.mean())), exp_eve, int(round(day_mc.mean())), exp_day),
            "eve_vs_night_exact_at_mc_mean": exact_rate_ratio(int(round(eve_mc.mean())), exp_eve, int(round(night_mc.mean())), exp_night),
        },
        "circular_tests": {
            "clock_time_short_le4h": circ_suite(short_4h, "clock"),
            "clock_time_sharp_le1h": circ_suite(sharp_1h, "clock"),
            "clock_time_all_eligible_midpoint": circ_suite(eligible, "clock"),
            "sunset_relative_short_le4h": circ_suite(short_4h, "sunset"),
            "sunset_relative_sharp_le1h": circ_suite(sharp_1h, "sunset"),
            "sunset_relative_all_eligible_midpoint": circ_suite(eligible, "sunset"),
            "mc_all_eligible_clock_rayleigh": {
                "R_bar_mean": round(float(mc_Rbar.mean()), 4),
                "R_bar_ci95": [round(float(np.percentile(mc_Rbar, 2.5)), 4), round(float(np.percentile(mc_Rbar, 97.5)), 4)],
                "p_median": round(float(np.median(mc_p_ray)), 6),
                "p_ci95": [round(float(np.percentile(mc_p_ray, 2.5)), 6), round(float(np.percentile(mc_p_ray, 97.5)), 6)],
            },
            "mc_all_eligible_sunset_rayleigh": {
                "R_bar_mean": round(float(mc_Rbar_sun.mean()), 4),
                "R_bar_ci95": [round(float(np.percentile(mc_Rbar_sun, 2.5)), 4), round(float(np.percentile(mc_Rbar_sun, 97.5)), 4)],
                "p_median": round(float(np.median(mc_p_ray_sun)), 6),
                "p_ci95": [round(float(np.percentile(mc_p_ray_sun, 2.5)), 6), round(float(np.percentile(mc_p_ray_sun, 97.5)), 6)],
            },
        },
        "hourly_mc_profile": {
            "hours": list(range(24)),
            "mean_counts": [round(float(x), 3) for x in hourly_counts.mean(axis=0)],
            "lo95_counts": [int(x) for x in np.percentile(hourly_counts, 2.5, axis=0)],
            "hi95_counts": [int(x) for x in np.percentile(hourly_counts, 97.5, axis=0)],
        },
        "sunset_relative_mc_profile": {
            "bin_edges_hr": [int(x) for x in rel_bins],
            "mean_counts": [round(float(x), 3) for x in rel_hist_mc.mean(axis=0)],
            "lo95_counts": [int(x) for x in np.percentile(rel_hist_mc, 2.5, axis=0)],
            "hi95_counts": [int(x) for x in np.percentile(rel_hist_mc, 97.5, axis=0)],
        },
        "short_4h_records": [
            {
                "id": e["id"],
                "date": e["date"],
                "mid_hhmm": fmt_hhmm(e["mid_min"]),
                "mid_min": round(e["mid_min"], 1),
                "dur_min": e["dur_min"],
                "sunset_hhmm": fmt_hhmm(e["sunset"]),
                "dusk_hhmm": fmt_hhmm(e["civil_dusk"]),
                "rel_sunset_hr": round(((e["mid_min"] - e["sunset"] + 720.0) % 1440.0 - 720.0) / 60.0, 2),
            }
            for e in short_4h
        ],
    }


def analyze_calendar_seasonality(rows: list[dict[str, Any]], label: str, start_date: dt.date, end_date: dt.date, seed: int = SEED + 500) -> dict[str, Any]:
    """Monthly, seasonal, Edwards'/Roger's, circular DOY, Day-of-Week, and Dec 15-31 holiday tests."""
    # Exact calendar exposure days across [start_date, end_date]
    all_days = [start_date + dt.timedelta(days=k) for k in range((end_date - start_date).days + 1)]
    month_exp = collections.Counter(d.month for d in all_days)
    dow_exp = collections.Counter(d.weekday() for d in all_days)  # 0=Mon..6=Sun
    total_days = len(all_days)
    dec15_31_days = sum(1 for d in all_days if d.month == 12 and d.day >= 15)
    dec_all_days = month_exp[12]
    nov_all_days = month_exp[11]
    winter_days = sum(month_exp[m] for m in [10, 11, 12, 1, 2])
    summer_days = sum(month_exp[m] for m in [4, 5, 6, 7, 8])

    sub = [r for r in rows if start_date <= r["start_date"] <= end_date]
    n = len(sub)
    if n == 0:
        return {"label": label, "n": 0}

    # Monthly counts (by start date AND fractional across multi-day windows)
    m_counts = np.array([sum(1 for r in sub if r["start_date"].month == m) for m in range(1, 13)], dtype=float)
    m_frac = np.zeros(12, dtype=float)
    for r in sub:
        span = (r["end_date"] - r["start_date"]).days + 1
        for k in range(span):
            dk = r["start_date"] + dt.timedelta(days=k)
            if start_date <= dk <= end_date:
                m_frac[dk.month - 1] += 1.0 / span

    m_exp_arr = np.array([month_exp[m] for m in range(1, 13)], dtype=float)
    m_exp_counts = n * m_exp_arr / total_days
    chi2_m, p_chi2_m = stats.chisquare(m_counts, f_exp=m_exp_counts)

    # Exact Monte Carlo multinomial p-value (100,000 draws)
    rng = np.random.default_rng(seed)
    p_probs = m_exp_arr / total_days
    sim_m = rng.multinomial(n, p_probs, size=100000)
    sim_chi2 = np.sum((sim_m - m_exp_counts[None, :]) ** 2 / m_exp_counts[None, :], axis=1)
    p_multinom_mc = float((1 + np.sum(sim_chi2 >= chi2_m - 1e-12)) / 100001)

    # Edwards' (1961) test & Roger's (1977) test for 12-month sinusoidal seasonality
    # Standardize monthly counts to equal 30-day months before Edwards/Roger
    m_std = m_counts * (30.0 / (m_exp_arr / (total_days / 365.25)))
    theta_m = (2.0 * math.pi * (np.arange(12) + 0.5)) / 12.0
    # Edwards: uses sqrt(n_m) weights (sensitive to small counts; exact formula on raw counts normalized by exposure)
    sq_n = np.sqrt(m_counts * (total_days / 12.0) / m_exp_arr)
    S_ed = float(np.sum(sq_n * np.sin(theta_m)))
    C_ed = float(np.sum(sq_n * np.cos(theta_m)))
    W_ed = float(np.sum(sq_n))
    d_ed = math.hypot(S_ed, C_ed)
    a_ed = 4.0 * d_ed / W_ed if W_ed > 0 else 0.0
    T_edwards = 8.0 * n * (d_ed / W_ed) ** 2 if W_ed > 0 else 0.0
    p_edwards = float(stats.chi2.sf(T_edwards, df=2))
    peak_month_ed = ((math.degrees(math.atan2(S_ed, C_ed)) % 360.0) / 30.0) + 0.5  # 1..12 scale

    # Roger's (1977) test (unbiased for small counts, uses exposure-adjusted monthly rates)
    m_adj = m_counts * (total_days / 12.0) / m_exp_arr
    N_adj = float(np.sum(m_adj))
    R_sin = float(np.sum(m_adj * np.sin(theta_m)))
    R_cos = float(np.sum(m_adj * np.cos(theta_m)))
    T_roger = (2.0 / N_adj) * (R_sin ** 2 + R_cos ** 2) if N_adj > 0 else 0.0
    p_roger = float(stats.chi2.sf(T_roger, df=2))
    peak_month_roger = ((math.degrees(math.atan2(R_sin, R_cos)) % 360.0) / 30.0) + 0.5

    # Circular Rayleigh test on exact Day-of-Year (midpoint + MC draws across multi-day windows)
    doy_mid = np.array([
        ((r["start_date"].timetuple().tm_yday + r["end_date"].timetuple().tm_yday) / 2.0)
        for r in sub
    ])
    # Handle Dec->Jan wrap properly
    for idx_r, r in enumerate(sub):
        mid_d = r["start_date"] + dt.timedelta(days=r["window"] // 2)
        doy_mid[idx_r] = mid_d.timetuple().tm_yday + 0.5 * (r["window"] % 2)
    doy_ang = 2.0 * math.pi * (doy_mid - 0.5) / 365.25
    doy_ray = rayleigh_test(doy_ang)
    peak_doy = (doy_ray["mean_angle_rad"] / (2.0 * math.pi)) * 365.25
    peak_date_approx = (dt.date(2025, 1, 1) + dt.timedelta(days=int(round(peak_doy)) % 365)).strftime("%d %b")
    doy_ray["peak_date_approx"] = peak_date_approx

    # Winter dark-months (Oct-Feb) vs Summer light-months (Apr-Aug)
    k_winter = int(sum(1 for r in sub if r["start_date"].month in (10, 11, 12, 1, 2)))
    k_summer = int(sum(1 for r in sub if r["start_date"].month in (4, 5, 6, 7, 8)))
    winter_vs_summer = exact_rate_ratio(k_winter, winter_days, k_summer, summer_days)

    # November surge vs rest of year
    k_nov = int(m_counts[10])
    nov_vs_rest = exact_rate_ratio(k_nov, nov_all_days, n - k_nov, total_days - nov_all_days)

    # December full month & Dec 15-31 pre-Christmas window vs rest of year
    k_dec = int(m_counts[11])
    dec_vs_rest = exact_rate_ratio(k_dec, dec_all_days, n - k_dec, total_days - dec_all_days)

    k_dec15_31 = int(sum(1 for r in sub if r["start_date"].month == 12 and r["start_date"].day >= 15))
    k_dec15_31_any_overlap = int(sum(
        1 for r in sub
        if any((r["start_date"] + dt.timedelta(days=k)).month == 12 and (r["start_date"] + dt.timedelta(days=k)).day >= 15
               for k in range(r["window"] + 1))
    ))
    dec15_31_vs_rest = exact_rate_ratio(k_dec15_31, dec15_31_days, n - k_dec15_31, total_days - dec15_31_days)

    # Day-of-Week analysis: (a) exact single-day subset (window==0), (b) fractional multi-day, (c) MC draws
    single_day = [r for r in sub if r["window"] == 0]
    dow_names = ["Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"]
    dow_single = np.array([sum(1 for r in single_day if r["start_date"].weekday() == d) for d in range(7)], dtype=float)
    dow_exp_arr = np.array([dow_exp[d] for d in range(7)], dtype=float)
    dow_single_exp = len(single_day) * dow_exp_arr / total_days
    chi2_dow_s, p_dow_s = stats.chisquare(dow_single, f_exp=dow_single_exp)

    # Exact MC multinomial for single-day DOW
    sim_dow = rng.multinomial(len(single_day), dow_exp_arr / total_days, size=50000)
    sim_dow_chi = np.sum((sim_dow - dow_single_exp[None, :]) ** 2 / dow_single_exp[None, :], axis=1)
    p_dow_s_mc = float((1 + np.sum(sim_dow_chi >= chi2_dow_s - 1e-12)) / 50001)

    # Fractional allocation across all records (including multi-day windows)
    dow_frac = np.zeros(7, dtype=float)
    for r in sub:
        span = r["window"] + 1
        for k in range(span):
            dow_frac[(r["start_date"] + dt.timedelta(days=k)).weekday()] += 1.0 / span

    # MC 10,000 draws within [start, end] for DOW
    n_mc_dow = 10000
    dow_mc = np.zeros((n_mc_dow, 7), dtype=int)
    for r in sub:
        offsets = rng.integers(0, r["window"] + 1, size=n_mc_dow)
        dows = (r["start_date"].weekday() + offsets) % 7
        for d_i in range(7):
            dow_mc[:, d_i] += (dows == d_i)
    fri_sun_single = int(dow_single[4] + dow_single[5] + dow_single[6])
    mon_thu_single = int(dow_single[0] + dow_single[1] + dow_single[2] + dow_single[3])
    fri_sun_exp = sum(dow_exp[d] for d in (4, 5, 6))
    mon_thu_exp = sum(dow_exp[d] for d in (0, 1, 2, 3))
    wknd_fri_sun_single = exact_rate_ratio(fri_sun_single, fri_sun_exp, mon_thu_single, mon_thu_exp)

    sat_sun_single = int(dow_single[5] + dow_single[6])
    mon_fri_single = int(np.sum(dow_single[:5]))
    wknd_sat_sun_single = exact_rate_ratio(sat_sun_single, dow_exp[5] + dow_exp[6], mon_fri_single, sum(dow_exp[d] for d in range(5)))

    return {
        "label": label,
        "period": f"{start_date.isoformat()} to {end_date.isoformat()}",
        "total_exposure_days": total_days,
        "n_incidents": n,
        "monthly": {
            "months": ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"],
            "counts_start_date": [int(x) for x in m_counts],
            "counts_fractional": [round(float(x), 2) for x in m_frac],
            "exposure_days": [int(x) for x in m_exp_arr],
            "rate_per_30_days": [round(float(c / e * 30.0), 3) for c, e in zip(m_counts, m_exp_arr)],
            "expected_counts": [round(float(x), 2) for x in m_exp_counts],
            "chisq": round(float(chi2_m), 3),
            "p_chisq": round(float(p_chi2_m), 6),
            "p_exact_multinomial_mc": round(p_multinom_mc, 6),
        },
        "harmonic_seasonality": {
            "edwards_T": round(T_edwards, 3),
            "edwards_p": round(p_edwards, 6),
            "edwards_amplitude_a": round(a_ed, 3),
            "edwards_peak_month_1_12": round(peak_month_ed, 2),
            "roger_R": round(T_roger, 3),
            "roger_p": round(p_roger, 6),
            "roger_peak_month_1_12": round(peak_month_roger, 2),
            "circular_doy_rayleigh": doy_ray,
        },
        "winter_oct_feb_vs_summer_apr_aug": winter_vs_summer,
        "november_vs_rest_of_year": nov_vs_rest,
        "december_vs_rest_of_year": dec_vs_rest,
        "dec_15_31_vs_rest_of_year": {
            **dec15_31_vs_rest,
            "k_any_window_overlap": k_dec15_31_any_overlap,
        },
        "day_of_week": {
            "days": dow_names,
            "n_single_day": len(single_day),
            "single_day_counts": [int(x) for x in dow_single],
            "single_day_chisq": round(float(chi2_dow_s), 3),
            "single_day_p_chisq": round(float(p_dow_s), 6),
            "single_day_p_multinom_mc": round(p_dow_s_mc, 6),
            "all_fractional_counts": [round(float(x), 2) for x in dow_frac],
            "all_mc_mean_counts": [round(float(x), 2) for x in dow_mc.mean(axis=0)],
            "all_mc_ci95_lo": [int(x) for x in np.percentile(dow_mc, 2.5, axis=0)],
            "all_mc_ci95_hi": [int(x) for x in np.percentile(dow_mc, 97.5, axis=0)],
            "fri_sun_vs_mon_thu_single_day": wknd_fri_sun_single,
            "sat_sun_vs_mon_fri_single_day": wknd_sat_sun_single,
        },
    }


def run_pillar3_circadian_seasonality(data: dict[str, Any]) -> dict[str, Any]:
    primary = data["primary"]
    broad = data["broad"]
    ref = data["ref"]

    # Exact astronomical profile for DOR-15 (Poole area, 22-23 Dec 2026, 16:00 to 10:15 next day)
    sol_22 = noaa_solar_times_local(dt.date(2026, 12, 22), ref["lat"], ref["lon"])
    sol_23 = noaa_solar_times_local(dt.date(2026, 12, 23), ref["lat"], ref["lon"])
    # DOR-15 window in continuous minutes from 22 Dec 00:00 GMT: [960, 960 + 1095 = 2055]
    w_s, w_e = 960.0, 2055.0
    dur = w_e - w_s
    sunset_22 = sol_22["sunset"]
    dusk_22 = sol_22["civil_dusk"]
    dawn_23 = sol_23["civil_dawn"] + 1440.0
    sunrise_23 = sol_23["sunrise"] + 1440.0

    def ov(a: float, b: float) -> float:
        return max(0.0, min(w_e, b) - max(w_s, a))

    dor15_astro = {
        "date_start": "2026-12-22",
        "date_end": "2026-12-23",
        "lat": ref["lat"],
        "lon": ref["lon"],
        "window_local": "16:00 GMT (22 Dec) to 10:15 GMT (23 Dec)",
        "window_minutes": int(dur),
        "sunset_22dec_gmt": fmt_hhmm(sunset_22),
        "sunset_22dec_min": round(sunset_22, 2),
        "civil_dusk_22dec_gmt": fmt_hhmm(dusk_22),
        "civil_dusk_22dec_min": round(dusk_22, 2),
        "civil_dawn_23dec_gmt": fmt_hhmm(sol_23["civil_dawn"]),
        "sunrise_23dec_gmt": fmt_hhmm(sol_23["sunrise"]),
        "minutes_before_sunset_at_window_start": round(sunset_22 - w_s, 1),
        "minutes_before_civil_dusk_at_window_start": round(dusk_22 - w_s, 1),
        "overlap_minutes": {
            "astro_dark_sunset_to_sunrise": round(ov(sunset_22, sunrise_23), 1),
            "civil_dark_dusk_to_dawn": round(ov(dusk_22, dawn_23), 1),
            "post_dusk_evening_dusk_to_23": round(ov(dusk_22, 1380.0), 1),
            "late_night_23_to_06": round(ov(1380.0, 1800.0), 1),
            "late_night_23_to_dawn": round(ov(1380.0, dawn_23), 1),
            "daylight_total": round(ov(w_s, sunset_22) + ov(sunrise_23, w_e), 1),
        },
        "overlap_pct": {
            "astro_dark_sunset_to_sunrise": round(100.0 * ov(sunset_22, sunrise_23) / dur, 1),
            "civil_dark_dusk_to_dawn": round(100.0 * ov(dusk_22, dawn_23) / dur, 1),
            "post_dusk_evening_dusk_to_23": round(100.0 * ov(dusk_22, 1380.0) / dur, 1),
            "late_night_23_to_06": round(100.0 * ov(1380.0, 1800.0) / dur, 1),
            "daylight_total": round(100.0 * (ov(w_s, sunset_22) + ov(sunrise_23, w_e)) / dur, 1),
        },
    }

    # Circadian analysis across key cohorts
    circadian = {
        "primary_all": analyze_circadian_cohort(primary, "Primary (79)", n_mc=10000, seed=SEED + 401),
        "primary_homes": analyze_circadian_cohort([r for r in primary if r["site"] == "Home"], "Primary Homes (54)", n_mc=10000, seed=SEED + 402),
        "broad_all": analyze_circadian_cohort(broad, "Broad (99)", n_mc=10000, seed=SEED + 403),
        "primary_watch": analyze_circadian_cohort([r for r in primary if "watch" in r["tags"]], "Primary Watch (48)", n_mc=10000, seed=SEED + 404),
        "primary_safe": analyze_circadian_cohort([r for r in primary if "safe" in r["tags"]], "Primary Safe (30)", n_mc=10000, seed=SEED + 405),
        "dorset_primary": analyze_circadian_cohort([r for r in primary if r["county"] == "Dorset"], "Dorset Primary (21)", n_mc=10000, seed=SEED + 406),
    }

    # Publication-lag audit (right-censoring diagnostic for late Dec 2026)
    pub_lags_prim = []
    pub_lags_police = []
    for r in primary:
        pub = r["sources"][0].get("pub")
        if pub:
            lag = (dt.date.fromisoformat(pub) - r["end_date"]).days
            if lag >= 0:
                pub_lags_prim.append(lag)
                if r["level"] == "Police":
                    pub_lags_police.append(lag)
    pub_lags_arr = np.array(pub_lags_prim, dtype=float)
    pub_lags_pol_arr = np.array(pub_lags_police, dtype=float)
    pub_lag_audit = {
        "primary_with_pub_date_n": int(len(pub_lags_arr)),
        "median_lag_days": round(float(np.median(pub_lags_arr)), 1) if len(pub_lags_arr) else None,
        "iqr_lag_days": [round(float(np.percentile(pub_lags_arr, 25)), 1), round(float(np.percentile(pub_lags_arr, 75)), 1)] if len(pub_lags_arr) else None,
        "p90_lag_days": round(float(np.percentile(pub_lags_arr, 90)), 1) if len(pub_lags_arr) else None,
        "pct_published_within_7d": round(100.0 * float(np.mean(pub_lags_arr <= 7)), 1) if len(pub_lags_arr) else None,
        "pct_published_within_14d": round(100.0 * float(np.mean(pub_lags_arr <= 14)), 1) if len(pub_lags_arr) else None,
        "pct_published_after_30d": round(100.0 * float(np.mean(pub_lags_arr > 30)), 1) if len(pub_lags_arr) else None,
        "police_appeals_only_n": int(len(pub_lags_pol_arr)),
        "police_appeals_median_lag_days": round(float(np.median(pub_lags_pol_arr)), 1) if len(pub_lags_pol_arr) else None,
        "police_appeals_iqr_days": [round(float(np.percentile(pub_lags_pol_arr, 25)), 1), round(float(np.percentile(pub_lags_pol_arr, 75)), 1)] if len(pub_lags_pol_arr) else None,
    }

    # Seasonality: full 5-yr span + complete uncensored years 2022-2025 + sensitivity incl. DOR-15
    seasonality = {
        "primary_full_5yr": analyze_calendar_seasonality(primary, "Primary (79), 5yr", STUDY_START, STUDY_END, seed=SEED + 501),
        "broad_full_5yr": analyze_calendar_seasonality(broad, "Broad (99), 5yr", STUDY_START, STUDY_END, seed=SEED + 502),
        "primary_complete_2022_2025": analyze_calendar_seasonality(primary, "Primary, complete 2022–2025", dt.date(2022, 1, 1), dt.date(2025, 12, 31), seed=SEED + 503),
        "broad_complete_2022_2025": analyze_calendar_seasonality(broad, "Broad, complete 2022–2025", dt.date(2022, 1, 1), dt.date(2025, 12, 31), seed=SEED + 504),
        "primary_one_per_source_5yr": analyze_calendar_seasonality(data["one_per_source"], "Primary One-Per-Source, 5yr", STUDY_START, STUDY_END, seed=SEED + 505),
        "primary_plus_ref_sensitivity": analyze_calendar_seasonality(primary + [ref], "Primary + DOR-15 sensitivity (80)", STUDY_START, STUDY_END, seed=SEED + 506),
        "publication_lag_censoring_audit": pub_lag_audit,
    }

    return {
        "dor15_astronomical_alignment": dor15_astro,
        "circadian_darkness": circadian,
        "calendar_seasonality": seasonality,
    }


# =============================================================================
# PILLAR 4: TEMPORAL POINT-PROCESS (HPP / NHPP / HAWKES) & VOLUME MODELING
# =============================================================================

def fit_point_processes(
    rows: list[dict[str, Any]],
    label: str,
    T_days: float = float(STUDY_DAYS),
    n_boot_lrt: int = 400,
    seed: int = SEED + 600,
) -> dict[str, Any]:
    """
    Exact continuous-time point process MLE comparison on [0, T]:
      M1: Homogeneous Poisson Process (HPP)
      M2: Seasonal Sinusoidal NHPP (1st harmonic)
      M2b: Trend + Seasonal NHPP
      M3: Exponential-Kernel Self-Exciting Hawkes Process (exact O(n) Ogata recursion)
      M4: Seasonal + Trend Background Hawkes Process
    Includes parametric bootstrap LRT for Hawkes vs HPP and Seasonal-Hawkes vs Seasonal-NHPP
    (required because alpha=0 is on the boundary & beta is unidentifiable under H0!).
    """
    # Arrival times: exact midpoint in days from STUDY_START, plus deterministic micro-jitter ONLY for exact ties
    # so identical-day records from distinct/same events remain strictly ordered without distorting inter-arrival scale
    raw_t = np.sort(np.array([r["mid"] + 0.5 for r in rows], dtype=float))
    # Break exact ties cleanly within +/- 0.05 days (1.2 hours) preserving order
    t = raw_t.copy()
    i = 0
    while i < len(t):
        j = i + 1
        while j < len(t) and abs(t[j] - t[i]) < 1e-9:
            j += 1
        if j - i > 1:
            offsets = np.linspace(-0.04, 0.04, j - i)
            t[i:j] = np.clip(t[i:j] + offsets, 0.01, T_days - 0.01)
        i = j
    t = np.sort(np.clip(t, 0.01, T_days - 0.01))
    n = len(t)
    omega = 2.0 * math.pi / 365.25

    # Inter-arrival & count dispersion diagnostics
    iat = np.diff(t)
    cv_iat = float(np.std(iat, ddof=1) / np.mean(iat)) if len(iat) > 1 else 1.0
    ks_exp = stats.kstest(iat, "expon", args=(0.0, float(np.mean(iat)))) if len(iat) > 1 else None
    # 30-day & 14-day bin dispersion index (Var/Mean; =1 for HPP)
    bins_30 = np.histogram(t, bins=np.arange(0, T_days + 1, 30.0))[0]
    bins_14 = np.histogram(t, bins=np.arange(0, T_days + 1, 14.0))[0]
    disp_30 = float(np.var(bins_30, ddof=1) / np.mean(bins_30)) if np.mean(bins_30) > 0 else 1.0
    disp_14 = float(np.var(bins_14, ddof=1) / np.mean(bins_14)) if np.mean(bins_14) > 0 else 1.0

    # Quadrature grid for exact numerical integration of NHPP background on [0, T] (1-day resolution = 1826 pts)
    q_grid = np.linspace(0.5, T_days - 0.5, int(T_days))
    dt_q = T_days / len(q_grid)
    cos_q, sin_q = np.cos(omega * q_grid), np.sin(omega * q_grid)
    tr_q = (q_grid / T_days) - 0.5
    cos_t, sin_t = np.cos(omega * t), np.sin(omega * t)
    tr_t = (t / T_days) - 0.5

    # --- M1: Homogeneous Poisson Process ---
    mu_hpp = n / T_days
    ll_hpp = float(n * math.log(mu_hpp) - n)

    def aic_bic(ll: float, k: int) -> dict[str, float]:
        aic = 2.0 * k - 2.0 * ll
        bic = k * math.log(n) - 2.0 * ll
        aicc = aic + (2.0 * k * (k + 1)) / max(1, n - k - 1)
        return {"loglik": round(ll, 3), "k": k, "AIC": round(aic, 2), "AICc": round(aicc, 2), "BIC": round(bic, 2)}

    # --- M2: Seasonal Sinusoidal NHPP ---
    def neg_ll_seas(params: np.ndarray) -> float:
        b0, b1, b2 = params
        log_lam_t = b0 + b1 * cos_t + b2 * sin_t
        integ = float(np.sum(np.exp(np.clip(b0 + b1 * cos_q + b2 * sin_q, -20, 20))) * dt_q)
        return -(float(np.sum(log_lam_t)) - integ)

    res_seas = optimize.minimize(neg_ll_seas, [math.log(mu_hpp), 0.0, 0.0], method="BFGS")
    b0_s, b1_s, b2_s = [float(x) for x in res_seas.x]
    ll_seas = -float(res_seas.fun)
    lrt_seas_vs_hpp = max(0.0, 2.0 * (ll_seas - ll_hpp))
    p_seas_vs_hpp = float(stats.chi2.sf(lrt_seas_vs_hpp, df=2))
    amp_seas = math.hypot(b1_s, b2_s)
    # Peak day-of-year (note t=0 is Dec 25 -> offset -7 days from Jan 1)
    peak_t_mod = (math.atan2(b2_s, b1_s) / omega) % 365.25
    peak_date_nhpp = (STUDY_START + dt.timedelta(days=int(round(peak_t_mod)))).strftime("%d %b")

    # --- M2b: Trend + Seasonal NHPP ---
    def neg_ll_tr_seas(params: np.ndarray) -> float:
        b0, b1, b2, b3 = params
        log_lam_t = b0 + b1 * cos_t + b2 * sin_t + b3 * tr_t
        integ = float(np.sum(np.exp(np.clip(b0 + b1 * cos_q + b2 * sin_q + b3 * tr_q, -20, 20))) * dt_q)
        return -(float(np.sum(log_lam_t)) - integ)

    res_ts = optimize.minimize(neg_ll_tr_seas, [b0_s, b1_s, b2_s, 0.0], method="BFGS")
    b0_ts, b1_ts, b2_ts, b3_ts = [float(x) for x in res_ts.x]
    ll_ts = -float(res_ts.fun)
    lrt_ts_vs_seas = max(0.0, 2.0 * (ll_ts - ll_seas))
    p_ts_vs_seas = float(stats.chi2.sf(lrt_ts_vs_seas, df=1))

    # --- M3: Exponential-Kernel Self-Exciting Hawkes Process (exact Ogata recursion) ---
    # Parameterize as (log_mu, logit_eta, log_beta) where eta = alpha/beta in (0, 0.98), alpha = eta * beta
    # Constrain decay beta in [1/180, 1/1.0] (mean excitation timescale between 1 day and 180 days)
    dt_arr = np.diff(t)

    def hawkes_ll_const(times: np.ndarray, mu: float, alpha: float, beta: float) -> float:
        if mu <= 1e-12 or alpha < 0.0 or beta <= 1e-9 or alpha / beta >= 0.995:
            return -1e12
        n_ev = len(times)
        dts = np.diff(times)
        exp_dec = np.exp(-beta * dts)
        A = np.zeros(n_ev, dtype=float)
        for k in range(1, n_ev):
            A[k] = exp_dec[k - 1] * (1.0 + A[k - 1])
        lam = mu + alpha * A
        if np.any(lam <= 1e-15):
            return -1e12
        integ = mu * T_days + (alpha / beta) * float(np.sum(1.0 - np.exp(-beta * (T_days - times))))
        return float(np.sum(np.log(lam))) - integ

    def fit_hawkes_const(times: np.ndarray) -> tuple[float, float, float, float]:
        n_ev = len(times)
        mu0 = n_ev / T_days
        best_ll = n_ev * math.log(mu0) - n_ev
        best_p = (mu0, 0.0, 1.0 / 30.0)
        # Multi-start over characteristic timescales (3, 10, 30, 90 days) to avoid local optima
        for tau_init in [3.0, 10.0, 30.0, 90.0]:
            for eta_init in [0.1, 0.35]:
                b_init = 1.0 / tau_init
                x0 = [math.log(max(1e-6, mu0 * (1.0 - eta_init))), math.log(eta_init / (1.0 - eta_init)), math.log(b_init)]

                def obj(z: np.ndarray) -> float:
                    mu = math.exp(np.clip(z[0], -15, 5))
                    eta = 0.98 / (1.0 + math.exp(-np.clip(z[1], -15, 15)))
                    beta = math.exp(np.clip(z[2], math.log(1.0 / 180.0), math.log(1.0)))
                    alpha = eta * beta
                    return -hawkes_ll_const(times, mu, alpha, beta)

                res = optimize.minimize(
                    obj, x0, method="L-BFGS-B",
                    bounds=[(-12.0, 2.0), (-12.0, 6.0), (math.log(1.0 / 180.0), math.log(1.0))],
                )
                ll_val = -float(res.fun)
                if ll_val > best_ll:
                    mu = math.exp(res.x[0])
                    eta = 0.98 / (1.0 + math.exp(-res.x[1]))
                    beta = math.exp(res.x[2])
                    best_ll = ll_val
                    best_p = (mu, eta * beta, beta)
        return best_ll, best_p[0], best_p[1], best_p[2]

    ll_hawkes, mu_h, alpha_h, beta_h = fit_hawkes_const(t)
    eta_h = alpha_h / beta_h if beta_h > 0 else 0.0
    halflife_h = math.log(2.0) / beta_h if beta_h > 0 else float("inf")
    lrt_hawkes_vs_hpp = max(0.0, 2.0 * (ll_hawkes - ll_hpp))

    # --- M4: Seasonal + Trend Background Hawkes Process ---
    def hawkes_ll_seas(times: np.ndarray, b0: float, b1: float, b2: float, b3: float, alpha: float, beta: float) -> float:
        if alpha < 0.0 or beta <= 1e-9 or alpha / beta >= 0.995:
            return -1e12
        n_ev = len(times)
        c_t = np.cos(omega * times)
        s_t = np.sin(omega * times)
        tr = (times / T_days) - 0.5
        bg_t = np.exp(np.clip(b0 + b1 * c_t + b2 * s_t + b3 * tr, -20, 20))
        dts = np.diff(times)
        exp_dec = np.exp(-beta * dts)
        A = np.zeros(n_ev, dtype=float)
        for k in range(1, n_ev):
            A[k] = exp_dec[k - 1] * (1.0 + A[k - 1])
        lam = bg_t + alpha * A
        if np.any(lam <= 1e-15):
            return -1e12
        integ_bg = float(np.sum(np.exp(np.clip(b0 + b1 * cos_q + b2 * sin_q + b3 * tr_q, -20, 20))) * dt_q)
        integ_ex = (alpha / beta) * float(np.sum(1.0 - np.exp(-beta * (T_days - times))))
        return float(np.sum(np.log(lam))) - (integ_bg + integ_ex)

    def fit_hawkes_seas(times: np.ndarray, init_b: tuple[float, float, float, float]) -> tuple[float, tuple[float, ...]]:
        best_ll = hawkes_ll_seas(times, init_b[0], init_b[1], init_b[2], init_b[3], 0.0, 1.0 / 30.0)
        best_p = (init_b[0], init_b[1], init_b[2], init_b[3], 0.0, 1.0 / 30.0)
        for tau_init in [5.0, 20.0, 60.0]:
            b_init = 1.0 / tau_init
            x0 = [init_b[0] - 0.2, init_b[1], init_b[2], init_b[3], -1.2, math.log(b_init)]

            def obj(z: np.ndarray) -> float:
                eta = 0.98 / (1.0 + math.exp(-np.clip(z[4], -15, 15)))
                beta = math.exp(np.clip(z[5], math.log(1.0 / 180.0), math.log(1.0)))
                return -hawkes_ll_seas(times, z[0], z[1], z[2], z[3], eta * beta, beta)

            res = optimize.minimize(
                obj, x0, method="L-BFGS-B",
                bounds=[(-12, 2), (-3, 3), (-3, 3), (-3, 3), (-12, 6), (math.log(1.0 / 180.0), math.log(1.0))],
            )
            ll_val = -float(res.fun)
            if ll_val > best_ll:
                eta = 0.98 / (1.0 + math.exp(-res.x[4]))
                beta = math.exp(res.x[5])
                best_ll = ll_val
                best_p = (float(res.x[0]), float(res.x[1]), float(res.x[2]), float(res.x[3]), float(eta * beta), float(beta))
        return best_ll, best_p

    ll_sh, sh_params = fit_hawkes_seas(t, (b0_ts, b1_ts, b2_ts, b3_ts))
    eta_sh = sh_params[4] / sh_params[5] if sh_params[5] > 0 else 0.0
    halflife_sh = math.log(2.0) / sh_params[5] if sh_params[5] > 0 else float("inf")
    lrt_sh_vs_ts = max(0.0, 2.0 * (ll_sh - ll_ts))

    # --- Parametric Bootstrap LRT for Hawkes vs HPP (handles boundary alpha=0 & Davies problem!) ---
    rng = np.random.default_rng(seed)
    boot_lrts = np.zeros(n_boot_lrt, dtype=float)
    for b_i in range(n_boot_lrt):
        # Condition on n events -> under HPP, arrival times are i.i.d. Uniform(0, T) order statistics!
        tb = np.sort(rng.uniform(0.01, T_days - 0.01, size=n))
        ll_h0 = n * math.log(n / T_days) - n
        # Fast 2-start Hawkes fit on bootstrap sample
        best_b = ll_h0
        mu_b0 = n / T_days
        for tau_init in [7.0, 35.0]:
            x0 = [math.log(mu_b0 * 0.8), -1.4, math.log(1.0 / tau_init)]
            def obj_b(z: np.ndarray) -> float:
                mu = math.exp(np.clip(z[0], -15, 5))
                eta = 0.98 / (1.0 + math.exp(-np.clip(z[1], -15, 15)))
                beta = math.exp(np.clip(z[2], math.log(1.0 / 180.0), math.log(1.0)))
                return -hawkes_ll_const(tb, mu, eta * beta, beta)
            res_b = optimize.minimize(
                obj_b, x0, method="L-BFGS-B",
                bounds=[(-12.0, 2.0), (-12.0, 6.0), (math.log(1.0 / 180.0), math.log(1.0))],
            )
            if -float(res_b.fun) > best_b:
                best_b = -float(res_b.fun)
        boot_lrts[b_i] = max(0.0, 2.0 * (best_b - ll_h0))
    p_boot_hawkes = float((1 + np.sum(boot_lrts >= lrt_hawkes_vs_hpp - 1e-9)) / (n_boot_lrt + 1))

    # --- Interval-Censoring Sensitivity for Hawkes (50 random date draws within [start, end]) ---
    mc_eta = []
    mc_lrt = []
    for _ in range(50):
        tmc = np.sort(np.array([r["a"] + rng.uniform(0.0, r["window"] + 1.0) for r in rows], dtype=float))
        tmc = np.clip(tmc, 0.01, T_days - 0.01)
        ll_m, _, a_m, b_m = fit_hawkes_const(tmc)
        mc_eta.append(a_m / b_m if b_m > 0 else 0.0)
        mc_lrt.append(max(0.0, 2.0 * (ll_m - ll_hpp)))

    # --- Time-Rescaling Theorem Goodness-of-Fit Residuals (tau_k = Lambda(t_k) - Lambda(t_{k-1}) ~ Exp(1)) ---
    def compute_rescaled_taus(model_type: str) -> np.ndarray:
        if model_type == "hpp":
            lam_cum = mu_hpp * t
        elif model_type == "seasonal_nhpp":
            # Cumulative trapezoid of seasonal intensity
            bg_q = np.exp(b0_s + b1_s * cos_q + b2_s * sin_q)
            cum_q = np.cumsum(bg_q) * dt_q
            lam_cum = np.interp(t, q_grid, cum_q)
        else:  # hawkes_const
            # Exact integral Lambda(t_k) = mu*t_k + (alpha/beta) * sum_{j<k} (1 - exp(-beta*(t_k - t_j)))
            lam_cum = np.zeros(n, dtype=float)
            for k in range(n):
                ex_part = float(np.sum(1.0 - np.exp(-beta_h * (t[k] - t[:k])))) if k > 0 else 0.0
                lam_cum[k] = mu_h * t[k] + (alpha_h / beta_h) * ex_part
        taus = np.diff(np.concatenate([[0.0], lam_cum]))
        return taus

    taus_hpp = compute_rescaled_taus("hpp")
    taus_seas = compute_rescaled_taus("seasonal_nhpp")
    taus_hawk = compute_rescaled_taus("hawkes_const")

    ks_hpp = stats.kstest(taus_hpp, "expon", args=(0.0, 1.0))
    ks_seas = stats.kstest(taus_seas, "expon", args=(0.0, 1.0))
    ks_hawk = stats.kstest(taus_hawk, "expon", args=(0.0, 1.0))

    # Evaluate Hawkes intensity curve on 2-day grid for plotting
    plot_t = np.linspace(0.0, T_days, 914)
    lam_hawkes_curve = np.full_like(plot_t, mu_h)
    if alpha_h > 0:
        for ti_ev in t:
            mask = plot_t > ti_ev
            lam_hawkes_curve[mask] += alpha_h * np.exp(-beta_h * (plot_t[mask] - ti_ev))
    lam_seas_curve = np.exp(b0_s + b1_s * np.cos(omega * plot_t) + b2_s * np.sin(omega * plot_t))

    return {
        "label": label,
        "n_events": n,
        "T_days": T_days,
        "diagnostics": {
            "mean_interarrival_days": round(float(np.mean(iat)), 2) if len(iat) else None,
            "median_interarrival_days": round(float(np.median(iat)), 2) if len(iat) else None,
            "cv_interarrival": round(cv_iat, 3),
            "ks_exp_interarrival_p": round(float(ks_exp.pvalue), 6) if ks_exp else None,
            "dispersion_index_30d": round(disp_30, 3),
            "dispersion_index_14d": round(disp_14, 3),
        },
        "models": {
            "M1_HPP": {
                **aic_bic(ll_hpp, 1),
                "mu_per_day": round(mu_hpp, 5),
                "mu_per_month": round(mu_hpp * 30.4375, 3),
                "time_rescaling_ks_stat": round(float(ks_hpp.statistic), 4),
                "time_rescaling_ks_p": round(float(ks_hpp.pvalue), 6),
            },
            "M2_Seasonal_NHPP": {
                **aic_bic(ll_seas, 3),
                "beta0": round(b0_s, 4),
                "beta1_cos": round(b1_s, 4),
                "beta2_sin": round(b2_s, 4),
                "amplitude_log": round(amp_seas, 4),
                "peak_to_trough_ratio": round(math.exp(2.0 * amp_seas), 3),
                "peak_date_approx": peak_date_nhpp,
                "lrt_vs_hpp": round(lrt_seas_vs_hpp, 3),
                "p_lrt_vs_hpp": round(p_seas_vs_hpp, 6),
                "time_rescaling_ks_stat": round(float(ks_seas.statistic), 4),
                "time_rescaling_ks_p": round(float(ks_seas.pvalue), 6),
            },
            "M2b_Trend_Seasonal_NHPP": {
                **aic_bic(ll_ts, 4),
                "beta0": round(b0_ts, 4),
                "beta1_cos": round(b1_ts, 4),
                "beta2_sin": round(b2_ts, 4),
                "beta3_trend_5yr": round(b3_ts, 4),
                "annual_trend_pct": round(100.0 * (math.exp(b3_ts / 5.0) - 1.0), 2),
                "lrt_vs_seasonal": round(lrt_ts_vs_seas, 3),
                "p_lrt_vs_seasonal": round(p_ts_vs_seas, 6),
            },
            "M3_Hawkes_Exp": {
                **aic_bic(ll_hawkes, 3),
                "mu_per_day": round(mu_h, 5),
                "alpha": round(alpha_h, 5),
                "beta_per_day": round(beta_h, 5),
                "branching_ratio_eta": round(eta_h, 4),
                "mean_decay_days": round(1.0 / beta_h, 2) if beta_h > 0 else None,
                "halflife_days": round(halflife_h, 2) if math.isfinite(halflife_h) else None,
                "lrt_vs_hpp": round(lrt_hawkes_vs_hpp, 3),
                "p_naive_chi2_df2": round(float(stats.chi2.sf(lrt_hawkes_vs_hpp, df=2)), 6),
                "p_bootstrap_lrt": round(p_boot_hawkes, 6),
                "n_boot_lrt": n_boot_lrt,
                "interval_mc_branching_median": round(float(np.median(mc_eta)), 4),
                "interval_mc_branching_iqr": [round(float(np.percentile(mc_eta, 25)), 4), round(float(np.percentile(mc_eta, 75)), 4)],
                "interval_mc_lrt_median": round(float(np.median(mc_lrt)), 3),
                "time_rescaling_ks_stat": round(float(ks_hawk.statistic), 4),
                "time_rescaling_ks_p": round(float(ks_hawk.pvalue), 6),
            },
            "M4_Seasonal_Trend_Hawkes": {
                **aic_bic(ll_sh, 6),
                "beta0": round(sh_params[0], 4),
                "beta1_cos": round(sh_params[1], 4),
                "beta2_sin": round(sh_params[2], 4),
                "beta3_trend_5yr": round(sh_params[3], 4),
                "alpha": round(sh_params[4], 5),
                "beta_per_day": round(sh_params[5], 5),
                "branching_ratio_eta": round(eta_sh, 4),
                "halflife_days": round(halflife_sh, 2) if math.isfinite(halflife_sh) else None,
                "lrt_vs_trend_seasonal_nhpp": round(lrt_sh_vs_ts, 3),
                "p_naive_chi2_df2": round(float(stats.chi2.sf(lrt_sh_vs_ts, df=2)), 6),
            },
        },
        "_plot_cache": {
            "t_events": t.tolist(),
            "iat": iat.tolist(),
            "plot_t": plot_t.tolist(),
            "lam_hawkes": lam_hawkes_curve.tolist(),
            "lam_seas": lam_seas_curve.tolist(),
            "taus_hpp": taus_hpp.tolist(),
            "taus_hawk": taus_hawk.tolist(),
            "mu_hpp": mu_hpp,
        },
    }


def fit_poisson_nb_glm(y: np.ndarray, X: np.ndarray, col_names: list[str]) -> dict[str, Any]:
    """
    Exact Poisson GLM vs Negative Binomial (NB2) MLE vs Quasi-Poisson dispersion model
    implemented in pure NumPy/SciPy (no statsmodels dependency required).
    """
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    n, p = X.shape

    # --- Poisson GLM MLE ---
    def pois_nll(beta: np.ndarray) -> float:
        eta = np.clip(X @ beta, -20.0, 20.0)
        mu = np.exp(eta)
        return float(np.sum(mu - y * eta + special.gammaln(y + 1.0)))

    def pois_grad(beta: np.ndarray) -> np.ndarray:
        mu = np.exp(np.clip(X @ beta, -20.0, 20.0))
        return X.T @ (mu - y)

    b0 = np.zeros(p)
    b0[0] = math.log(max(0.5, float(np.mean(y))))
    res_p = optimize.minimize(pois_nll, b0, jac=pois_grad, method="BFGS")
    beta_p = res_p.x
    mu_p = np.exp(X @ beta_p)
    ll_p = -float(res_p.fun)

    # Fisher information & Quasi-Poisson dispersion
    W = mu_p[:, None] * X
    cov_p = np.linalg.pinv(X.T @ W)
    se_p = np.sqrt(np.maximum(np.diag(cov_p), 1e-15))
    pearson_chi2 = float(np.sum((y - mu_p) ** 2 / np.maximum(mu_p, 1e-9)))
    df_resid = max(1, n - p)
    phi_quasi = pearson_chi2 / df_resid
    se_qp = se_p * math.sqrt(max(1.0, phi_quasi))

    # --- Negative Binomial (NB2: Var = mu + alpha * mu^2, k = 1/alpha) MLE with exact analytic gradient ---
    def nb_nll_and_grad(params: np.ndarray) -> tuple[float, np.ndarray]:
        beta = params[:p]
        log_k = float(np.clip(params[p], -8.0, 14.0))
        k = math.exp(log_k)
        eta = np.clip(X @ beta, -20.0, 20.0)
        mu = np.exp(eta)
        ll = (
            special.gammaln(y + k)
            - special.gammaln(k)
            - special.gammaln(y + 1.0)
            + k * (np.log(k) - np.log(k + mu))
            + y * (eta - np.log(k + mu))
        )
        grad_beta = X.T @ ((y - mu) * k / (k + mu))
        grad_log_k = k * float(np.sum(
            special.digamma(y + k) - special.digamma(k) + np.log(k / (k + mu)) + 1.0 - (k + y) / (k + mu)
        ))
        return -float(np.sum(ll)), -np.concatenate([grad_beta, [grad_log_k]])

    init_alpha = max(1e-4, (phi_quasi - 1.0) / max(1.0, float(np.mean(y))))
    init_nb = np.concatenate([beta_p, [math.log(min(1e5, 1.0 / init_alpha))]])
    res_nb = optimize.minimize(nb_nll_and_grad, init_nb, jac=True, method="BFGS", options={"gtol": 1e-6})
    beta_nb = res_nb.x[:p]
    k_nb = math.exp(float(np.clip(res_nb.x[p], -8.0, 14.0)))
    alpha_nb = 1.0 / k_nb
    mu_nb = np.exp(np.clip(X @ beta_nb, -20.0, 20.0))
    ll_nb = -float(res_nb.fun)
    # Handle boundary case where Poisson loglik >= NB2 (zero overdispersion, alpha -> 0)
    if ll_nb < ll_p:
        ll_nb = ll_p
        beta_nb = beta_p.copy()
        alpha_nb = 0.0
        mu_nb = mu_p.copy()
    # Exact Fisher information for beta SEs under NB2
    w_nb = mu_nb / (1.0 + alpha_nb * mu_nb)
    cov_nb = np.linalg.pinv(X.T @ (w_nb[:, None] * X))
    se_nb = np.sqrt(np.maximum(np.diag(cov_nb), 1e-15))

    # LRT for overdispersion (alpha > 0): 50:50 mixture of 0 and chi2(1)
    lrt_od = max(0.0, 2.0 * (ll_nb - ll_p))
    p_od = 0.5 * float(stats.chi2.sf(lrt_od, df=1)) if lrt_od > 0 else 1.0

    def coef_table(beta: np.ndarray, se: np.ndarray) -> dict[str, Any]:
        out = {}
        for name, b, s in zip(col_names, beta, se):
            z = float(b / s) if s > 0 else 0.0
            pv = float(2.0 * stats.norm.sf(abs(z)))
            out[name] = {
                "beta": round(float(b), 4),
                "se": round(float(s), 4),
                "irr": round(math.exp(float(b)), 4),
                "irr_ci95": [round(math.exp(float(b - 1.96 * s)), 4), round(math.exp(float(b + 1.96 * s)), 4)],
                "z": round(z, 3),
                "p_wald": round(pv, 6),
            }
        return out

    return {
        "n_obs": int(n),
        "n_params_mean": int(p),
        "poisson": {
            "loglik": round(ll_p, 3),
            "AIC": round(2 * p - 2 * ll_p, 2),
            "BIC": round(p * math.log(n) - 2 * ll_p, 2),
            "pearson_chi2": round(pearson_chi2, 2),
            "df_resid": df_resid,
            "quasi_dispersion_phi": round(phi_quasi, 3),
            "coefs": coef_table(beta_p, se_p),
            "quasi_poisson_coefs": coef_table(beta_p, se_qp),
            "fitted": [round(float(x), 2) for x in mu_p],
        },
        "negative_binomial": {
            "loglik": round(ll_nb, 3),
            "AIC": round(2 * (p + 1) - 2 * ll_nb, 2),
            "BIC": round((p + 1) * math.log(n) - 2 * ll_nb, 2),
            "alpha_dispersion": round(alpha_nb, 5),
            "lrt_overdispersion_vs_poisson": round(lrt_od, 3),
            "p_overdispersion": round(p_od, 6),
            "coefs": coef_table(beta_nb, se_nb),
            "fitted": [round(float(x), 2) for x in mu_nb],
        },
    }


def analyze_optional_police_uk() -> dict[str, Any]:
    """
    Parse data/deep_analysis/police_uk_context.json (36 months: 2023-11 to 2026-10)
    and fit Poisson vs Negative Binomial (NB2) vs Quasi-Poisson GLMs with seasonal harmonics,
    linear time trend, December-spike indicator, and formal Area x Trend interaction contrasts
    (Poole vs Stalbridge/North Dorset vs Rest of Dorset/BCP).
    """
    path = DEEP_DATA / "police_uk_context.json"
    if not path.exists():
        return {"available": False, "note": "police_uk_context.json not yet present; forces.json annual trends analyzed instead."}

    raw = json.loads(path.read_text(encoding="utf-8"))
    monthly_rows = raw.get("monthly_burglary_series_2023_11_to_2026_10")
    if not isinstance(monthly_rows, list) or len(monthly_rows) < 6:
        return {"available": True, "parsed_series_count": 0, "top_keys": list(raw.keys())}

    target_cols = [
        "dorset_total", "bcp_total", "poole_total", "poole_south", "poole_north",
        "dorset_council_total", "east_dorset_total", "north_dorset_total",
        "north_dorset_rural", "stalbridge_1mi_radius", "stalbridge_3km_radius",
    ]
    months_str = [r["month"] for r in monthly_rows]
    m_num = np.array([int(r["month_num"]) for r in monthly_rows], dtype=float)
    n_m = len(months_str)
    t_idx = np.arange(n_m, dtype=float)
    t_yr = (t_idx - t_idx.mean()) / 12.0
    cos1 = np.cos(2.0 * math.pi * m_num / 12.0)
    sin1 = np.sin(2.0 * math.pi * m_num / 12.0)
    is_dec = (m_num == 12).astype(float)
    is_winter = np.isin(m_num, [10, 11, 12, 1, 2]).astype(float)

    X_full = np.column_stack([np.ones(n_m), t_yr, cos1, sin1, is_dec])
    cols_full = ["intercept", "trend_per_year", "cos_annual", "sin_annual", "december_indicator"]
    X_noseas = np.column_stack([np.ones(n_m), t_yr])
    X_harm_only = np.column_stack([np.ones(n_m), t_yr, cos1, sin1])
    X_dec_trend = np.column_stack([np.ones(n_m), t_yr, is_dec])

    models = {}
    for col in target_cols:
        if col not in monthly_rows[0]:
            continue
        y = np.array([float(r[col]) for r in monthly_rows])
        glm_full = fit_poisson_nb_glm(y, X_full, cols_full)
        glm_noseas = fit_poisson_nb_glm(y, X_noseas, ["intercept", "trend_per_year"])
        glm_harm = fit_poisson_nb_glm(y, X_harm_only, ["intercept", "trend_per_year", "cos_annual", "sin_annual"])
        glm_dec_unadj = fit_poisson_nb_glm(y, X_dec_trend, ["intercept", "trend_per_year", "december_indicator"])

        # LRT for seasonal harmonics (df=2) using NB2 (or Poisson if alpha negligible)
        lrt_seas_nb = max(0.0, 2.0 * (glm_harm["negative_binomial"]["loglik"] - glm_noseas["negative_binomial"]["loglik"]))
        p_seas_nb = float(stats.chi2.sf(lrt_seas_nb, df=2))
        lrt_seas_p = max(0.0, 2.0 * (glm_harm["poisson"]["loglik"] - glm_noseas["poisson"]["loglik"]))
        p_seas_p = float(stats.chi2.sf(lrt_seas_p, df=2))

        # Harmonic amplitude & peak month from harmonic-only model
        b_cos = glm_harm["negative_binomial"]["coefs"]["cos_annual"]["beta"]
        b_sin = glm_harm["negative_binomial"]["coefs"]["sin_annual"]["beta"]
        amp = math.hypot(b_cos, b_sin)
        peak_m = ((math.degrees(math.atan2(b_sin, b_cos)) % 360.0) / 30.0)
        if peak_m < 0.5:
            peak_m += 12.0

        # Raw December vs rest-of-year mean ratio & winter (Oct-Feb) vs summer (Apr-Aug)
        dec_vals = y[m_num == 12]
        non_dec_vals = y[m_num != 12]
        win_vals = y[np.isin(m_num, [10, 11, 12, 1, 2])]
        sum_vals = y[np.isin(m_num, [4, 5, 6, 7, 8])]

        models[col] = {
            "months": months_str,
            "counts": [int(v) for v in y],
            "total_36m": int(np.sum(y)),
            "mean_monthly": round(float(np.mean(y)), 2),
            "var_monthly": round(float(np.var(y, ddof=1)), 2),
            "dispersion_var_over_mean": round(float(np.var(y, ddof=1) / max(1e-9, np.mean(y))), 3),
            "december_raw_mean": round(float(np.mean(dec_vals)), 2),
            "non_december_raw_mean": round(float(np.mean(non_dec_vals)), 2),
            "december_raw_ratio": round(float(np.mean(dec_vals) / max(1e-9, np.mean(non_dec_vals))), 3),
            "winter_vs_summer_raw_ratio": round(float(np.mean(win_vals) / max(1e-9, np.mean(sum_vals))), 3),
            "seasonality_lrt_nb2": {"lrt_df2": round(lrt_seas_nb, 3), "p_value": round(p_seas_nb, 6)},
            "seasonality_lrt_poisson": {"lrt_df2": round(lrt_seas_p, 3), "p_value": round(p_seas_p, 6)},
            "harmonic_peak_month_1_12": round(peak_m, 2),
            "harmonic_peak_to_trough_ratio": round(math.exp(2.0 * amp), 3),
            "glm_full_harm_trend_dec": glm_full,
            "glm_harm_trend_only": glm_harm,
            "glm_dec_trend_only": glm_dec_unadj,
        }

    # Formal Area x Trend & Area x December Interaction Models (comparing Poole vs Rest of Dorset, North Dorset, Stalbridge)
    def area_interaction(col_a: str, col_b: str, label_a: str, label_b: str) -> dict[str, Any]:
        ya = np.array([float(r[col_a]) for r in monthly_rows])
        yb = np.array([float(r[col_b]) for r in monthly_rows])
        # If col_b is a superset of col_a (like dorset_total vs poole_total), subtract col_a for independent areas!
        if col_b == "dorset_total" and col_a == "poole_total":
            yb = yb - ya
            label_b = "Dorset_excl_Poole"
        elif col_b == "bcp_total" and col_a == "poole_total":
            yb = yb - ya
            label_b = "BCP_excl_Poole"
        y_stack = np.concatenate([ya, yb])
        area_a = np.concatenate([np.ones(n_m), np.zeros(n_m)])
        t_stack = np.concatenate([t_yr, t_yr])
        cos_stack = np.concatenate([cos1, cos1])
        sin_stack = np.concatenate([sin1, sin1])
        dec_stack = np.concatenate([is_dec, is_dec])
        X_int = np.column_stack([
            np.ones(2 * n_m), area_a, t_stack, area_a * t_stack,
            cos_stack, sin_stack, dec_stack, area_a * dec_stack,
        ])
        cnames = ["intercept", f"area_{label_a}", "trend_yr_ref", f"trend_diff_{label_a}_vs_{label_b}",
                  "cos_annual", "sin_annual", "dec_ref", f"dec_diff_{label_a}_vs_{label_b}"]
        glm_i = fit_poisson_nb_glm(y_stack, X_int, cnames)
        # Prefer NB2 if overdispersed else Poisson
        use_nb = glm_i["negative_binomial"]["p_overdispersion"] < 0.05
        pref = glm_i["negative_binomial"] if use_nb else glm_i["poisson"]
        return {
            "comparison": f"{label_a} vs {label_b}",
            "preferred_family": "NB2" if use_nb else "Poisson",
            "p_overdispersion": glm_i["negative_binomial"]["p_overdispersion"],
            "trend_interaction": pref["coefs"][f"trend_diff_{label_a}_vs_{label_b}"],
            "december_interaction": pref["coefs"][f"dec_diff_{label_a}_vs_{label_b}"],
            "full_glm": glm_i,
        }

    area_contrasts = {
        "poole_vs_dorset_excl_poole": area_interaction("poole_total", "dorset_total", "Poole", "Dorset"),
        "poole_vs_bcp_excl_poole": area_interaction("poole_total", "bcp_total", "Poole", "BCP"),
        "poole_vs_north_dorset": area_interaction("poole_total", "north_dorset_total", "Poole", "NorthDorset"),
        "poole_vs_stalbridge_3km": area_interaction("poole_total", "stalbridge_3km_radius", "Poole", "Stalbridge3km"),
        "north_dorset_vs_dorset_council": area_interaction("north_dorset_total", "dorset_council_total", "NorthDorset", "DorsetCouncil"),
    }

    # --- Peer-Review Sensitivity: Poole vs North Dorset NB2 December Interaction ---
    # Compares (a) shared annual cycle, (b) area-specific seasonal cycles, and
    # (c) all 3 Leave-One-December-Out (LODO) fits (only 3 Decembers exist in the 36-month series!)
    def fit_poole_nd_dec_sensitivity(area_specific_cycle: bool, omit_month: str | None = None) -> dict[str, Any]:
        keep_mask = np.array([r["month"] != omit_month for r in monthly_rows], dtype=bool)
        ya = np.array([float(r["poole_total"]) for r in monthly_rows])[keep_mask]
        yb = np.array([float(r["north_dorset_total"]) for r in monthly_rows])[keep_mask]
        nm_k = int(np.sum(keep_mask))
        y_st = np.concatenate([ya, yb])
        ar = np.concatenate([np.ones(nm_k), np.zeros(nm_k)])
        ts = np.concatenate([t_yr[keep_mask], t_yr[keep_mask]])
        cs = np.concatenate([cos1[keep_mask], cos1[keep_mask]])
        sn = np.concatenate([sin1[keep_mask], sin1[keep_mask]])
        dc = np.concatenate([is_dec[keep_mask], is_dec[keep_mask]])
        cols = [np.ones(2 * nm_k), ar, ts, ar * ts, cs, sn, dc]
        cnames = ["intercept", "area_Poole", "trend_yr_ref", "trend_diff_Poole_vs_NorthDorset",
                  "cos_annual", "sin_annual", "dec_ref"]
        if area_specific_cycle:
            cols.extend([ar * cs, ar * sn])
            cnames.extend(["area_x_cos_annual", "area_x_sin_annual"])
        cols.append(ar * dc)
        cnames.append("dec_diff_Poole_vs_NorthDorset")
        X_s = np.column_stack(cols)
        glm_s = fit_poisson_nb_glm(y_st, X_s, cnames)
        nb_dec = glm_s["negative_binomial"]["coefs"]["dec_diff_Poole_vs_NorthDorset"]
        nb_tr = glm_s["negative_binomial"]["coefs"]["trend_diff_Poole_vs_NorthDorset"]
        return {
            "area_specific_seasonal_cycle": area_specific_cycle,
            "omitted_month": omit_month,
            "n_months_per_area": nm_k,
            "n_decembers_included": int(np.sum(is_dec[keep_mask])),
            "nb2_alpha": glm_s["negative_binomial"]["alpha_dispersion"],
            "p_overdispersion": glm_s["negative_binomial"]["p_overdispersion"],
            "december_interaction_irr": nb_dec["irr"],
            "december_interaction_ci95": nb_dec["irr_ci95"],
            "december_interaction_p": nb_dec["p_wald"],
            "trend_interaction_irr": nb_tr["irr"],
            "trend_interaction_p": nb_tr["p_wald"],
        }

    dec_months = [r["month"] for r in monthly_rows if r["month_num"] == 12]
    poole_nd_dec_sensitivity = {
        "n_decembers_total": len(dec_months),
        "december_months": dec_months,
        "shared_cycle_all_36m": fit_poole_nd_dec_sensitivity(False, None),
        "area_specific_cycle_all_36m": fit_poole_nd_dec_sensitivity(True, None),
        "shared_cycle_lodo": {dm: fit_poole_nd_dec_sensitivity(False, dm) for dm in dec_months},
        "area_specific_cycle_lodo": {dm: fit_poole_nd_dec_sensitivity(True, dm) for dm in dec_months},
        "interpretation": (
            "Fragile across seasonal specifications and limited to only 3 Decembers: "
            "shared-cycle p=0.0403 weakens to p=0.1165 with area-specific seasonal harmonics and "
            "p=0.0652–0.1273 under leave-one-December-out checks. Do not treat as an established regional December effect."
        ),
    }

    # Also check Dorset Council standalone December indicator under Leave-One-December-Out
    dc_lodo = {}
    for dm in dec_months:
        km = np.array([r["month"] != dm for r in monthly_rows], dtype=bool)
        y_dc = np.array([float(r["dorset_council_total"]) for r in monthly_rows])[km]
        X_dc = np.column_stack([np.ones(int(np.sum(km))), t_yr[km], cos1[km], sin1[km], is_dec[km]])
        g_dc = fit_poisson_nb_glm(y_dc, X_dc, cols_full)
        c_dc = g_dc["negative_binomial"]["coefs"]["december_indicator"]
        dc_lodo[dm] = {"irr": c_dc["irr"], "ci95": c_dc["irr_ci95"], "p_wald": c_dc["p_wald"]}

    # --- Like-for-like June–October annual totals (avoids seasonal mismatch of Jun-Oct vs Sep-Dec!) ---
    like_for_like_jun_oct = {}
    for col in ["poole_total", "poole_south", "poole_north", "dorset_total", "bcp_total", "north_dorset_total"]:
        tots = {
            str(yr): int(sum(r[col] for r in monthly_rows if 6 <= r["month_num"] <= 10 and r["year"] == yr))
            for yr in (2024, 2025, 2026)
        }
        v24, v25, v26 = tots["2024"], tots["2025"], tots["2026"]
        like_for_like_jun_oct[col] = {
            "jun_oct_2024": v24,
            "jun_oct_2025": v25,
            "jun_oct_2026": v26,
            "pct_change_2026_vs_2025_yoy": round(100.0 * (v26 / v25 - 1.0), 1) if v25 > 0 else None,
            "pct_change_2026_vs_2024": round(100.0 * (v26 / v24 - 1.0), 1) if v24 > 0 else None,
        }

    return {
        "available": True,
        "period": "2023-11 to 2026-10 (36 months, official Police.uk API)",
        "parsed_series_count": len(models),
        "models": models,
        "area_interaction_tests": area_contrasts,
        "poole_vs_north_dorset_december_sensitivity": poole_nd_dec_sensitivity,
        "dorset_council_december_lodo": dc_lodo,
        "like_for_like_jun_oct_totals": like_for_like_jun_oct,
        "outcomes_36m": raw.get("police_uk_outcomes_36m"),
    }


def analyze_optional_expansion(data: dict[str, Any]) -> dict[str, Any]:
    """
    Cleanly separated sensitivity pass using data/deep_analysis/corpus_expansion_public.json.
    Strictly preserves frozen 79 Primary / 99 Broad baseline separately from:
      - Expanded Five-County Primary Sensitivity (79 + 2 Tier 1a Primary-eligible = 81)
      - Expanded Five-County Broad Sensitivity (99 + 3 Tier 1a Individual = 102)
      - Extended Regional Broad + Bordering Individual (99 + 3 + 2 Tier 2 Individual = 104)
    """
    path = DEEP_DATA / "corpus_expansion_public.json"
    if not path.exists():
        path = DEEP_DATA / "corpus_expansion.json"
    if not path.exists():
        return {"available": False, "note": "corpus_expansion_public.json not present; frozen 79 Primary / 99 Broad baseline only."}

    raw = json.loads(path.read_text(encoding="utf-8"))
    records = raw.get("new_records") or []
    if not isinstance(records, list):
        return {"available": True, "n_new_records": 0, "note": "unrecognized_schema"}

    five_counties = {"Dorset", "Hampshire", "Wiltshire", "Devon", "Somerset"}
    parsed = []
    for r in records:
        if not isinstance(r, dict):
            continue
        start_s = r.get("start")
        end_s = r.get("end") or start_s
        if not start_s or not re.match(r"^\d{4}-\d{2}-\d{2}$", str(start_s)):
            continue
        sd = dt.date.fromisoformat(str(start_s)[:10])
        ed = dt.date.fromisoformat(str(end_s)[:10]) if end_s and re.match(r"^\d{4}-\d{2}-\d{2}$", str(end_s)) else sd
        if ed < sd:
            ed = sd
        lat = r.get("lat")
        lon = r.get("lon")
        if lat is None or lon is None:
            continue
        tags = r.get("tags") or []
        elig = str(r.get("sensitivity_cohort_eligibility") or "")
        parsed.append({
            "id": r["id"],
            "county": r.get("county", "External"),
            "town": r.get("town", ""),
            "start": sd.isoformat(),
            "end": ed.isoformat(),
            "start_date": sd,
            "end_date": ed,
            "a": (sd - STUDY_START).days,
            "b": (ed - STUDY_START).days,
            "mid": 0.5 * ((sd - STUDY_START).days + (ed - STUDY_START).days),
            "window": (ed - sd).days,
            "year": sd.year,
            "month": sd.month,
            "lat": float(lat),
            "lon": float(lon),
            "site": r.get("site") or "Unclear",
            "kind": r.get("kind") or "Individual",
            "tags": tags,
            "traits": r.get("traits") or [f"{tg} / taken" for tg in tags],
            "features": r.get("features") or {tg: "Reported stolen" for tg in tags},
            "time": r.get("time") or "",
            "inclusion_tier": r.get("inclusion_tier", ""),
            "eligibility": elig,
            "in_five_counties": r.get("county") in five_counties,
            "sources": r.get("sources") or [{"url": f"exp://{r['id']}"}],
        })

    new_prim_5c = [r for r in parsed if r["eligibility"] == "eligible_five_county_primary_sensitivity"]
    new_broad_5c = [r for r in parsed if r["eligibility"] in ("eligible_five_county_primary_sensitivity", "eligible_five_county_broad_sensitivity_only")]
    new_border_indiv = [r for r in parsed if r["eligibility"] == "eligible_bordering_county_sensitivity" and r["kind"] == "Individual"]
    new_context_5c = [r for r in parsed if r["inclusion_tier"] == "tier_1b_five_county_context_2025_2026"]

    sens_prim = data["primary"] + new_prim_5c
    sens_broad = data["broad"] + new_broad_5c
    sens_broad_border = data["broad"] + new_broad_5c + new_border_indiv

    out: dict[str, Any] = {
        "available": True,
        "counts": {
            "raw_new_records": len(records),
            "tier1a_primary_added": len(new_prim_5c),
            "tier1a_primary_ids": [r["id"] for r in new_prim_5c],
            "tier1a_broad_added": len(new_broad_5c),
            "tier1a_broad_ids": [r["id"] for r in new_broad_5c],
            "tier2_bordering_individual_added": len(new_border_indiv),
            "tier2_bordering_individual_ids": [r["id"] for r in new_border_indiv],
            "tier1b_five_county_context_count": len(new_context_5c),
            "expanded_primary_n": len(sens_prim),
            "expanded_broad_5c_n": len(sens_broad),
            "expanded_broad_plus_bordering_n": len(sens_broad_border),
        },
        "audit_updates_count": len(raw.get("audit_updates_on_frozen_records") or []),
        "ocg_convictions_count": len(raw.get("ocg_convictions") or []),
    }

    s_cuts = [5, 10, 15, 20, 30, 50, 75]
    t_cuts = [7, 14, 30, 60, 90, 180]
    if new_prim_5c:
        out["expanded_primary_81"] = {
            "knox_max_strat": knox_matrix_test(sens_prim, s_cuts, t_cuts, gap_mode="max", stratified=True, n_perm=5000, seed=SEED + 801),
            "knox_max_pooled": knox_matrix_test(sens_prim, s_cuts, t_cuts, gap_mode="max", stratified=False, n_perm=5000, seed=SEED + 802),
            "seasonality": analyze_calendar_seasonality(sens_prim, "Expanded Primary (81)", STUDY_START, STUDY_END, seed=SEED + 803),
            "circadian": analyze_circadian_cohort(sens_prim, "Expanded Primary (81)", n_mc=5000, seed=SEED + 804),
            "point_process": strip_plot_caches(fit_point_processes(sens_prim, "Expanded Primary (81)", n_boot_lrt=300, seed=SEED + 805)),
        }
    if new_broad_5c:
        out["expanded_broad_102"] = {
            "knox_max_strat": knox_matrix_test(sens_broad, s_cuts, t_cuts, gap_mode="max", stratified=True, n_perm=5000, seed=SEED + 811),
            "seasonality": analyze_calendar_seasonality(sens_broad, "Expanded Broad 5-County (102)", STUDY_START, STUDY_END, seed=SEED + 812),
            "circadian": analyze_circadian_cohort(sens_broad, "Expanded Broad 5-County (102)", n_mc=5000, seed=SEED + 813),
            "point_process": strip_plot_caches(fit_point_processes(sens_broad, "Expanded Broad 5-County (102)", n_boot_lrt=300, seed=SEED + 814)),
        }
    if new_border_indiv:
        out["expanded_broad_plus_bordering_104"] = {
            "knox_max_strat": knox_matrix_test(sens_broad_border, s_cuts, t_cuts, gap_mode="max", stratified=True, n_perm=5000, seed=SEED + 821),
            "seasonality": analyze_calendar_seasonality(sens_broad_border, "Expanded Broad + Bordering (104)", STUDY_START, STUDY_END, seed=SEED + 822),
            "circadian": analyze_circadian_cohort(sens_broad_border, "Expanded Broad + Bordering (104)", n_mc=5000, seed=SEED + 823),
        }
    return out


def run_pillar4_point_processes(data: dict[str, Any]) -> dict[str, Any]:
    primary = data["primary"]
    one_src = data["one_per_source"]
    broad = data["broad"]
    prim_watch = [r for r in primary if "watch" in r["tags"]]
    prim_safe = [r for r in primary if "safe" in r["tags"]]
    dorset_prim = [r for r in primary if r["county"] == "Dorset"]

    pp_prim = fit_point_processes(primary, "Primary (79)", n_boot_lrt=500, seed=SEED + 601)
    pp_one = fit_point_processes(one_src, "Primary One-Per-Source", n_boot_lrt=500, seed=SEED + 602)
    pp_broad = fit_point_processes(broad, "Broad (99)", n_boot_lrt=500, seed=SEED + 603)
    pp_watch = fit_point_processes(prim_watch, "Primary Watch (48)", n_boot_lrt=300, seed=SEED + 604)
    pp_safe = fit_point_processes(prim_safe, "Primary Safe (30)", n_boot_lrt=300, seed=SEED + 605)
    pp_dor = fit_point_processes(dorset_prim, "Dorset Primary (21)", n_boot_lrt=300, seed=SEED + 606)

    # Forces.json official 5-year annual burglary rate trend check
    forces = data["obs"]["forces"]
    force_trends = []
    years_5 = np.arange(5, dtype=float)
    for f in forces:
        rates = np.array(f["rates"], dtype=float)
        slope, intercept, r_val, p_val, _ = stats.linregress(years_5, rates)
        force_trends.append({
            "force": f["name"],
            "rates_5yr": f["rates"],
            "pct_change_5yr": round(100.0 * (rates[-1] - rates[0]) / rates[0], 1),
            "slope_per_yr": round(float(slope), 3),
            "r": round(float(r_val), 3),
            "p_linear": round(float(p_val), 4),
            "monthsToJune26": f["monthsToJune26"],
        })

    police_uk = analyze_optional_police_uk()
    expansion = analyze_optional_expansion(data)

    return {
        "point_process_models": {
            "primary_all": pp_prim,
            "primary_one_per_source": pp_one,
            "broad_all": pp_broad,
            "primary_watch": pp_watch,
            "primary_safe": pp_safe,
            "dorset_primary": pp_dor,
        },
        "forces_annual_rate_trends": force_trends,
        "police_uk_volume_glm": police_uk,
        "expanded_corpus_sensitivity": expansion,
    }


# =============================================================================
# PUBLICATION-GRADE 300-DPI FIGURES (4 FIGURES)
# =============================================================================

def set_pub_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.dpi": 300,
    })


def make_fig1_spatial_corridors(data: dict[str, Any], p1: dict[str, Any]) -> None:
    set_pub_style()
    primary = data["primary"]
    broad = data["broad"]
    broad_only = [r for r in broad if r["scope"] == "Broad only"]
    ref = data["ref"]

    fig = plt.figure(figsize=(16.5, 8.2), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.55, 1.0], height_ratios=[1.0, 1.05], wspace=0.25, hspace=0.34)
    ax_map = fig.add_subplot(gs[:, 0])
    ax_err = fig.add_subplot(gs[0, 1])
    ax_hw = fig.add_subplot(gs[1, 1])

    # --- LEFT PANEL: Geodesic Map + KDE + Road Corridors + SDE ---
    poly_lon = [p[0] for p in STUDY_LAND_POLYGON_LONLAT]
    poly_lat = [p[1] for p in STUDY_LAND_POLYGON_LONLAT]
    ax_map.set_facecolor("#EAF2F8")
    ax_map.fill(poly_lon, poly_lat, color="#F8F9FA", edgecolor="#7F8C8D", linewidth=1.1, zorder=1)

    # Exact geodesic KDE (20 km bandwidth on local projection, mapped back to lon/lat)
    lats_p = np.array([r["lat"] for r in primary])
    lons_p = np.array([r["lon"] for r in primary])
    xp, yp = project_local_km(lats_p, lons_p, lat0=50.95, lon0=-2.20)

    glon = np.linspace(-4.55, -0.60, 180)
    glat = np.linspace(50.20, 51.70, 140)
    LON, LAT = np.meshgrid(glon, glat)
    GX, GY = project_local_km(LAT, LON, lat0=50.95, lon0=-2.20)
    kde = KernelDensity(bandwidth=22.0, kernel="gaussian").fit(np.column_stack([xp, yp]))
    Z = np.exp(kde.score_samples(np.column_stack([GX.ravel(), GY.ravel()]))).reshape(LON.shape)
    Z = Z / Z.max()
    # Mask KDE outside land polygon
    land_mask = np.array([[point_in_polygon(float(LON[i, j]), float(LAT[i, j]), STUDY_LAND_POLYGON_LONLAT)
                           for j in range(LON.shape[1])] for i in range(LON.shape[0])])
    Z_masked = np.ma.masked_where(~land_mask | (Z < 0.10), Z)
    cf = ax_map.contourf(LON, LAT, Z_masked, levels=np.linspace(0.10, 1.0, 9), cmap="YlGnBu", alpha=0.38, zorder=2)
    ax_map.contour(LON, LAT, Z_masked, levels=[0.25, 0.50, 0.75], colors="#1B4F72", linewidths=0.7, alpha=0.55, zorder=2)

    # Secondary highways (subtle)
    for hname, pts in SECONDARY_HIGHWAYS.items():
        ax_map.plot([p[1] for p in pts], [p[0] for p in pts], color="#AEB6BF", linewidth=1.1, linestyle="--", alpha=0.75, zorder=3)

    # Primary arterial highways with crisp styling
    hw_styles = {
        "A31": ("#C0392B", 2.1, "-"),
        "A35": ("#D35400", 2.0, "-"),
        "A338": ("#8E44AD", 1.7, "-."),
        "M27": ("#1F618D", 2.3, "-"),
        "M3": ("#2980B9", 2.3, "-"),
        "A303": ("#117A65", 2.0, "-"),
        "M5": ("#5D6D7E", 2.2, "-"),
    }
    hw_label_pos = {
        "A31": (-1.65, 50.89, 18),
        "A35": (-2.60, 50.70, -5),
        "A338": (-1.70, 51.20, 72),
        "M27": (-1.16, 50.89, -8),
        "M3": (-1.14, 51.21, 35),
        "A303": (-2.42, 51.09, 10),
        "M5": (-3.14, 51.05, 55),
    }
    for hname, pts in HIGHWAYS.items():
        col, lw, ls = hw_styles[hname]
        ax_map.plot([p[1] for p in pts], [p[0] for p in pts], color=col, linewidth=lw, linestyle=ls, alpha=0.88, zorder=4)
        lx, ly, rot = hw_label_pos[hname]
        ax_map.text(lx, ly, hname, fontsize=7.5, fontweight="bold", color=col, rotation=rot,
                    bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=col, lw=0.6, alpha=0.88), zorder=8)

    # County names (subtle background labels)
    for cname, clon, clat in COUNTY_LABELS:
        ax_map.text(clon, clat, cname, fontsize=8.5, fontweight="bold", color="#5D6D7E", alpha=0.52, ha="center", zorder=3)

    # Standard Deviational Ellipse (1 sigma) of Primary incidents
    sde = p1["directional_anisotropy"]["sde"]["primary_all"]
    theta_e = np.linspace(0, 2 * math.pi, 200)
    # Bearing is clockwise from North -> math angle from East is 90 - bearing
    ang_rad = math.radians(90.0 - sde["principal_bearing_deg_from_north"])
    ex = sde["sigma_major_km"] * np.cos(theta_e)
    ey = sde["sigma_minor_km"] * np.sin(theta_e)
    rx = ex * math.cos(ang_rad) - ey * math.sin(ang_rad)
    ry = ex * math.sin(ang_rad) + ey * math.cos(ang_rad)
    ell_lat = sde["centroid_lat"] + ry / (EARTH_RADIUS_KM * math.pi / 180.0)
    ell_lon = sde["centroid_lon"] + rx / (EARTH_RADIUS_KM * math.pi / 180.0 * math.cos(math.radians(sde["centroid_lat"])))
    ax_map.plot(ell_lon, ell_lat, color="#2C3E50", linewidth=1.6, linestyle=":", zorder=5, label=f"1σ SDE (axis {sde['principal_bearing_deg_from_north']}°, ratio {sde['anisotropy_ratio']:.2f})")

    # Plot incidents with slight deterministic spiral jitter for stacked towns so counts are visible
    def cat_color(r: dict[str, Any]) -> tuple[str, str]:
        tags = set(r["tags"])
        if "medal" in tags:
            return "#8E44AD", "Medal (± watch/safe)"
        if "grinder" in tags:
            return "#E67E22", "Angle grinder"
        if "watch" in tags and "safe" in tags:
            return "#16A085", "Watch + Safe"
        if "watch" in tags:
            return "#2471A3", "Watch"
        return "#C0392B", "Safe"

    town_seen: dict[tuple[float, float], int] = collections.Counter()
    for r in broad_only:
        key = (round(r["lat"], 3), round(r["lon"], 3))
        idx_j = town_seen[key]
        town_seen[key] += 1
        jit_r = 0.012 * math.sqrt(idx_j)
        jit_a = idx_j * 2.39996
        ax_map.scatter(
            r["lon"] + jit_r * math.cos(jit_a) * 1.4, r["lat"] + jit_r * math.sin(jit_a),
            marker="^", s=34, facecolors="none", edgecolors="#566573", linewidths=1.0, zorder=6,
        )

    for r in primary:
        key = (round(r["lat"], 3), round(r["lon"], 3))
        idx_j = town_seen[key]
        town_seen[key] += 1
        jit_r = 0.014 * math.sqrt(idx_j)
        jit_a = idx_j * 2.39996
        col, _ = cat_color(r)
        ax_map.scatter(
            r["lon"] + jit_r * math.cos(jit_a) * 1.4, r["lat"] + jit_r * math.sin(jit_a),
            marker="o", s=46 if "medal" not in r["tags"] else 70,
            color=col, edgecolors="white", linewidths=0.7, alpha=0.92, zorder=7,
        )

    # Highlight Reference Case DOR-15 (Poole area)
    ax_map.scatter(ref["lon"], ref["lat"], marker="*", s=290, color="#F1C40F", edgecolors="#922B21", linewidths=1.3, zorder=10)

    # Clean non-overlapping town callouts with leader arrows
    callouts = [
        ("DOR-15 (Poole area)\n22–23 Dec 2026 [Ref]", (ref["lon"], ref["lat"]), (-2.28, 50.45), "#922B21", True),
        ("Stalbridge\n(DOR-H18/08/14)", (-2.38, 50.96), (-2.80, 50.97), "#2C3E50", False),
        ("West Moors", (-1.88, 50.82), (-2.12, 51.01), "#2C3E50", False),
        ("Southampton", (-1.40, 50.91), (-1.46, 50.61), "#2C3E50", False),
        ("Farnborough\n(FA series)", (-0.75, 51.29), (-1.10, 51.48), "#2C3E50", False),
        ("Plymouth\n(PY cluster)", (-4.14, 50.38), (-4.05, 50.25), "#2C3E50", False),
        ("Exeter", (-3.53, 50.72), (-3.85, 50.60), "#2C3E50", False),
        ("Swindon", (-1.78, 51.56), (-1.42, 51.61), "#2C3E50", False),
    ]
    for txt, xy, xytext, col, bold in callouts:
        ax_map.annotate(
            txt, xy=xy, xytext=xytext,
            fontsize=7.6 if not bold else 8.2, fontweight="bold" if bold else "normal", color=col,
            ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="#FEF9E7" if bold else "white", ec=col, lw=1.0 if bold else 0.65, alpha=0.95),
            arrowprops=dict(arrowstyle="->", color=col, lw=0.9, shrinkA=2, shrinkB=4),
            zorder=11,
        )

    legend_handles = [
        Line2D([0], [0], marker="*", color="w", markerfacecolor="#F1C40F", markeredgecolor="#922B21", markersize=11, label="DOR-15 Reference (Poole)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#2471A3", markersize=7, label="Watch (Primary)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#C0392B", markersize=7, label="Safe (Primary)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#16A085", markersize=7, label="Watch + Safe (Primary)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#8E44AD", markersize=8, label="Medal ± Watch/Safe"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="none", markeredgecolor="#566573", markersize=6.5, label="Broad-only (n=20)"),
        Line2D([0], [0], color="#2C3E50", lw=1.6, ls=":", label=f"1σ SDE (axis {sde['principal_bearing_deg_from_north']}°, ratio {sde['anisotropy_ratio']:.2f})"),
    ]
    ax_map.legend(handles=legend_handles, loc="upper left", frameon=True, facecolor="white", framealpha=0.93, fontsize=7.6)
    ax_map.set_xlim(-4.52, -0.62)
    ax_map.set_ylim(50.18, 51.68)
    ax_map.set_xlabel("Longitude (°W)")
    ax_map.set_ylabel("Latitude (°N)")
    ax_map.set_title("A. Exact Geodesic Distribution, Major Arterial Corridors & KDE (Frozen: 79 Primary / 99 Broad)", pad=8)
    ax_map.grid(True, linestyle=":", alpha=0.35, color="#7F8C8D")

    # --- TOP-RIGHT PANEL: 10 km Grid vs Exact Haversine Audit ---
    coords_b = np.array([[r["lat"], r["lon"]] for r in broad], dtype=float)
    grids_b = np.array([r["grid"] for r in broad], dtype=float)
    iu, ju = np.triu_indices(len(broad), 1)
    d_geo_b = haversine_matrix(coords_b)[iu, ju]
    d_grd_b = cdist(grids_b, grids_b)[iu, ju]
    errs = d_grd_b - d_geo_b

    ax_err.hist(errs, bins=35, color="#2E86C1", alpha=0.78, edgecolor="white", linewidth=0.5)
    ax_err.axvline(0.0, color="#17202A", linewidth=1.2, linestyle="--")
    ax_err.axvline(float(np.mean(errs)), color="#C0392B", linewidth=1.3, linestyle="-", label=f"Mean bias: {np.mean(errs):+.2f} km")
    ba = p1["grid_vs_exact_audit"]["broad_4851_pairs"]
    ra = p1["grid_vs_exact_audit"]["reference_99_pairs"]
    rc20 = ba["boundary_reclassification"]["20"]["total_reclassified"]
    rc30 = ba["boundary_reclassification"]["30"]["total_reclassified"]
    rc50 = ba["boundary_reclassification"]["50"]["total_reclassified"]
    r_rc30 = ra["boundary_reclassification"]["30"]["total_reclassified"]
    box_txt = (
        f"4,851 Broad Historical Pairs:\n"
        f"  MAE = {ba['mae_km']:.2f} km | RMSE = {ba['rmse_km']:.2f} km\n"
        f"  Max |err| = {ba['max_abs_err_km']:.2f} km\n"
        f"Boundary Reclassifications (Grid vs Exact):\n"
        f"  20 km: {rc20} pairs | 30 km: {rc30} pairs | 50 km: {rc50} pairs\n"
        f"  99 DOR-15 Ref pairs @30 km: {r_rc30} flipped\n"
        f"Strict 30km/90d screen: {p1['grid_vs_exact_audit']['strict_screen_30km_90d_recheck']['primary_30km_90d_grid']} (grid) → "
        f"{p1['grid_vs_exact_audit']['strict_screen_30km_90d_recheck']['primary_30km_90d_exact_haversine']} (exact)"
    )
    ax_err.text(0.03, 0.96, box_txt, transform=ax_err.transAxes, va="top", ha="left", fontsize=7.6,
                bbox=dict(boxstyle="round,pad=0.35", fc="#FDFEFE", ec="#BDC3C7", lw=0.8, alpha=0.95))
    ax_err.set_xlabel("Grid Distance − Exact Haversine Distance (km)")
    ax_err.set_ylabel("Historical Pair Count")
    ax_err.set_ylim(0, 415)
    ax_err.set_title("B. 10 km Integer Grid Distance Error Audit (n = 4,851 pairs)", pad=8)
    ax_err.legend(loc="upper right", frameon=True, fontsize=7.8)
    ax_err.grid(axis="y", linestyle=":", alpha=0.4)

    # --- BOTTOM-RIGHT PANEL: Highway Corridor Proximity by Category ---
    hw_data = [
        ("Watch\n(Prim, n=48)", [r["min_highway_km"] for r in primary if "watch" in r["tags"]], "#2471A3"),
        ("Safe\n(Prim, n=30)", [r["min_highway_km"] for r in primary if "safe" in r["tags"]], "#C0392B"),
        ("Medal\n(Prim, n=6)", [r["min_highway_km"] for r in primary if "medal" in r["tags"]], "#8E44AD"),
        ("Grinder\n(Brd, n=5)", [r["min_highway_km"] for r in broad if "grinder" in r["tags"]], "#E67E22"),
        ("Home\n(Prim, n=54)", [r["min_highway_km"] for r in primary if r["site"] == "Home"], "#16A085"),
        ("Business\n(Prim, n=13)", [r["min_highway_km"] for r in primary if r["site"] == "Business"], "#7F8C8D"),
    ]
    positions = np.arange(len(hw_data))
    bp = ax_hw.boxplot(
        [d[1] for d in hw_data], positions=positions, widths=0.50, patch_artist=True,
        showfliers=False, medianprops=dict(color="#17202A", linewidth=1.6),
    )
    for patch, (_, _, col) in zip(bp["boxes"], hw_data):
        patch.set_facecolor(col)
        patch.set_alpha(0.35)
        patch.set_edgecolor(col)

    rng_p = np.random.default_rng(SEED)
    for idx_d, (_, vals, col) in enumerate(hw_data):
        jit = rng_p.uniform(-0.14, 0.14, size=len(vals))
        ax_hw.scatter(idx_d + jit, vals, s=16, color=col, alpha=0.80, edgecolors="white", linewidths=0.3, zorder=4)

    null_med = p1["highway_corridor_proximity"]["land_uniform_five_county_null_10k"]["median_km"]
    ax_hw.axhline(null_med, color="#34495E", linestyle="--", linewidth=1.2, label=f"5-County Land-Uniform Null Median ({null_med:.1f} km)*")
    ax_hw.axhline(ref["min_highway_km"], color="#D4AC0D", linestyle="-.", linewidth=1.3, label=f"DOR-15 Poole ({ref['min_highway_km']:.1f} km to {ref['nearest_highway']})")

    kw = p1["highway_corridor_proximity"]["kruskal_wallis_disjoint_loot"]
    kw10 = p1["highway_corridor_proximity"]["extended_10_highway_sensitivity"]["kruskal_wallis_disjoint_loot"]
    ax_hw.text(
        0.02, 0.97,
        f"7-hwy KW: H={kw['H']:.2f}, p={kw['p_value']:.3f}\n"
        f"+A38/A350/M4: H={kw10['H']:.2f}, p={kw10['p_value']:.3f}\n"
        f"*Land null confounded by urban corridors",
        transform=ax_hw.transAxes, va="top", ha="left", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#BDC3C7", alpha=0.94),
    )
    ax_hw.set_xticks(positions)
    ax_hw.set_xticklabels([d[0] for d in hw_data], fontsize=7.8)
    ax_hw.set_ylabel("Distance to Nearest Trunk Road (km)")
    ax_hw.set_ylim(-1.5, 76.0)
    ax_hw.set_title("C. Arterial Trunk Road Proximity (A31/A35/A338/M27/M3/A303/M5)", pad=8)
    ax_hw.legend(loc="upper right", fontsize=7.1, frameon=True, facecolor="white", framealpha=0.94)
    ax_hw.grid(axis="y", linestyle=":", alpha=0.4)

    fig.suptitle("Five-County Burglary Spatial Forensics: Geodesic Corridors, Grid Precision Audit & Trunk-Road Proximity",
                 fontsize=13, fontweight="bold", y=0.985)
    fig.subplots_adjust(left=0.045, right=0.985, top=0.92, bottom=0.075)
    fig.savefig(FIGS_OUT / "fig_spatial_corridors.png", dpi=300)
    plt.close(fig)


def make_fig2_knox_spacetime(p2: dict[str, Any]) -> None:
    set_pub_style()
    fig, axes = plt.subplots(2, 2, figsize=(16.2, 10.8), dpi=300)
    ax_k1, ax_k2, ax_dig, ax_nr = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    def plot_knox_panel(ax: plt.Axes, knox_dict: dict[str, Any], title: str) -> None:
        scuts = knox_dict["spatial_cutoffs_km"]
        tcuts = knox_dict["temporal_cutoffs_days"]
        S, T = len(scuts), len(tcuts)
        oe_mat = np.full((S, T), 1.0)
        obs_mat = np.zeros((S, T), dtype=int)
        p_mat = np.ones((S, T))
        q_mat = np.ones((S, T))
        h_mat = np.ones((S, T))
        for c in knox_dict["cells"]:
            si = scuts.index(c["s_km"])
            ti = tcuts.index(c["t_days"])
            oe_mat[si, ti] = c["excess_ratio"] if c["excess_ratio"] is not None else 1.0
            obs_mat[si, ti] = c["observed"]
            p_mat[si, ti] = c["p_raw"]
            q_mat[si, ti] = c["q_bh_fdr"]
            h_mat[si, ti] = c["p_holm"]

        # Log2 excess ratio for symmetric diverging colormap centered at O/E = 1.0
        val_mat = np.log2(np.clip(oe_mat, 0.25, 4.0))
        im = ax.imshow(val_mat, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
        for si in range(S):
            for ti in range(T):
                oe = oe_mat[si, ti]
                o = obs_mat[si, ti]
                q = q_mat[si, ti]
                pr = p_mat[si, ti]
                ph = h_mat[si, ti]
                sig = "‡" if ph < 0.05 else ("†" if q < 0.05 else ("*" if pr < 0.05 else ""))
                txt_col = "white" if abs(val_mat[si, ti]) > 0.85 else "#17202A"
                ax.text(
                    ti, si, f"{oe:.2f}×{sig}\n(n={o}, q={q:.2f})",
                    ha="center", va="center", fontsize=7.4, fontweight="bold" if q < 0.05 else "normal", color=txt_col,
                )
        ax.set_xticks(range(T))
        ax.set_xticklabels([f"≤{t}d" for t in tcuts])
        ax.set_yticks(range(S))
        ax.set_yticklabels([f"≤{s} km" for s in scuts])
        ax.set_xlabel("Maximum Temporal Separation (max-gap)")
        ax.set_ylabel("Exact Haversine Distance Cutoff")
        omn = knox_dict["global_max_z_omnibus"]
        ax.set_title(f"{title}\nOmnibus max-Z={omn['max_z_obs']:.2f} (p={omn['p_omnibus']:.4f}) | *p<.05, †FDR q<.05, ‡Holm p<.05", fontsize=9.8, pad=8)
        cbar = fig.colorbar(im, ax=ax, fraction=0.042, pad=0.025)
        cbar.set_ticks([-1.5, -1.0, 0.0, 1.0, 1.5])
        cbar.set_ticklabels(["0.35×", "0.5×", "1.0×", "2.0×", "2.8×"])
        cbar.set_label("Excess Ratio (O/E)", fontsize=8.2)

    plot_knox_panel(ax_k1, p2["knox_matrices"]["primary_all_max_strat"], "A. Knox Matrix: Primary All (n=79), Stratified County×Year Null")
    plot_knox_panel(ax_k2, p2["knox_matrices"]["primary_strict_max_strat"], "B. Knox Matrix: Same Premises Type + Shared-Role (n=79), Stratified Null")

    # --- BOTTOM-LEFT: Diggle Space-Time D_0(s, t) with 95% Simulation Envelopes ---
    dig = p2["diggle_k_function"]["primary_stratified"]
    s_grid = dig["s_grid_km"]
    t_styles = [
        ("14", "#C0392B", "o-", "t ≤ 14 days"),
        ("30", "#D35400", "s-", "t ≤ 30 days"),
        ("90", "#2471A3", "^-", "t ≤ 90 days"),
    ]
    ax_dig.axhline(0.0, color="#17202A", linewidth=1.0, linestyle="--")
    for t_key, col, fmt, lbl in t_styles:
        c = dig["curves_by_t"][t_key]
        ax_dig.fill_between(s_grid, c["D0_env_lo95"], c["D0_env_hi95"], color=col, alpha=0.11)
        ax_dig.plot(s_grid, c["D0_env_hi95"], color=col, linewidth=0.8, linestyle=":", alpha=0.75)
        ax_dig.plot(s_grid, c["D0_obs"], fmt, color=col, linewidth=1.9, markersize=4.8, label=f"{lbl} (observed vs 95% envelope)")

    # Overlay One-Per-Source t<=30 curve for transparency
    dig_one = p2["diggle_k_function"]["one_per_source_stratified"]["curves_by_t"]["30"]
    ax_dig.plot(s_grid, dig_one["D0_obs"], "D--", color="#117A65", linewidth=1.4, markersize=4.2, alpha=0.85, label="t ≤ 30d (One-per-source dedup)")

    g_sum = dig["global_sum_z"]
    g_max = dig["global_max_z"]
    ax_dig.text(
        0.97, 0.96,
        f"Diggle D₀(s,t) Global Tests (1,000 strat. perms):\n"
        f"  ΣZ = {g_sum['stat']:.2f} (p = {g_sum['p_value']:.4f})\n"
        f"  max Z = {g_max['stat']:.2f} (p = {g_max['p_value']:.4f})\n"
        f"Dotted lines = 95% pointwise null upper envelopes",
        transform=ax_dig.transAxes, ha="right", va="top", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#BDC3C7", alpha=0.94),
    )
    ax_dig.set_xlabel("Spatial Bandwidth s (km, Exact Haversine)")
    ax_dig.set_ylabel("Relative Space-Time Excess  D₀(s, t) = K_ST/(K_S·K_T) − 1")
    ax_dig.set_title("C. Space-Time Ripley's K / Diggle D₀(s, t) Function (Primary, Stratified Null)", fontsize=10.2, pad=8)
    ax_dig.legend(loc="lower right", frameon=True, fontsize=7.5, facecolor="white", framealpha=0.92)
    ax_dig.grid(True, linestyle=":", alpha=0.4)

    # --- BOTTOM-RIGHT: Near-Repeat Victimization Decay Matrix (Disjoint Space x Time Rings) ---
    nr = p2["near_repeat_decay"]["primary_all_max_strat"]
    nr_one = p2["near_repeat_decay"]["primary_one_per_source_max_strat"]
    s_rings = nr["spatial_rings"]
    t_rings = nr["temporal_rings"]
    S_r, T_r = len(s_rings), len(t_rings)
    nr_oe = np.ones((S_r, T_r))
    nr_o = np.zeros((S_r, T_r), dtype=int)
    nr_p = np.ones((S_r, T_r))
    nr_q = np.ones((S_r, T_r))
    nr_one_oe = np.ones((S_r, T_r))

    for ring in nr["rings"]:
        si = s_rings.index(ring["s_ring"])
        ti = t_rings.index(ring["t_ring"])
        nr_oe[si, ti] = ring["excess_ratio"] if ring["excess_ratio"] is not None else 1.0
        nr_o[si, ti] = ring["observed"]
        nr_p[si, ti] = ring["p_raw"]
        nr_q[si, ti] = ring["q_bh_fdr"]
    for ring in nr_one["rings"]:
        si = s_rings.index(ring["s_ring"])
        ti = t_rings.index(ring["t_ring"])
        nr_one_oe[si, ti] = ring["excess_ratio"] if ring["excess_ratio"] is not None else 1.0

    val_nr = np.log2(np.clip(nr_oe, 0.25, 4.0))
    im_nr = ax_nr.imshow(val_nr, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
    for si in range(S_r):
        for ti in range(T_r):
            oe = nr_oe[si, ti]
            o = nr_o[si, ti]
            q = nr_q[si, ti]
            pr = nr_p[si, ti]
            oe_ded = nr_one_oe[si, ti]
            sig = "†" if q < 0.05 else ("*" if pr < 0.05 else "")
            txt_col = "white" if abs(val_nr[si, ti]) > 0.85 else "#17202A"
            ax_nr.text(
                ti, si, f"{oe:.2f}×{sig} (n={o})\np={pr:.3f}, q={q:.2f}\n[1/src: {oe_ded:.2f}×]",
                ha="center", va="center", fontsize=7.3, fontweight="bold" if q < 0.05 else "normal", color=txt_col,
            )
    ax_nr.set_xticks(range(T_r))
    ax_nr.set_xticklabels(t_rings)
    ax_nr.set_yticks(range(S_r))
    ax_nr.set_yticklabels(s_rings)
    ax_nr.set_xlabel("Disjoint Temporal Lag Ring (max-gap days)")
    ax_nr.set_ylabel("Disjoint Spatial Distance Ring (Haversine km)")
    ax_nr.set_title("D. Near-Repeat Victimization Decay Rings (Primary All vs [One-Per-Source Dedup])\nStratified County×Year Null (10,000 perms) | *p<.05, †BH-FDR q<.05", fontsize=9.8, pad=8)
    cbar2 = fig.colorbar(im_nr, ax=ax_nr, fraction=0.042, pad=0.025)
    cbar2.set_ticks([-1.5, -1.0, 0.0, 1.0, 1.5])
    cbar2.set_ticklabels(["0.35×", "0.5×", "1.0×", "2.0×", "2.8×"])
    cbar2.set_label("Excess Ratio (O/E)", fontsize=8.2)

    fig.suptitle("Multi-Scale Space-Time Interaction Diagnostics (Exact Geodesic Distances, Zero-Cherry-Picking FDR & Omnibus Controls)",
                 fontsize=13, fontweight="bold", y=0.985)
    fig.subplots_adjust(left=0.06, right=0.96, top=0.90, bottom=0.065, wspace=0.26, hspace=0.35)
    fig.savefig(FIGS_OUT / "fig_knox_spacetime_heatmap.png", dpi=300)
    plt.close(fig)


def make_fig3_circadian_twilight(p3: dict[str, Any]) -> None:
    set_pub_style()
    circ = p3["circadian_darkness"]["primary_all"]
    circ_homes = p3["circadian_darkness"]["primary_homes"]
    dor15 = p3["dor15_astronomical_alignment"]

    fig = plt.figure(figsize=(16.5, 6.4), dpi=300)
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.1, 1.15, 1.15], wspace=0.32)
    ax_pol = fig.add_subplot(gs[0, 0], projection="polar")
    ax_sun = fig.add_subplot(gs[0, 1])
    ax_reg = fig.add_subplot(gs[0, 2])

    # --- LEFT PANEL: 24-Hour Polar Clock Diagram + 22 Dec Poole Darkness + DOR-15 Arc ---
    ax_pol.set_theta_zero_location("N")
    ax_pol.set_theta_direction(-1)  # clockwise 00:00 top -> 06:00 right -> 12:00 bottom -> 18:00 left

    hourly_m = np.array(circ["hourly_mc_profile"]["mean_counts"])
    max_r = max(3.5, float(np.max(hourly_m)) * 1.28)
    theta_h = np.linspace(0, 2 * math.pi, 24, endpoint=False) + (math.pi / 24.0)
    width_h = 2 * math.pi / 24.0

    # Shade 22 Dec Poole astronomical night (sunset 16:05 -> sunrise 08:08) and civil dusk (16:44 -> 07:28)
    def min_to_rad(m: float) -> float:
        return 2.0 * math.pi * (m % 1440.0) / 1440.0

    # Astronomical night arc across midnight
    t_night_1 = np.linspace(min_to_rad(dor15["sunset_22dec_min"]), 2 * math.pi, 80)
    t_night_2 = np.linspace(0.0, min_to_rad(noaa_solar_times_local(dt.date(2026, 12, 23), dor15["lat"], dor15["lon"])["sunrise"]), 80)
    ax_pol.fill_between(t_night_1, 0, max_r, color="#1B2631", alpha=0.14, zorder=0, label="Poole 22 Dec Night (Sunset–Sunrise)")
    ax_pol.fill_between(t_night_2, 0, max_r, color="#1B2631", alpha=0.14, zorder=0)

    t_civ_1 = np.linspace(min_to_rad(dor15["civil_dusk_22dec_min"]), 2 * math.pi, 80)
    t_civ_2 = np.linspace(0.0, min_to_rad(noaa_solar_times_local(dt.date(2026, 12, 23), dor15["lat"], dor15["lon"])["civil_dawn"]), 80)
    ax_pol.fill_between(t_civ_1, 0, max_r, color="#1B2631", alpha=0.10, zorder=0)
    ax_pol.fill_between(t_civ_2, 0, max_r, color="#1B2631", alpha=0.10, zorder=0)

    # Hourly MC rose bars
    bars = ax_pol.bar(theta_h, hourly_m, width=width_h * 0.90, color="#2E86C1", edgecolor="white", linewidth=0.6, alpha=0.82, zorder=3, label="Primary MC Hourly Mean (n=40)")

    # Uniform expectation circle
    unif_r = circ["n_clock_eligible_lt24h"] / 24.0
    th_circ = np.linspace(0, 2 * math.pi, 200)
    ax_pol.plot(th_circ, np.full_like(th_circ, unif_r), color="#7F8C8D", linestyle="--", linewidth=1.1, zorder=4, label=f"Uniform Clock Null ({unif_r:.2f}/hr)")

    # Short-window (<=4h) midpoints plotted near rim
    short_mids = [min_to_rad(r["mid_min"]) for r in circ["short_4h_records"]]
    ax_pol.scatter(short_mids, np.full(len(short_mids), max_r * 0.87), s=22, color="#8E44AD", edgecolors="white", linewidths=0.4, zorder=6, label=f"Short windows ≤4h (n={len(short_mids)})")

    # DOR-15 window outer arc (16:00 -> 10:15 next day)
    t_dor1 = np.linspace(min_to_rad(960.0), 2 * math.pi, 100)
    t_dor2 = np.linspace(0.0, min_to_rad(615.0), 100)
    ax_pol.plot(t_dor1, np.full_like(t_dor1, max_r * 0.97), color="#C0392B", linewidth=4.0, solid_capstyle="butt", zorder=7, label="DOR-15 Window (16:00–10:15)")
    ax_pol.plot(t_dor2, np.full_like(t_dor2, max_r * 0.97), color="#C0392B", linewidth=4.0, solid_capstyle="butt", zorder=7)

    # Mark 22 Dec Poole sunset & civil dusk rays
    ax_pol.plot([min_to_rad(dor15["sunset_22dec_min"])] * 2, [0, max_r], color="#D35400", linewidth=1.4, linestyle="-", zorder=5)
    ax_pol.plot([min_to_rad(dor15["civil_dusk_22dec_min"])] * 2, [0, max_r], color="#6C3483", linewidth=1.2, linestyle=":", zorder=5)

    # Circular mean vector for short <=4h
    ray_s = circ["circular_tests"]["clock_time_short_le4h"]["rayleigh"]
    rao_s = circ["circular_tests"]["clock_time_short_le4h"]["rao_spacing"]
    kui_s = circ["circular_tests"]["clock_time_short_le4h"]["kuiper"]
    ax_pol.annotate(
        "", xy=(ray_s["mean_angle_rad"], ray_s["R_bar"] * max_r * 0.82), xytext=(0, 0),
        arrowprops=dict(arrowstyle="->", color="#922B21", lw=2.2), zorder=8,
    )

    ax_pol.set_xticks(np.linspace(0, 2 * math.pi, 8, endpoint=False))
    ax_pol.set_xticklabels(["00:00", "03:00", "06:00", "09:00", "12:00", "15:00", "18:00", "21:00"], fontsize=8.3, fontweight="bold")
    ax_pol.set_ylim(0, max_r * 1.04)
    ax_pol.set_yticklabels([])
    ax_pol.set_title(
        f"A. 24-Hour Clock & Dec 22 Twilight\n"
        f"Short ≤4h mean {ray_s['circular_mean_hhmm']} (R̄={ray_s['R_bar']:.2f}) | "
        f"Rayleigh p={ray_s['p_value']:.3f}, Kuiper p={kui_s['p_value']:.3f}",
        fontsize=8.9, pad=10,
    )
    ax_pol.legend(loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=2, fontsize=6.9, frameon=True)

    # --- CENTER PANEL: Sunset-Relative Hours Distribution (MC 95% Band) ---
    sr = circ["sunset_relative_mc_profile"]
    edges = np.array(sr["bin_edges_hr"])
    centers = edges[:-1] + 0.5
    means = np.array(sr["mean_counts"])
    lo95 = np.array(sr["lo95_counts"])
    hi95 = np.array(sr["hi95_counts"])

    ax_sun.axvspan(0.0, 0.65, color="#F39C12", alpha=0.22, label="Civil Twilight (~0 to +0.65h)")
    ax_sun.axvspan(0.65, 6.0, color="#1F618D", alpha=0.12, label="Post-Dusk Evening (+0.65h to +6h)")
    ax_sun.axvline(0.0, color="#D35400", linewidth=1.6, linestyle="-", label="Local Sunset (0h)")
    ax_sun.axvline(0.65, color="#6C3483", linewidth=1.2, linestyle=":", label="Civil Dusk (~+0.65h)")
    ax_sun.bar(centers, means, width=0.86, color="#2E86C1", alpha=0.78, edgecolor="white", linewidth=0.5, zorder=3)
    ax_sun.errorbar(centers, means, yerr=[np.maximum(0, means - lo95), np.maximum(0, hi95 - means)],
                    fmt="none", ecolor="#1B4F72", elinewidth=1.0, capsize=2, zorder=4, label="MC Interval-Draw 95% Band")
    ax_sun.axhline(circ["n_clock_eligible_lt24h"] / 24.0, color="#7F8C8D", linestyle="--", linewidth=1.1, label="Uniform Clock Null")

    ray_sun = circ["circular_tests"]["sunset_relative_short_le4h"]["rayleigh"]
    kui_sun = circ["circular_tests"]["sunset_relative_short_le4h"]["kuiper"]
    ray_sharp_sun = circ["circular_tests"]["sunset_relative_sharp_le1h"]["rayleigh"]
    ax_sun.text(
        0.025, 0.97,
        f"Sunset-Relative (Short ≤4h, n={ray_sun['n']}): mean {ray_sun['circular_mean_hours_after_sunset']:+.2f}h, "
        f"Rayleigh p={ray_sun['p_value']:.3f}, Kuiper p={kui_sun['p_value']:.3f}\n"
        f"Sharp ≤1h (n={ray_sharp_sun['n']}): mean {ray_sharp_sun['circular_mean_hours_after_sunset']:+.2f}h, "
        f"Rayleigh p={ray_sharp_sun['p_value']:.4f} | DOR-15 starts −0.08h before sunset",
        transform=ax_sun.transAxes, va="top", ha="left", fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#BDC3C7", alpha=0.95),
    )
    ax_sun.set_xlim(-12, 12)
    ax_sun.set_ylim(0, 7.6)
    ax_sun.set_xticks(range(-12, 13, 3))
    ax_sun.set_xlabel("Hours Relative to Exact Local Astronomical Sunset (Δt)")
    ax_sun.set_ylabel("Expected Incident Count per Hour Bin (MC Mean ± 95% CI)")
    ax_sun.set_title("B. Alignment to Exact Local Sunset (Seasonal Shift Removed)", fontsize=9.4, pad=10)
    ax_sun.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=6.9, frameon=True, facecolor="white", framealpha=0.94)
    ax_sun.grid(axis="y", linestyle=":", alpha=0.4)

    # --- RIGHT PANEL: Darkness & 3-Regime Observed vs Date-Specific Expected Baseline (All vs Homes) ---
    reg_keys = [
        ("astro_dark_sunset_to_sunrise", "Astro Dark\n(Sunset–Sunrise)"),
        ("civil_dark_dusk_to_dawn", "Civil Dark\n(Dusk–Dawn)"),
        ("post_dusk_evening_dusk_to_23", "Post-Dusk Eve\n(Dusk–23:00)"),
        ("late_night_23_to_dawn", "Late Night\n(23:00–Dawn)"),
        ("civil_daylight_dawn_to_dusk", "Civil Daylight\n(Dawn–Dusk)"),
    ]
    y_pos = np.arange(len(reg_keys))
    n_el = circ["n_clock_eligible_lt24h"]
    mc_means = [circ["mc_interval_tests"][k]["mc_mean_pct"] for k, _ in reg_keys]
    mc_lo = [circ["mc_interval_tests"][k]["mc_ci95_pct"][0] for k, _ in reg_keys]
    mc_hi = [circ["mc_interval_tests"][k]["mc_ci95_pct"][1] for k, _ in reg_keys]
    exp_pcts = [circ["mc_interval_tests"][k]["expected_pct_date_adjusted"] for k, _ in reg_keys]
    strict_pcts = [100.0 * circ["regime_bounds"][k]["strictly_inside"] / n_el for k, _ in reg_keys]
    compat_pcts = [100.0 * circ["regime_bounds"][k]["compatible_upper"] / n_el for k, _ in reg_keys]
    rrs = [circ["mc_interval_tests"][k]["rate_ratio_mean"] for k, _ in reg_keys]
    pvs = [circ["mc_interval_tests"][k]["p_two_sided_at_median_draw"] for k, _ in reg_keys]

    # Primary Homes (n=26) overlaid cleanly below each All-Premises row for transparent residential comparison
    h_means = [circ_homes["mc_interval_tests"][k]["mc_mean_pct"] for k, _ in reg_keys]
    h_lo = [circ_homes["mc_interval_tests"][k]["mc_ci95_pct"][0] for k, _ in reg_keys]
    h_hi = [circ_homes["mc_interval_tests"][k]["mc_ci95_pct"][1] for k, _ in reg_keys]
    h_rrs = [circ_homes["mc_interval_tests"][k]["rate_ratio_mean"] for k, _ in reg_keys]
    h_pvs = [circ_homes["mc_interval_tests"][k]["p_two_sided_at_median_draw"] for k, _ in reg_keys]

    # Exact interval-compatible range bar for All Primary (light grey)
    ax_reg.barh(y_pos - 0.10, np.array(compat_pcts) - np.array(strict_pcts), left=strict_pcts, height=0.38,
                color="#D5DBDB", alpha=0.75, label="Primary All Exact Bounds [Strict, Compat.]")
    # Date-adjusted expected baseline (diamond markers)
    ax_reg.scatter(exp_pcts, y_pos - 0.10, marker="D", s=48, color="#34495E", zorder=6, label="Date-Adjusted Expected Baseline (%)")
    # All-Premises Primary MC mean + 95% CI
    ax_reg.errorbar(
        mc_means, y_pos - 0.10,
        xerr=[np.maximum(0, np.array(mc_means) - np.array(mc_lo)), np.maximum(0, np.array(mc_hi) - np.array(mc_means))],
        fmt="o", color="#C0392B", ecolor="#C0392B", elinewidth=1.8, capsize=3.5, markersize=5.8, zorder=7,
        label="Primary All Premises (n=40) MC ± 95% CI",
    )
    # Residential Homes-Only Primary MC mean + 95% CI
    ax_reg.errorbar(
        h_means, y_pos + 0.22,
        xerr=[np.maximum(0, np.array(h_means) - np.array(h_lo)), np.maximum(0, np.array(h_hi) - np.array(h_means))],
        fmt="s", color="#117A65", ecolor="#117A65", elinewidth=1.5, capsize=3.0, markersize=5.2, zorder=7,
        label="Primary Homes Only (n=26) MC ± 95% CI",
    )

    for yi, (rr, pv, hrr, hpv, hi_b) in enumerate(zip(rrs, pvs, h_rrs, h_pvs, compat_pcts)):
        x_txt = min(90.0, max(hi_b, mc_hi[yi], h_hi[yi], exp_pcts[yi]) + 2.5)
        ax_reg.text(x_txt, yi - 0.11, f"All: {rr:.2f}× (p={pv:.3f})", va="center", ha="left", fontsize=7.0,
                    fontweight="bold" if pv < 0.06 else "normal", color="#922B21" if pv < 0.06 else "#2C3E50")
        ax_reg.text(x_txt, yi + 0.21, f"Homes: {hrr:.2f}× (p={hpv:.3f})", va="center", ha="left", fontsize=6.9,
                    color="#0E6251")

    ax_reg.set_yticks(y_pos)
    ax_reg.set_yticklabels([lbl for _, lbl in reg_keys], fontsize=8.1)
    ax_reg.invert_yaxis()
    ax_reg.set_xlim(0, 128)
    ax_reg.set_xlabel("Share of Clock-Eligible Primary Burglaries (%)")
    ax_reg.set_title("C. Darkness & Regime Share vs Date-Adjusted Null\n(All Premises n=40 vs Residential Homes n=26; 10k MC)", fontsize=8.9, pad=10)
    ax_reg.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1, fontsize=6.8, frameon=True, facecolor="white", framealpha=0.94)
    ax_reg.grid(axis="x", linestyle=":", alpha=0.4)

    fig.suptitle("Circadian & Astronomical Twilight Forensics (Descriptive Context — 18h 15m DOR-15 Window Cannot Establish Entry Time or Intent)",
                 fontsize=11.4, fontweight="bold", y=0.975)
    fig.subplots_adjust(left=0.04, right=0.985, top=0.81, bottom=0.25)
    fig.savefig(FIGS_OUT / "fig_circadian_twilight.png", dpi=300)
    plt.close(fig)


def make_fig4_seasonality_hawkes(data: dict[str, Any], p3: dict[str, Any], p4: dict[str, Any]) -> None:
    set_pub_style()
    fig, axes = plt.subplots(2, 2, figsize=(16.2, 10.6), dpi=300)
    ax_m, ax_dow, ax_hk, ax_vol = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # --- TOP-LEFT: Monthly Seasonality + Sinusoidal NHPP + Pre-Christmas Check ---
    s_prim = p3["calendar_seasonality"]["primary_full_5yr"]
    s_brd = p3["calendar_seasonality"]["broad_full_5yr"]
    months = s_prim["monthly"]["months"]
    x_m = np.arange(12)
    r_prim = np.array(s_prim["monthly"]["rate_per_30_days"])
    r_brd = np.array(s_brd["monthly"]["rate_per_30_days"])
    c_prim = s_prim["monthly"]["counts_start_date"]

    # Shade winter dark months (Oct-Feb)
    ax_m.axvspan(-0.5, 1.5, color="#1F618D", alpha=0.09, label="Winter Dark Months (Oct–Feb)")
    ax_m.axvspan(8.5, 11.5, color="#1F618D", alpha=0.09)
    ax_m.bar(x_m - 0.18, r_prim, width=0.35, color="#2471A3", alpha=0.88, label="Primary (n=79, frozen)")
    ax_m.bar(x_m + 0.18, r_brd, width=0.35, color="#85C1E9", alpha=0.85, label="Broad (n=99, frozen)")

    # Overlay fitted M2 Seasonal NHPP curve (scaled to Primary rate per 30 days)
    m2 = p4["point_process_models"]["primary_all"]["models"]["M2_Seasonal_NHPP"]
    m_fine = np.linspace(0, 11.99, 200)
    # t=0 corresponds to Dec 25 -> month index 0 (Jan 15) is t = 21 days
    t_fine = (m_fine + 0.5) * (365.25 / 12.0) + 7.0
    omega = 2.0 * math.pi / 365.25
    lam_m_fine = 30.0 * np.exp(m2["beta0"] + m2["beta1_cos"] * np.cos(omega * t_fine) + m2["beta2_sin"] * np.sin(omega * t_fine))
    ax_m.plot(m_fine, lam_m_fine, color="#C0392B", linewidth=2.1, label=f"Seasonal NHPP Fit (LRT p={m2['p_lrt_vs_hpp']:.3f}, peak ~{m2['peak_date_approx']})")
    ax_m.axhline(79.0 / STUDY_DAYS * 30.0, color="#7F8C8D", linestyle="--", linewidth=1.1, label="Uniform Rate (Primary)")

    for xi, (rp, cp) in enumerate(zip(r_prim, c_prim)):
        ax_m.text(xi - 0.18, rp + 0.06, str(cp), ha="center", va="bottom", fontsize=7.3, fontweight="bold", color="#1B4F72")

    wvs = s_prim["winter_oct_feb_vs_summer_apr_aug"]
    nov_r = s_prim["november_vs_rest_of_year"]
    dec15 = s_prim["dec_15_31_vs_rest_of_year"]
    ed = s_prim["harmonic_seasonality"]
    txt_m = (
        f"Winter (Oct–Feb) vs Summer (Apr–Aug): IRR = {wvs['irr']:.2f}× (p = {wvs['p_two_sided']:.3f})\n"
        f"November surge vs rest of year: IRR = {nov_r['irr']:.2f}× (p = {nov_r['p_two_sided']:.4f})\n"
        f"Dec 15–31 historical: {dec15['k1']} Primary (IRR = {dec15['irr']:.2f}×, p = {dec15['p_two_sided']:.3f})\n"
        f"  [Dec 2026 right-censored; pub lag median = {p3['calendar_seasonality']['publication_lag_censoring_audit']['median_lag_days']:.0f}d]\n"
        f"Chi² p = {s_prim['monthly']['p_exact_multinomial_mc']:.3f} | Roger p = {ed['roger_p']:.3f} | DOY Rayleigh p = {ed['circular_doy_rayleigh']['p_value']:.3f}"
    )
    ax_m.text(0.02, 0.97, txt_m, transform=ax_m.transAxes, va="top", ha="left", fontsize=7.3,
              bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#BDC3C7", alpha=0.94))
    ax_m.set_xticks(x_m)
    ax_m.set_xticklabels(months)
    ax_m.set_ylabel("Incidence Rate (Events per 30 Exposure Days)")
    ax_m.set_ylim(0, max(float(np.max(r_brd)), float(np.max(r_prim))) * 1.56)
    ax_m.set_title("A. Monthly Seasonality, Winter Dark-Month Surge & Pre-Christmas Check (2021–2026)", fontsize=10.0, pad=8)
    ax_m.legend(loc="upper right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.92)
    ax_m.grid(axis="y", linestyle=":", alpha=0.4)

    # --- TOP-RIGHT: Day-of-Week Distribution (Single-Day vs MC Multi-Day) ---
    dow = s_prim["day_of_week"]
    x_d = np.arange(7)
    sd_c = np.array(dow["single_day_counts"])
    mc_m = np.array(dow["all_mc_mean_counts"])
    mc_lo = np.array(dow["all_mc_ci95_lo"])
    mc_hi = np.array(dow["all_mc_ci95_hi"])

    ax_dow.bar(x_d - 0.18, sd_c, width=0.34, color="#117A65", alpha=0.85, label=f"Exact Single-Day Primary (n={dow['n_single_day']})")
    ax_dow.bar(x_d + 0.18, mc_m, width=0.34, color="#52BE80", alpha=0.75, label="All Primary MC Date Draws (n=79)")
    ax_dow.errorbar(x_d + 0.18, mc_m, yerr=[np.maximum(0, mc_m - mc_lo), np.maximum(0, mc_hi - mc_m)],
                    fmt="none", ecolor="#0E6251", elinewidth=1.1, capsize=2.5, zorder=5)
    ax_dow.axhline(dow["n_single_day"] / 7.0, color="#117A65", linestyle="--", linewidth=1.0, alpha=0.7, label="Uniform Single-Day Exp.")
    ax_dow.axhline(79.0 / 7.0, color="#2C3E50", linestyle=":", linewidth=1.1, alpha=0.8, label="Uniform All-Primary Exp.")

    fs = dow["fri_sun_vs_mon_thu_single_day"]
    ss = dow["sat_sun_vs_mon_fri_single_day"]
    pl = p3["calendar_seasonality"]["publication_lag_censoring_audit"]
    txt_d = (
        f"Single-day DOW uniformity: χ² = {dow['single_day_chisq']:.2f}, MC p = {dow['single_day_p_multinom_mc']:.3f}\n"
        f"Fri–Sun vs Mon–Thu (single-day): IRR = {fs['irr']:.2f}× (p = {fs['p_two_sided']:.3f})\n"
        f"Sat–Sun vs Mon–Fri (single-day): IRR = {ss['irr']:.2f}× (p = {ss['p_two_sided']:.3f})\n"
        f"DOR-15 occurred Tue 22 Dec → Wed 23 Dec (Christmas travel week)\n"
        f"Reporting lag audit (n={pl['primary_with_pub_date_n']}): median {pl['median_lag_days']:.0f}d "
        f"(IQR {pl['iqr_lag_days'][0]:.0f}–{pl['iqr_lag_days'][1]:.0f}d; {pl['pct_published_within_7d']:.0f}% ≤7d)"
    )
    ax_dow.text(0.02, 0.97, txt_d, transform=ax_dow.transAxes, va="top", ha="left", fontsize=7.3,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#BDC3C7", alpha=0.94))
    ax_dow.set_xticks(x_d)
    ax_dow.set_xticklabels(dow["days"])
    ax_dow.set_ylabel("Incident Count")
    ax_dow.set_ylim(0, max(float(np.max(mc_hi)), float(np.max(sd_c))) * 1.48)
    ax_dow.set_title("B. Day-of-Week Distribution (Interval-Aware) & Publication-Lag Audit", fontsize=10.0, pad=8)
    ax_dow.legend(loc="upper right", fontsize=7.1, frameon=True, facecolor="white", framealpha=0.92)
    ax_dow.grid(axis="y", linestyle=":", alpha=0.4)

    # --- BOTTOM-LEFT: Hawkes Process Intensity vs Seasonal NHPP vs HPP ---
    pp_p = p4["point_process_models"]["primary_all"]
    pp_o = p4["point_process_models"]["primary_one_per_source"]
    cache = pp_p["_plot_cache"]
    pt = np.array(cache["plot_t"])
    yr_x = 2021.0 + (STUDY_START.timetuple().tm_yday - 1 + pt) / 365.25
    t_ev_yr = 2021.0 + (STUDY_START.timetuple().tm_yday - 1 + np.array(cache["t_events"])) / 365.25

    ax_hk.plot(yr_x, np.array(cache["lam_hawkes"]) * 30.4375, color="#C0392B", linewidth=1.35, alpha=0.92, label="Hawkes Exp Intensity λ̂(t) [events/mo]")
    ax_hk.plot(yr_x, np.array(cache["lam_seas"]) * 30.4375, color="#2471A3", linewidth=1.7, linestyle="--", label="Seasonal NHPP Intensity")
    ax_hk.axhline(cache["mu_hpp"] * 30.4375, color="#7F8C8D", linewidth=1.1, linestyle=":", label="Homogeneous Poisson (HPP)")
    ax_hk.vlines(t_ev_yr, 0, 0.25, color="#17202A", linewidth=0.7, alpha=0.65, label="Primary Incidents (n=79)")

    m1 = pp_p["models"]["M1_HPP"]
    m3 = pp_p["models"]["M3_Hawkes_Exp"]
    m4 = pp_p["models"]["M4_Seasonal_Trend_Hawkes"]
    m3_o = pp_o["models"]["M3_Hawkes_Exp"]
    txt_hk = (
        f"Primary (n=79) Model Comparison (AIC / BIC):\n"
        f"  HPP: {m1['AIC']:.1f} / {m1['BIC']:.1f}  |  Seasonal NHPP: {m2['AIC']:.1f} / {m2['BIC']:.1f}\n"
        f"  Hawkes: {m3['AIC']:.1f} / {m3['BIC']:.1f} (η={m3['branching_ratio_eta']:.2f}, t½={m3['halflife_days']:.1f}d, boot p={m3['p_bootstrap_lrt']:.3f})\n"
        f"  Seas+Trend+Hawkes: {m4['AIC']:.1f} / {m4['BIC']:.1f} (η={m4['branching_ratio_eta']:.2f}, LRT p={m4['p_naive_chi2_df2']:.3f})\n"
        f"One-Per-Source Dedup (n={pp_o['n_events']}): Hawkes η={m3_o['branching_ratio_eta']:.2f}, boot p={m3_o['p_bootstrap_lrt']:.3f}"
    )
    ax_hk.text(0.02, 0.97, txt_hk, transform=ax_hk.transAxes, va="top", ha="left", fontsize=7.2,
               bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#BDC3C7", alpha=0.94))
    ax_hk.set_xlabel("Calendar Year")
    ax_hk.set_ylabel("Conditional Intensity (Events per Month)")
    ax_hk.set_xlim(2021.95, 2027.05)
    ax_hk.set_ylim(0, float(np.max(cache["lam_hawkes"]) * 30.4375) * 1.48)
    ax_hk.set_title("C. Continuous-Time Point-Process Fit: Hawkes Self-Excitation vs Seasonal NHPP", fontsize=10.0, pad=8)
    ax_hk.legend(loc="upper right", fontsize=7.1, frameon=True, facecolor="white", framealpha=0.92)
    ax_hk.grid(True, linestyle=":", alpha=0.4)

    # --- BOTTOM-RIGHT: Police.uk Monthly Volume GLM (if supplied) OR Time-Rescaling & Force Trends ---
    puk = p4["police_uk_volume_glm"]
    if puk.get("available") and puk.get("parsed_series_count", 0) > 0:
        # Plot Dorset Total, BCP, Poole Total, and North Dorset (indexed or dual-axis cleanly!)
        # Use left axis for Dorset Total & BCP, right axis for Poole & North Dorset so all 4 trajectories & NB2 fits are crystal clear!
        m_dor = puk["models"]["dorset_total"]
        m_bcp = puk["models"]["bcp_total"]
        m_poo = puk["models"]["poole_total"]
        m_nd = puk["models"]["north_dorset_total"]
        months_puk = m_dor["months"]
        xs = np.arange(len(months_puk))

        # Shade December months cleanly
        for idx_m, ms in enumerate(months_puk):
            if ms.endswith("-12"):
                ax_vol.axvspan(idx_m - 0.45, idx_m + 0.45, color="#F9E79F", alpha=0.35, zorder=0)

        l1, = ax_vol.plot(xs, m_dor["counts"], "o-", color="#1B4F72", linewidth=1.1, markersize=3.2, alpha=0.65, label="Dorset Total (obs)")
        l2, = ax_vol.plot(xs, m_dor["glm_full_harm_trend_dec"]["negative_binomial"]["fitted"], "-", color="#1B4F72", linewidth=2.0, label="Dorset NB2 GLM")
        l3, = ax_vol.plot(xs, m_bcp["counts"], "s-", color="#2E86C1", linewidth=1.0, markersize=2.8, alpha=0.55, label="BCP Total (obs)")

        ax_r = ax_vol.twinx()
        ax_r.spines["top"].set_visible(False)
        l4, = ax_r.plot(xs, m_poo["counts"], "^-", color="#C0392B", linewidth=1.1, markersize=3.4, alpha=0.70, label="Poole (obs, right)")
        l5, = ax_r.plot(xs, m_poo["glm_full_harm_trend_dec"]["negative_binomial"]["fitted"], "--", color="#C0392B", linewidth=2.0, label="Poole NB2 GLM (right)")
        l6, = ax_r.plot(xs, m_nd["counts"], "d:", color="#117A65", linewidth=1.1, markersize=3.0, alpha=0.75, label="North Dorset (right)")

        d_nb = m_dor["glm_full_harm_trend_dec"]["negative_binomial"]
        p_nb = m_poo["glm_full_harm_trend_dec"]["negative_binomial"]
        p_lfl = puk["like_for_like_jun_oct_totals"]["poole_total"]
        pnd = puk["poole_vs_north_dorset_december_sensitivity"]
        lodo_ps = [v["december_interaction_p"] for v in pnd["shared_cycle_lodo"].values()]
        ann_lines = [
            f"Police.uk 36m NB2 GLM (3 Decs shaded yellow):",
            f"  Dorset: {100*(d_nb['coefs']['trend_per_year']['irr']-1):+.1f}%/yr (p<.001) | "
            f"Poole: {100*(p_nb['coefs']['trend_per_year']['irr']-1):+.1f}%/yr (p={p_nb['coefs']['trend_per_year']['p_wald']:.3f}), Dec IRR={p_nb['coefs']['december_indicator']['irr']:.2f}× (p={p_nb['coefs']['december_indicator']['p_wald']:.2f})",
            f"  Poole Jun–Oct like-for-like: {p_lfl['jun_oct_2024']}→{p_lfl['jun_oct_2025']}→{p_lfl['jun_oct_2026']} "
            f"({p_lfl['pct_change_2026_vs_2025_yoy']:+.1f}% YoY, {p_lfl['pct_change_2026_vs_2024']:+.1f}% vs 2024)",
            f"  Poole vs N.Dorset Dec int. (FRAGILE): shared p={pnd['shared_cycle_all_36m']['december_interaction_p']:.3f} | "
            f"area-spec p={pnd['area_specific_cycle_all_36m']['december_interaction_p']:.3f} | LODO p={min(lodo_ps):.3f}–{max(lodo_ps):.3f}",
        ]
        ax_vol.text(0.02, 0.98, "\n".join(ann_lines), transform=ax_vol.transAxes, va="top", ha="left", fontsize=6.5,
                    bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#BDC3C7", alpha=0.95), zorder=10)

        step = 4
        ax_vol.set_xticks(range(0, len(months_puk), step))
        ax_vol.set_xticklabels([months_puk[k] for k in range(0, len(months_puk), step)], rotation=25, ha="right", fontsize=7.6)
        ax_vol.set_ylabel("Monthly Burglaries: Dorset & BCP", color="#1B4F72")
        ax_r.set_ylabel("Monthly Burglaries: Poole & North Dorset", color="#C0392B", labelpad=8)
        ax_vol.set_ylim(0, max(m_dor["counts"]) * 1.48)
        ax_r.set_ylim(-14, max(m_poo["counts"]) * 1.72)
        ax_r.set_yticks([0, 20, 40, 60, 80])
        ax_vol.set_title("D. Official Police.uk Monthly Burglary Volume & NB2 Harmonic GLM (2023–2026)", fontsize=9.8, pad=8)
        all_lines = [l1, l2, l3, l4, l5, l6]
        ax_vol.legend(all_lines, [l.get_label() for l in all_lines], loc="lower center", ncol=3, fontsize=6.6, frameon=True, facecolor="white", framealpha=0.96)
        ax_vol.grid(True, linestyle=":", alpha=0.35)
    else:
        # Plot Time-Rescaling Theorem CDF (KS diagnostic for HPP vs Hawkes) + inset of inter-arrival survival
        taus_hpp = np.sort(np.array(cache["taus_hpp"]))
        taus_hk = np.sort(np.array(cache["taus_hawk"]))
        u_hpp = 1.0 - np.exp(-taus_hpp)
        u_hk = 1.0 - np.exp(-taus_hk)
        emp = (np.arange(1, len(taus_hpp) + 1) - 0.5) / len(taus_hpp)
        ks_band = 1.36 / math.sqrt(len(taus_hpp))

        ax_vol.plot([0, 1], [0, 1], "k--", linewidth=1.1, label="Exact Exponential(1) Identity")
        ax_vol.fill_between([0, 1], np.clip(np.array([0, 1]) - ks_band, 0, 1), np.clip(np.array([0, 1]) + ks_band, 0, 1),
                            color="#BDC3C7", alpha=0.35, label="95% KS Confidence Band")
        ax_vol.plot(emp, u_hpp, "o-", color="#2471A3", markersize=2.6, linewidth=1.4,
                    label=f"HPP Time-Rescaled (KS p={m1['time_rescaling_ks_p']:.3f})")
        ax_vol.plot(emp, u_hk, "s-", color="#C0392B", markersize=2.6, linewidth=1.4,
                    label=f"Hawkes Time-Rescaled (KS p={m3['time_rescaling_ks_p']:.3f})")

        # Inset: 5-year official regional burglary rates from forces.json
        ax_in = ax_vol.inset_axes([0.56, 0.08, 0.41, 0.37])
        ax_in.set_facecolor("white")
        yrs = [2021, 2022, 2023, 2024, 2025]
        f_colors = {"Dorset": "#C0392B", "Hampshire and Isle of Wight": "#2471A3", "Wiltshire": "#117A65",
                    "Devon and Cornwall": "#8E44AD", "Avon and Somerset": "#D35400"}
        for f in data["obs"]["forces"]:
            short_n = f["name"].replace(" and Isle of Wight", "").replace(" and Cornwall", "").replace(" and Somerset", "")
            ax_in.plot(yrs, f["rates"], "o-", markersize=3, linewidth=1.2, color=f_colors.get(f["name"], "#555"), label=short_n)
        ax_in.plot(yrs, data["obs"]["forces"][0]["englandWales"], "k--", linewidth=1.1, label="Eng & Wales")
        ax_in.set_title("Official Force Rates (/1k pop)", fontsize=7.3, pad=2)
        ax_in.set_xticks(yrs)
        ax_in.set_xticklabels(["Y1", "Y2", "Y3", "Y4", "Y5"], fontsize=6.5)
        ax_in.tick_params(labelsize=6.5)
        ax_in.legend(loc="upper right", fontsize=5.6, ncol=2, frameon=True, framealpha=0.88)
        ax_in.grid(True, linestyle=":", alpha=0.35)

        diag = pp_p["diagnostics"]
        ax_vol.text(
            0.03, 0.96,
            f"Inter-Arrival Diagnostics (Primary n=79):\n"
            f"  Mean = {diag['mean_interarrival_days']:.1f}d | Median = {diag['median_interarrival_days']:.1f}d\n"
            f"  CV = {diag['cv_interarrival']:.2f} (HPP=1.00) | KS Exp p = {diag['ks_exp_interarrival_p']:.3f}\n"
            f"  30d Disp. Index = {diag['dispersion_index_30d']:.2f} | 14d = {diag['dispersion_index_14d']:.2f}",
            transform=ax_vol.transAxes, va="top", ha="left", fontsize=7.3,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#BDC3C7", alpha=0.94),
        )
        ax_vol.set_xlabel("Theoretical Uniform Quantile (Empirical Rank)")
        ax_vol.set_ylabel("Transformed Inter-Arrival CDF  1 − exp(−τ_k)")
        ax_vol.set_title("D. Time-Rescaling Goodness-of-Fit & Official Force Rate Context", fontsize=10.0, pad=8)
        ax_vol.legend(loc="upper left", bbox_to_anchor=(0.01, 0.72), fontsize=7.0, frameon=True, facecolor="white", framealpha=0.92)
        ax_vol.grid(True, linestyle=":", alpha=0.4)

    fig.suptitle("Seasonality, Holiday Incidence & Temporal Point-Process Dynamics (Five-County Frozen Corpus + Police.uk)",
                 fontsize=13, fontweight="bold", y=0.985)
    fig.subplots_adjust(left=0.055, right=0.935, top=0.91, bottom=0.068, wspace=0.23, hspace=0.33)
    fig.savefig(FIGS_OUT / "fig_seasonality_hawkes.png", dpi=300)
    plt.close(fig)


# =============================================================================
# MAIN EXECUTION
# =============================================================================

def strip_plot_caches(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: strip_plot_caches(v) for k, v in obj.items() if k != "_plot_cache"}
    if isinstance(obj, list):
        return [strip_plot_caches(v) for v in obj]
    return obj


def main() -> None:
    print("[1/5] Loading frozen baseline corpus & deep-analysis open-data supplements...")
    data = load_frozen_corpus()
    print(f"      Loaded {len(data['rows'])} total records ({len(data['primary'])} Primary, {len(data['broad'])} Broad, "
          f"{len(data['one_per_source'])} One-per-source, 1 Reference). Geo override: {data['geo_override_used']}.")

    print("[2/5] Running Pillar 1: Geodesic Geometry vs 10 km Grid Audit, SDE & Highway Corridors...")
    p1 = run_pillar1_geometry(data)

    print("[3/5] Running Pillar 2: Multi-Scale Knox Matrices (10k perms), Mantel/Partial Mantel, Diggle D & Near-Repeat...")
    p2 = run_pillar2_spacetime(data)

    print("[4/5] Running Pillar 3: Circadian, NOAA Astronomical Darkness & Calendar Seasonality...")
    p3 = run_pillar3_circadian_seasonality(data)

    print("[5/5] Running Pillar 4: Temporal Point-Process (HPP/NHPP/Hawkes) & Volume/Expansion Modeling...")
    p4 = run_pillar4_point_processes(data)

    results = {
        "metadata": {
            "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "seed": SEED,
            "study_window": {"start": STUDY_START.isoformat(), "end": STUDY_END.isoformat(), "days": STUDY_DAYS},
            "frozen_cohort_counts": {
                "total": len(data["rows"]),
                "primary": len(data["primary"]),
                "broad_individual": len(data["broad"]),
                "primary_one_per_source": len(data["one_per_source"]),
                "reference": 1,
            },
            "optional_inputs_loaded": {
                "geocoded_towns": data["geo_override_used"],
                "police_uk_context": p4["police_uk_volume_glm"]["available"],
                "corpus_expansion": p4["expanded_corpus_sensitivity"]["available"],
            },
        },
        "pillar1_geometry_corridors": p1,
        "pillar2_spacetime_interaction": p2,
        "pillar3_circadian_seasonality": p3,
        "pillar4_point_processes_volume": strip_plot_caches(p4),
    }

    out_json = RESULTS_OUT / "spatial_temporal_results.json"
    out_json.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"      Wrote {out_json.relative_to(REPO_ROOT)} ({out_json.stat().st_size:,} bytes)")

    print("Generating 4 publication-grade 300-DPI figures...")
    make_fig1_spatial_corridors(data, p1)
    make_fig2_knox_spacetime(p2)
    make_fig3_circadian_twilight(p3)
    make_fig4_seasonality_hawkes(data, p3, p4)
    print("Done! All figures saved in", FIGS_OUT.relative_to(REPO_ROOT))


if __name__ == "__main__":
    main()
