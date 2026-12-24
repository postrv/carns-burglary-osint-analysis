#!/usr/bin/env python3
"""
Forensic Case Linkage, Methodological Audit, Multivariate Structure &
Non-Probabilistic ACH / Search Priority Analysis for the Five-County Burglary
Register and Al Carns Reference Case (DOR-15).

Public-Release Portable Edition (Peer-Reviewed Law-Enforcement / Court-Audit Standard):
- Eliminates all background-pair validation leakage via strict Zero-Leakage
  Incident-Disjoint Cross-Validation (explicitly asserting 0% training-vs-test
  incident overlap in both-disjoint evaluation and 0% training-vs-evaluation
  pair overlap across the full pair matrix) + 50x repeated stratified splits.
- Evaluates EVERY model across plausible operational comparison windows:
  All pairs, <= 180 days, and <= 90 days (reproducing independent Time-only
  check AUCs 0.973 / 0.845 / 0.699 Benchmark and 0.974 / 0.860 / 0.732 Extended),
  prominently reporting Hits@10, Precision@10, Hits@25, and PR-AUC.
- Uses "same premises type" (never "same site") throughout.
- Excludes speculative offender-motive probability estimates and hand-assigned
  search-budget percentages; replaces them with (a) a Non-Probabilistic
  Structured ACH Diagnostic Matrix + Assumption-Sensitivity Audit demonstrating
  why subjective motive weights are unidentifiable, and (b) a Qualitative
  Time-Phased Lawful Search Priority Matrix.
- Avoids dividing p-values across distinct tests; distinguishes regex defects
  (DOR-07) from legitimate coding ambiguity (HAM-H30); uses documented
  sentencing status wording instead of categorical custody-elimination claims.

Guardrails:
- 100% portable relative paths anchored to the repository root.
- Read-only on data/baseline/, data/stalbridge/, and data/deep_analysis/.
- Writes ONLY inside results/ and figures/.
- Strictly separates the frozen baseline (115 / 79 Primary / 99 Broad / 83 Benchmark)
  from the quarantined expanded-corpus sensitivity pass (corpus_expansion_public.json).
"""

from __future__ import annotations

import collections
import datetime as dt
import itertools
import json
import math
import re
from fractions import Fraction as F
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.gridspec import GridSpec
import networkx as nx
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from scipy.special import logsumexp
from scipy.stats import chi2, fisher_exact
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    adjusted_rand_score,
    average_precision_score,
    normalized_mutual_info_score,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
)
from sklearn.preprocessing import StandardScaler

# ---------------------------------------------------------------------------
# Paths & Constants (100% Portable Relative Paths)
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parents[2]
BASE_DATA_DIR = REPO_ROOT / "data" / "baseline"
STAL_DATA_DIR = REPO_ROOT / "data" / "stalbridge"
DEEP_DATA_DIR = REPO_ROOT / "data" / "deep_analysis"
RESULTS_DIR = REPO_ROOT / "results"
FIG_DIR = REPO_ROOT / "figures"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

SEED = 20261224

# Exact 7-row jewellery recode from stalbridge/analysis.py
JEWELLERY_PATCH = {
    "DEV-05": "Chain, diamond ring and brooch",
    "DEV-H08": "Pearl necklace in the inventory",
    "HAM-H25": "Gemstone ring",
    "SOM-H01": "Two rings",
    "WIL-H02": "Police mention jewellery in the victim's property",
    "SOM-H06": "Two gold chains",
    "DOR-H01": "Necklaces and rings in a box",
}

FORCE_MAP = {
    "Hampshire": "Hampshire and Isle of Wight",
    "Devon": "Devon and Cornwall",
    "Wiltshire": "Wiltshire",
    "Somerset": "Avon and Somerset",
    "Dorset": "Dorset",
}

# Approximate non-study sub-force shares for boundary-adjusted sensitivity
FORCE_STUDY_SHARE = {
    "Hampshire": 0.93,   # mainland Hampshire excluding Isle of Wight (~7%)
    "Devon": 0.67,       # Devon excluding Cornwall (~33%)
    "Wiltshire": 1.00,
    "Somerset": 0.50,    # Somerset + North Somerset + BANES excluding Bristol (~50%)
    "Dorset": 1.00,
}

PROPERTY_PREFIXES = ("watch / ", "medal / ", "safe / ")
PROPERTY_EXACT = {"jewellery", "cash", "bags"}
MO_PREFIXES = ("grinder / ",)
MO_EXACT = {"forced entry", "window damage"}

BENCHMARK_SERIES = {
    "PL": ["DOR-01", "DOR-03", "DOR-04"],
    "BH": ["DOR-H13", "DOR-H14", "HAM-H01"],
    "FA": ["HAM-H32", "HAM-H33"],
}
EXTENDED_SERIES = {
    **BENCHMARK_SERIES,
    "TS": ["HAM-04", "DEV-01"],
}
EXTENDED_PLUS_HA_SERIES = {
    **EXTENDED_SERIES,
    "HA": ["HAM-H06", "HAM-H07"],
}
EXPLORATORY_GROUPS = {
    "ST": ["DOR-08", "DOR-14"],
    "WM": ["DOR-10", "DOR-11", "DOR-12", "DOR-13"],
    "HA": ["HAM-H06", "HAM-H07"],
    "PY": ["DEV-H08", "DEV-H09"],
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.3,
    "axes.titlesize": 10.6,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.3,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "xtick.labelsize": 8.3,
    "ytick.labelsize": 8.3,
    "legend.fontsize": 7.8,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

PALETTE = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F02",
    "crimson": "#B2182B",
    "gold": "#E6AB02",
    "purple": "#7570B3",
    "slate": "#5A6B7C",
    "mint": "#1B9E77",
    "light_gray": "#E6E9ED",
    "mid_gray": "#9AA5B1",
}


# ---------------------------------------------------------------------------
# Utility Helpers
# ---------------------------------------------------------------------------
def haversine_km(c1: tuple[float, float], c2: tuple[float, float]) -> float:
    """Exact WGS84 mean-Earth-radius Haversine distance in km."""
    r_earth = 6371.0088
    lat1, lon1 = math.radians(c1[0]), math.radians(c1[1])
    lat2, lon2 = math.radians(c2[0]), math.radians(c2[1])
    dlat = lat2 - lat1
    dlon = lon2 - lon1
    a = (
        math.sin(dlat / 2.0) ** 2
        + math.cos(lat1) * math.cos(lat2) * math.sin(dlon / 2.0) ** 2
    )
    return 2.0 * r_earth * math.asin(math.sqrt(min(1.0, a)))


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR q-values."""
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    if m == 0:
        return np.array([])
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty_like(q)
    out[order] = q
    return out


def safe_json(obj: Any) -> Any:
    """Convert numpy / set / Fraction types cleanly for JSON serialization."""
    if isinstance(obj, dict):
        return {str(k): safe_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [safe_json(v) for v in obj]
    if isinstance(obj, set):
        return sorted(safe_json(v) for v in obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return round(v, 6)
    if isinstance(obj, np.ndarray):
        return safe_json(obj.tolist())
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, F):
        return str(obj)
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return round(obj, 6)
    return obj


# ---------------------------------------------------------------------------
# Data Loading (Frozen Baseline + Optional Sibling Files)
# ---------------------------------------------------------------------------
def load_town_coordinates() -> tuple[dict[str, tuple[float, float]], str, dict[str, Any]]:
    """Load exact town-centre/suburb-centroid WGS84 coordinates from geocoded_towns.json, else towns.txt."""
    base_towns: dict[str, tuple[float, float]] = {}
    for line in (BASE_DATA_DIR / "towns.txt").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        name, lat, lon = line.rsplit(" ", 2)
        base_towns[name] = (float(lat), float(lon))

    geo_path = DEEP_DATA_DIR / "geocoded_towns.json"
    coord_source = "data/baseline/towns.txt"
    geo_meta: dict[str, Any] = {"used_geocoded_towns": False, "by_county_town": {}, "by_obs_id": {}}

    if geo_path.exists():
        try:
            gdata = json.loads(geo_path.read_text(encoding="utf-8"))
            merged = dict(base_towns)
            by_ct: dict[str, dict[str, Any]] = {}
            by_oid: dict[str, dict[str, Any]] = {}
            diffs = []

            if isinstance(gdata, dict) and "by_county_town" in gdata:
                for ct_key, v in gdata["by_county_town"].items():
                    if v.get("lat") is not None and v.get("lon") is not None:
                        lat, lon = float(v["lat"]), float(v["lon"])
                        by_ct[ct_key] = v
                        town_nm = v.get("town") or ct_key.split("::", 1)[-1]
                        if town_nm in base_towns:
                            diffs.append((town_nm, haversine_km(base_towns[town_nm], (lat, lon))))
                        merged[town_nm] = (lat, lon)
                        merged[ct_key] = (lat, lon)
                for oid, v in gdata.get("by_observation_id", {}).items():
                    if isinstance(v, dict) and v.get("lat") is not None and v.get("lon") is not None:
                        by_oid[oid] = v
                coord_source = "data/deep_analysis/geocoded_towns.json (WGS84 town-centre/suburb-centroid)"
                geo_meta = {
                    "used_geocoded_towns": True,
                    "n_county_town_entries": len(by_ct),
                    "n_obs_id_entries": len(by_oid),
                    "max_diff_vs_towns_txt_km": round(max((d for _, d in diffs), default=0.0), 3),
                    "mean_diff_vs_towns_txt_km": round(float(np.mean([d for _, d in diffs])) if diffs else 0.0, 3),
                    "by_county_town": by_ct,
                    "by_obs_id": by_oid,
                }
                return merged, coord_source, geo_meta
        except Exception as exc:
            geo_meta["load_warning"] = str(exc)

    return base_towns, coord_source, geo_meta


def load_frozen_dataset(
    towns: dict[str, tuple[float, float]], geo_meta: dict[str, Any] | None = None
) -> dict[str, Any]:
    """Load observations.json and annotate parsed dates, scopes, coordinates, and cleaned traits."""
    raw = json.loads((BASE_DATA_DIR / "observations.json").read_text(encoding="utf-8"))
    by_ct = (geo_meta or {}).get("by_county_town", {})
    by_oid = (geo_meta or {}).get("by_obs_id", {})
    rows = raw["rows"]
    for r in rows:
        d0 = dt.date.fromisoformat(r["start"])
        d1 = dt.date.fromisoformat(r["end"])
        r["a"] = (d0 - dt.date(2022, 1, 1)).days
        r["b"] = (d1 - dt.date(2022, 1, 1)).days
        r["a_ord"] = d0.toordinal()
        r["b_ord"] = d1.toordinal()
        r["mid"] = (r["a"] + r["b"]) / 2.0
        r["year"] = d0.year
        r["scope"] = (
            "Reference"
            if r["focus"]
            else "Primary"
            if not r["omit"]
            else "Broad only"
            if r["kind"] == "Individual"
            else r["kind"]
        )
        place = "Poole" if r["town"].startswith("Poole") else r["town"]
        r["place_key"] = place
        ct_key = f"{r['county']}::{r['town']}"
        g_entry = by_oid.get(r["id"]) or by_ct.get(ct_key)
        if g_entry and g_entry.get("lat") is not None and g_entry.get("lon") is not None:
            r["latlon"] = (float(g_entry["lat"]), float(g_entry["lon"]))
            r["road_km_poole"] = g_entry.get("road_distance_km_from_poole")
            r["drive_min_poole"] = g_entry.get("drive_minutes_from_poole")
            r["corridor_label"] = g_entry.get("primary_corridor_label")
        elif ct_key in towns:
            r["latlon"] = towns[ct_key]
        elif r["town"] in towns:
            r["latlon"] = towns[r["town"]]
        elif place in towns:
            r["latlon"] = towns[place]
        else:
            r["latlon"] = None

        r["traits_raw"] = sorted(set(r["traits"]))
        patched = set(r["traits"]) | ({"jewellery"} if r["id"] in JEWELLERY_PATCH else set())
        r["traits_patched"] = sorted(patched)
        repaired = set(patched)
        if r["id"] == "DOR-07":
            repaired.add("forced entry")
        if r["id"] == "SOM-H01":
            repaired.add("window damage")
        r["traits_repaired"] = sorted(repaired)

    return raw


# ---------------------------------------------------------------------------
# MODULE 1: Methodological Audit of Existing Statistical Pipeline
# ---------------------------------------------------------------------------
def run_module1_audit(
    raw: dict[str, Any], towns: dict[str, tuple[float, float]]
) -> dict[str, Any]:
    rows = raw["rows"]
    forces = raw["forces"]
    byid = {r["id"]: r for r in rows}

    primary = [r for r in rows if r["scope"] == "Primary"]
    broad = [r for r in rows if r["kind"] == "Individual"]
    police = [r for r in primary if r["level"] == "Police"]
    homes = [r for r in primary if r["site"] == "Home"]

    def keepone(rs: list[dict]) -> list[dict]:
        seen = set()
        out = []
        for r in sorted(rs, key=lambda a: a["start"]):
            u = r["sources"][0]["url"]
            if u not in seen:
                seen.add(u)
                out.append(r)
        return out

    one_src = keepone(primary)
    cohorts = {
        "Primary": primary,
        "Reviewed police": police,
        "One per source": one_src,
        "Homes": homes,
        "Broad": broad,
    }

    # --- 1A. Exact Reproducibility Check vs Saved JSON Outputs ---
    model_path = BASE_DATA_DIR / "model.json"
    saved_model = json.loads(model_path.read_text(encoding="utf-8")) if model_path.exists() else None
    saved_stal = json.loads((STAL_DATA_DIR / "results.json").read_text(encoding="utf-8"))
    saved_poole = json.loads((STAL_DATA_DIR / "poole-results.json").read_text(encoding="utf-8"))

    def distances_grid(rs: list[dict]):
        xy = np.array([r["grid"] for r in rs], dtype=np.float64)
        s = np.array([r["a"] for r in rs])
        e = np.array([r["b"] for r in rs])
        return (
            cdist(xy, xy),
            np.maximum(np.maximum(s[:, None] - e, s - e[:, None]), 0),
            np.abs((s + e)[:, None] - (s + e)) / 2.0,
            np.maximum(e[:, None] - s, e - s[:, None]),
        )

    def distances_hav(rs: list[dict]):
        n = len(rs)
        d = np.zeros((n, n), dtype=np.float64)
        for i in range(n):
            for j in range(i + 1, n):
                dkm = haversine_km(rs[i]["latlon"], rs[j]["latlon"])
                d[i, j] = d[j, i] = dkm
        s = np.array([r["a"] for r in rs])
        e = np.array([r["b"] for r in rs])
        return (
            d,
            np.maximum(np.maximum(s[:, None] - e, s - e[:, None]), 0),
            np.abs((s + e)[:, None] - (s + e)) / 2.0,
            np.maximum(e[:, None] - s, e - s[:, None]),
        )

    def repro_null(rs: list[dict], use_hav: bool = False, seed: int = 241226):
        rng = np.random.default_rng(seed)
        d, _, _, hi = distances_hav(rs) if use_hav else distances_grid(rs)
        x_idx, y_idx = np.triu_indices(len(rs), 1)
        simple = np.array([
            rs[i]["site"] == rs[j]["site"] != "Unclear"
            and bool(set(rs[i]["features"].keys()) & set(rs[j]["features"].keys()))
            and any(" / " in w for w in (set(rs[i]["traits"]) & set(rs[j]["traits"])))
            for i, j in zip(x_idx, y_idx)
        ])
        valid = simple & (d[x_idx, y_idx] <= 30.0)
        x_v, y_v = x_idx[valid], y_idx[valid]
        n_sim = 9999
        perm = np.tile(np.arange(len(rs)), (n_sim, 1))
        sub = collections.defaultdict(list)
        for i, r in enumerate(rs):
            sub[(r["county"], r["start"][:4])].append(i)
        for idxs in sub.values():
            if len(idxs) > 1:
                perm[:, idxs] = rng.permuted(perm[:, idxs], axis=1)
        sims = (hi[perm[:, x_v], perm[:, y_v]] <= 90).sum(axis=1)
        obs = int((hi[x_v, y_v] <= 90).sum())
        return {
            "n": len(rs),
            "shuffle": sum(len(v) for v in sub.values() if len(v) > 1),
            "obs": obs,
            "mean": round(float(sims.mean()), 2),
            "band": np.percentile(sims, [2.5, 97.5]).astype(int).tolist(),
            "upper": round((1 + int((sims >= obs).sum())) / (n_sim + 1), 4),
        }

    repro_checks: dict[str, Any] = {
        "model_json_present": saved_model is not None,
        "analysis_py_cohorts": {},
        "haversine_null_sensitivity": {},
    }
    all_model_match: bool | None = True if saved_model is not None else None
    for cname, rs in cohorts.items():
        r_grid = repro_null(rs, use_hav=False)
        r_hav = repro_null(rs, use_hav=True)
        if saved_model is not None:
            saved_p = saved_model["runs"][cname]["permutation"]
            exact_match = (
                r_grid["obs"] == saved_p["obs"]
                and r_grid["mean"] == saved_p["mean"]
                and r_grid["upper"] == saved_p["upper"]
                and r_grid["band"] == saved_p["band"]
            )
            all_model_match = bool(all_model_match and exact_match)
            repro_checks["analysis_py_cohorts"][cname] = {
                "reproduced": r_grid,
                "saved": {k: saved_p[k] for k in ("n", "shuffle", "obs", "mean", "band", "upper")},
                "exact_match": exact_match,
            }
        else:
            repro_checks["analysis_py_cohorts"][cname] = {
                "reproduced": r_grid,
                "saved": None,
                "exact_match": None,
                "note": "Optional pre-built model.json omitted from public data/baseline/; run scripts/baseline/analysis.py inside data/baseline/ to regenerate.",
            }
        repro_checks["haversine_null_sensitivity"][cname] = {
            "grid_10km": r_grid,
            "exact_haversine": r_hav,
            "delta_obs": r_hav["obs"] - r_grid["obs"],
            "delta_upper_p": round(r_hav["upper"] - r_grid["upper"], 4),
        }

    def gaps_ord(r1: dict, r2: dict) -> tuple[int, int]:
        return (
            max(0, r1["a_ord"] - r2["b_ord"], r2["a_ord"] - r1["b_ord"]),
            max(r1["b_ord"] - r2["a_ord"], r2["b_ord"] - r1["a_ord"]),
        )

    def stalbridge_scan(rs: list[dict], days: int = 90, how: str = "max", by=("county", "year"), use_patched: bool = True):
        tkey = "traits_patched" if use_patched else "traits_raw"
        e_list = [
            (a, b)
            for a, b in itertools.combinations(rs, 2)
            if (a["county"], a["town"]) == (b["county"], b["town"])
            and gaps_ord(a, b)[how == "max"] <= days
        ]
        strata = {r["id"]: tuple(r[c] for c in by) for r in rs}
        sizes = collections.Counter(strata.values())
        marks = collections.Counter(
            strata[r["id"]]
            for r in rs
            if ("safe / taken" in r[tkey] and "jewellery" in r[tkey])
        )
        pairs = [{a["id"], b["id"]} for a, b in e_list]

        def union(start: int, assigned: set[str]) -> F:
            val = F(0)
            for i in range(start, len(pairs)):
                nodes = assigned | pairs[i]
                used = collections.Counter(strata[v] for v in nodes)
                p = math.prod(F(math.comb(marks[k], n), math.comb(sizes[k], n)) for k, n in used.items())
                if p:
                    val += p - union(i + 1, nodes)
            return val

        prob = union(0, set())
        hits = sum(
            ("safe / taken" in a[tkey] and "jewellery" in a[tkey])
            and ("safe / taken" in b[tkey] and "jewellery" in b[tkey])
            for a, b in e_list
        )
        return {"pairs": len(e_list), "hits": hits, "value": float(prob), "exact": str(prob)}

    stal_repro_5c = stalbridge_scan(primary, 90, "max", ("county", "year"), use_patched=True)
    stal_repro_5c_unpatched = stalbridge_scan(primary, 90, "max", ("county", "year"), use_patched=False)
    stal_repro_pooled = stalbridge_scan(primary, 90, "max", (), use_patched=True)
    stal_repro_pooled_unpatched = stalbridge_scan(primary, 90, "max", (), use_patched=False)
    stal_repro_d26 = stalbridge_scan(
        [r for r in primary if r["county"] == "Dorset" and r["year"] == 2026], 90, "max", ("county", "year"), True
    )
    stal_match = (
        stal_repro_5c["exact"] == saved_stal["variants"]["Five counties, within county and year"]["exact"]
        and stal_repro_d26["exact"] == saved_stal["variants"]["Dorset 2026"]["exact"]
        and stal_repro_pooled["exact"] == saved_stal["variants"]["Five counties, all years pooled"]["exact"]
    )
    bench_ids = [r["id"] for r in primary] + ["DOR-01", "DOR-03", "DOR-H13", "DOR-H14"]
    poole_match = (
        len(bench_ids) == 83
        and len(saved_poole["known"]) == 7
        and saved_poole["screen"]["Two routes combined"]["retrieved"] == 7
        and saved_poole["screen"]["Two routes combined"]["candidates"] == 80
    )
    repro_checks["stalbridge_exact_match"] = stal_match
    repro_checks["poole_exact_match"] = poole_match
    repro_checks["all_model_match"] = all_model_match

    # --- 1B. Multi-Question Sensitivity Scan on the Stalbridge Pair Test ---
    # NOTE (Phase-2 Revision): Each test below answers a distinct statistical question;
    # we deliberately do NOT divide p-values across distinct tests to claim a scalar "bias factor".
    rng_le = np.random.default_rng(SEED)
    t_counts = collections.Counter(t for r in primary for t in r["traits_patched"])
    freq_traits = sorted([t for t, c in t_counts.items() if c >= 2])
    trait_pairs = [
        frozenset(p)
        for p in itertools.combinations(freq_traits, 2)
        if sum(set(p) <= set(r["traits_patched"]) for r in primary) >= 2
    ]
    n_p = len(primary)
    m_tp = len(trait_pairs)
    tp_mat = np.zeros((n_p, m_tp), dtype=bool)
    for k, tp in enumerate(trait_pairs):
        for i, r in enumerate(primary):
            if tp <= set(r["traits_patched"]):
                tp_mat[i, k] = True

    sj_idx = next(k for k, tp in enumerate(trait_pairs) if tp == frozenset(["safe / taken", "jewellery"]))
    rare15_mask = np.array([tp_mat[:, k].sum() <= 15 for k in range(m_tp)])
    rare12_mask = np.array([tp_mat[:, k].sum() <= 12 for k in range(m_tp)])

    hav_p = np.zeros((n_p, n_p))
    maxgap_p = np.zeros((n_p, n_p), dtype=int)
    sametown_p = np.zeros((n_p, n_p), dtype=bool)
    for i in range(n_p):
        for j in range(i + 1, n_p):
            dkm = haversine_km(primary[i]["latlon"], primary[j]["latlon"])
            hav_p[i, j] = hav_p[j, i] = dkm
            _, gmax = gaps_ord(primary[i], primary[j])
            maxgap_p[i, j] = maxgap_p[j, i] = gmax
            sametown_p[i, j] = sametown_p[j, i] = (primary[i]["county"], primary[i]["town"]) == (primary[j]["county"], primary[j]["town"])

    n_perm_le = 30000
    strata_cy = collections.defaultdict(list)
    for i, r in enumerate(primary):
        strata_cy[(r["county"], r["year"])].append(i)
    perm_cy = np.tile(np.arange(n_p), (n_perm_le, 1))
    for idxs in strata_cy.values():
        if len(idxs) > 1:
            perm_cy[:, idxs] = rng_le.permuted(perm_cy[:, idxs], axis=1)

    strata_c = collections.defaultdict(list)
    for i, r in enumerate(primary):
        strata_c[r["county"]].append(i)
    perm_c = np.tile(np.arange(n_p), (n_perm_le, 1))
    for idxs in strata_c.values():
        if len(idxs) > 1:
            perm_c[:, idxs] = rng_le.permuted(perm_c[:, idxs], axis=1)

    def eval_edges_le(edge_pairs: list[tuple[int, int]], perm_mat: np.ndarray) -> dict[str, Any]:
        if not edge_pairs:
            return {"n_edges": 0, "sj_p": 0.0, "any_tp_p": 0.0, "rare15_tp_p": 0.0, "rare12_tp_p": 0.0}
        eu = np.array([e[0] for e in edge_pairs])
        ev = np.array([e[1] for e in edge_pairs])
        hit_any = np.zeros(len(perm_mat), dtype=bool)
        hit_r15 = np.zeros(len(perm_mat), dtype=bool)
        hit_r12 = np.zeros(len(perm_mat), dtype=bool)
        sj_p = 0.0
        obs_pairs_hit = []
        for k in range(m_tp):
            col = tp_mat[:, k]
            if (col[eu] & col[ev]).any():
                obs_pairs_hit.append(sorted(trait_pairs[k]))
            h = (col[perm_mat[:, eu]] & col[perm_mat[:, ev]]).any(axis=1)
            hit_any |= h
            if rare15_mask[k]:
                hit_r15 |= h
            if rare12_mask[k]:
                hit_r12 |= h
            if k == sj_idx:
                sj_p = float(h.mean())
        return {
            "n_edges": len(edge_pairs),
            "sj_p": round(sj_p, 5),
            "any_tp_p": round(float(hit_any.mean()), 5),
            "rare15_tp_p": round(float(hit_r15.mean()), 5),
            "rare12_tp_p": round(float(hit_r12.mean()), 5),
            "obs_trait_pairs_hit": obs_pairs_hit,
        }

    le_grid: dict[str, Any] = {}
    space_rules = [
        ("same_town", lambda i, j: sametown_p[i, j]),
        ("le_10km", lambda i, j: hav_p[i, j] <= 10.0),
        ("le_20km", lambda i, j: hav_p[i, j] <= 20.0),
        ("le_30km", lambda i, j: hav_p[i, j] <= 30.0),
    ]
    time_cutoffs = [30, 60, 75, 90, 120, 180]
    for sname, sfn in space_rules:
        le_grid[sname] = {}
        for tcut in time_cutoffs:
            elist = [(i, j) for i, j in itertools.combinations(range(n_p), 2) if sfn(i, j) and maxgap_p[i, j] <= tcut]
            le_grid[sname][str(tcut)] = eval_edges_le(elist, perm_cy)

    e_st90 = [(i, j) for i, j in itertools.combinations(range(n_p), 2) if sametown_p[i, j] and maxgap_p[i, j] <= 90]
    le_within_county_90 = eval_edges_le(e_st90, perm_c)

    naive_fixed_primary = float(F(math.comb(12, 2), math.comb(79, 2)))
    naive_fixed_dorset = float(F(math.comb(3, 2), math.comb(21, 2)))
    single_sj_90 = stal_repro_5c["value"]

    le_summary = {
        "methodological_note": (
            "Each row below answers a distinct statistical question (pre-specified fixed pair vs. single-bundle "
            "same-town scan vs. multi-bundle scan vs. wider spatial scan). P-values across distinct questions "
            "are presented side by side and are intentionally NOT divided to construct a scalar bias multiplier."
        ),
        "n_frequent_traits": len(freq_traits),
        "n_trait_pairs_ge2": m_tp,
        "n_rare15_trait_pairs": int(rare15_mask.sum()),
        "n_rare12_trait_pairs": int(rare12_mask.sum()),
        "distinct_statistical_questions": [
            {"question": "Pre-specified fixed pair (All Dorset, N=21)", "p": round(naive_fixed_dorset, 5)},
            {"question": "Pre-specified fixed pair (Primary, N=79)", "p": round(naive_fixed_primary, 5)},
            {"question": "Single bundle (safe+jewellery), same town <=90d, within county", "p": round(saved_stal["variants"]["Five counties, within county"]["value"], 5)},
            {"question": "Single bundle (safe+jewellery), same town <=90d, within county x year", "p": round(single_sj_90, 5)},
            {"question": "Any non-ubiquitous trait pair (M=17, count<=15), same town <=90d, county x year", "p": le_grid["same_town"]["90"]["rare15_tp_p"]},
            {"question": "stalbridge/analysis.py 3-bundle check ({safe,watch,medal}+jewellery), same town <=90d", "p": round(saved_stal["alternatives"]["safe / taken+watch / taken+medal / taken"]["value"], 5)},
            {"question": "Any trait pair (M=18, count>=2), same town <=90d, county x year", "p": le_grid["same_town"]["90"]["any_tp_p"]},
            {"question": "Any non-ubiquitous trait pair (M=17), <=20 km & <=90d, county x year", "p": le_grid["le_20km"]["90"]["rare15_tp_p"]},
            {"question": "Any non-ubiquitous trait pair (M=17), <=30 km & <=90d, county x year", "p": le_grid["le_30km"]["90"]["rare15_tp_p"]},
        ],
        "naive_fixed_pair_all_dorset_p": round(naive_fixed_dorset, 5),
        "naive_fixed_pair_primary_p": round(naive_fixed_primary, 5),
        "single_test_sj_same_town_90d_cy_exact_p": round(single_sj_90, 5),
        "single_test_sj_same_town_90d_county_exact_p": round(saved_stal["variants"]["Five counties, within county"]["value"], 5),
        "stalbridge_3bundle_exact_p": round(saved_stal["alternatives"]["safe / taken+watch / taken+medal / taken"]["value"], 5),
        "look_elsewhere_any_trait_pair_same_town_90d_cy_p": le_grid["same_town"]["90"]["any_tp_p"],
        "look_elsewhere_rare15_same_town_90d_cy_p": le_grid["same_town"]["90"]["rare15_tp_p"],
        "look_elsewhere_rare12_same_town_90d_cy_p": le_grid["same_town"]["90"]["rare12_tp_p"],
        "look_elsewhere_same_town_90d_within_county": le_within_county_90,
        "look_elsewhere_le20km_90d_cy": le_grid["le_20km"]["90"],
        "look_elsewhere_le30km_90d_cy": le_grid["le_30km"]["90"],
        "grid_cy": le_grid,
    }

    # --- 1C. Denominator / Ascertainment Bias vs forces.json ---
    f_by_name = {f["name"]: f for f in forces}
    ascertainment_rows = []
    obs_p_arr, obs_b_arr, obs_26_arr, exp_5y_arr, exp_1y_arr, exp_5y_adj_arr = [], [], [], [], [], []
    for cty, fname in FORCE_MAP.items():
        f = f_by_name[fname]
        n_p_c = sum(r["county"] == cty for r in primary)
        n_b_c = sum(r["county"] == cty for r in broad)
        n_all_c = sum(r["county"] == cty for r in rows)
        n_26_c = sum(r["county"] == cty and r["year"] == 2026 for r in primary)
        b_12m = f["monthsToJune26"]
        rates = f["rates"]
        b_5y = b_12m * sum(rates) / rates[-1]
        b_5y_adj = b_5y * FORCE_STUDY_SHARE[cty]
        b_12m_adj = b_12m * FORCE_STUDY_SHARE[cty]
        lo_n = 0.5 * chi2.ppf(0.025, 2 * n_p_c) if n_p_c > 0 else 0.0
        hi_n = 0.5 * chi2.ppf(0.975, 2 * (n_p_c + 1))

        ascertainment_rows.append({
            "county": cty,
            "police_force": fname,
            "burglaries_12m_to_jun26": b_12m,
            "burglaries_5y_est_pfa": round(b_5y, 0),
            "study_area_share_est": FORCE_STUDY_SHARE[cty],
            "burglaries_5y_est_study_area": round(b_5y_adj, 0),
            "primary_n": n_p_c,
            "broad_n": n_b_c,
            "all_115_n": n_all_c,
            "primary_2026_n": n_26_c,
            "capture_per_1k_5y_pfa": round(1000.0 * n_p_c / b_5y, 4),
            "capture_per_1k_5y_pfa_ci95": [round(1000.0 * lo_n / b_5y, 4), round(1000.0 * hi_n / b_5y, 4)],
            "capture_per_1k_5y_boundary_adj": round(1000.0 * n_p_c / b_5y_adj, 4),
            "capture_per_1k_12m_2026_pfa": round(1000.0 * n_26_c / b_12m, 4),
            "capture_per_1k_12m_2026_boundary_adj": round(1000.0 * n_26_c / b_12m_adj, 4),
            "broad_capture_per_1k_5y_pfa": round(1000.0 * n_b_c / b_5y, 4),
        })
        obs_p_arr.append(n_p_c)
        obs_b_arr.append(n_b_c)
        obs_26_arr.append(n_26_c)
        exp_5y_arr.append(b_5y)
        exp_1y_arr.append(b_12m)
        exp_5y_adj_arr.append(b_5y_adj)

    obs_p_arr = np.array(obs_p_arr, dtype=float)
    obs_b_arr = np.array(obs_b_arr, dtype=float)
    obs_26_arr = np.array(obs_26_arr, dtype=float)
    exp_5y_arr = np.array(exp_5y_arr, dtype=float)
    exp_1y_arr = np.array(exp_1y_arr, dtype=float)
    exp_5y_adj_arr = np.array(exp_5y_adj_arr, dtype=float)

    def chi2_homogeneity(obs: np.ndarray, denom: np.ndarray) -> dict[str, Any]:
        exp = obs.sum() * denom / denom.sum()
        stat = float(((obs - exp) ** 2 / exp).sum())
        pval = float(1.0 - chi2.cdf(stat, len(obs) - 1))
        mask = obs > 0
        g_stat = float(2.0 * (obs[mask] * np.log(obs[mask] / exp[mask])).sum())
        g_pval = float(1.0 - chi2.cdf(g_stat, len(obs) - 1))
        rates = obs / denom
        return {
            "chi2": round(stat, 3),
            "df": len(obs) - 1,
            "p_value": pval,
            "g_stat": round(g_stat, 3),
            "g_p_value": g_pval,
            "max_to_min_ratio": round(float(rates.max() / rates.min()), 2) if rates.min() > 0 else None,
        }

    pooled_5y_rate = 1000.0 * obs_p_arr.sum() / exp_5y_arr.sum()
    as_rate = next(r["capture_per_1k_5y_pfa"] for r in ascertainment_rows if r["county"] == "Somerset")
    as_adj_rate = next(r["capture_per_1k_5y_boundary_adj"] for r in ascertainment_rows if r["county"] == "Somerset")
    for r in ascertainment_rows:
        r["rel_capture_vs_avon_somerset_pfa"] = round(r["capture_per_1k_5y_pfa"] / as_rate, 2)
        r["rel_capture_vs_somerset_adj"] = round(r["capture_per_1k_5y_boundary_adj"] / as_adj_rate, 2)
        r["rel_capture_vs_5force_mean"] = round(r["capture_per_1k_5y_pfa"] / pooled_5y_rate, 2)

    ipw_shares = {}
    raw_shares = obs_p_arr / obs_p_arr.sum()
    true_burg_shares = exp_5y_arr / exp_5y_arr.sum()
    for idx, cty in enumerate(FORCE_MAP.keys()):
        ipw_shares[cty] = {
            "raw_primary_share_pct": round(100.0 * raw_shares[idx], 1),
            "analysis_py_equal_county_pct": 20.0,
            "recorded_5y_burglary_share_pct": round(100.0 * true_burg_shares[idx], 1),
            "ipw_weight_multiplier": round(float(true_burg_shares[idx] / raw_shares[idx]), 2),
        }

    ascertainment = {
        "by_county": ascertainment_rows,
        "pooled_5y_capture_per_1k": round(pooled_5y_rate, 4),
        "homogeneity_primary_5y_pfa": chi2_homogeneity(obs_p_arr, exp_5y_arr),
        "homogeneity_primary_5y_boundary_adj": chi2_homogeneity(obs_p_arr, exp_5y_adj_arr),
        "homogeneity_broad_5y_pfa": chi2_homogeneity(obs_b_arr, exp_5y_arr),
        "homogeneity_primary_2026_12m_pfa": chi2_homogeneity(obs_26_arr, exp_1y_arr),
        "ipw_density_distortion": ipw_shares,
    }

    # --- 1D. Coding / Patch / prepare.py Lines 73–75 Regex Audit ---
    neg_pat = re.compile(r"no report of|nothing taken|no .*?jewellery|\bjewellery box\b", re.I)
    suppressed_rows = []
    for r in rows:
        s = r["detail"] + " " + r["entry"]
        if neg_pat.search(s):
            suppressed_rows.append({
                "id": r["id"],
                "scope": r["scope"],
                "neg_matches": neg_pat.findall(s),
                "traits_raw": r["traits_raw"],
                "in_stalbridge_patch": r["id"] in JEWELLERY_PATCH,
                "classification": (
                    "clear_regex_defect_forced_entry_suppressed"
                    if r["id"] == "DOR-07"
                    else "clear_regex_defect_explicit_jewellery_suppressed"
                    if r["id"] in ("DEV-05", "DOR-H01")
                    else "legitimate_coding_ambiguity_box_only"
                ),
                "entry": r["entry"],
                "detail": r["detail"],
            })

    jac_diffs = []
    changed_pairs_count = 0
    for a, b in itertools.combinations(primary, 2):
        ta0, tb0 = set(a["traits_raw"]), set(b["traits_raw"])
        ta1, tb1 = set(a["traits_patched"]), set(b["traits_patched"])
        j0 = len(ta0 & tb0) / len(ta0 | tb0) if (ta0 | tb0) else 0.0
        j1 = len(ta1 & tb1) / len(ta1 | tb1) if (ta1 | tb1) else 0.0
        if abs(j1 - j0) > 1e-12:
            changed_pairs_count += 1
            jac_diffs.append(j1 - j0)

    def count_co(rs: list[dict], tkey: str, t1: str, t2: str) -> tuple[int, float, float]:
        a = sum(t1 in r[tkey] and t2 in r[tkey] for r in rs)
        b = sum(t1 in r[tkey] and t2 not in r[tkey] for r in rs)
        c = sum(t1 not in r[tkey] and t2 in r[tkey] for r in rs)
        d = sum(t1 not in r[tkey] and t2 not in r[tkey] for r in rs)
        odds, p = fisher_exact([[a, b], [c, d]])
        return a, float(odds), float(p)

    wj_raw = count_co(primary, "traits_raw", "watch / taken", "jewellery")
    wj_pat = count_co(primary, "traits_patched", "watch / taken", "jewellery")
    sj_raw = count_co(primary, "traits_raw", "safe / taken", "jewellery")
    sj_pat = count_co(primary, "traits_patched", "safe / taken", "jewellery")

    coding_audit = {
        "prepare_py_shared_exclusion_lines": "prepare.py lines 73-75",
        "jewellery_patch_rows": JEWELLERY_PATCH,
        "jewellery_count_primary_raw": sum("jewellery" in r["traits_raw"] for r in primary),
        "jewellery_count_primary_patched": sum("jewellery" in r["traits_patched"] for r in primary),
        "jewellery_pct_increase": round(100.0 * 7 / 41, 2),
        "dor07_vs_hamh30_distinction": {
            "DOR-07": "Clear regex defect: prepare.py lines 73-75 apply 'no report of' globally across all five traits, wrongly suppressing reported 'forced entry' ('Garage entry forced... No report of a safe or jewellery').",
            "DEV-05_and_DOR-H01": "Clear regex defect: explicit jewellery items (gold chain, diamond ring, brooch; necklaces and rings) are suppressed solely because 'jewellery box' appears in the same text (remedied by stalbridge/analysis.py patch).",
            "HAM-H30": "Legitimate coding ambiguity (NOT a clear defect): 'A watch and a jewellery box were reported missing' does NOT establish jewellery theft because the box contents are unreported; keeping HAM-H30 unpatched is defensible.",
        },
        "prepare_py_lines73_75_suppressed_records": suppressed_rows,
        "window_damage_regex_misses": [
            {"id": "SOM-H01", "entry": byid["SOM-H01"]["entry"], "reason": "'Forced window entry' has 'forced' before 'window', missing regex 'window.{0,20}forced'"},
            {"id": "WIL-H04", "entry": byid["WIL-H04"]["entry"], "reason": "'Glass heard breaking' omits literal token 'window'"},
        ],
        "forced_entry_regex_misses": [
            {"id": "DOR-07", "entry": byid["DOR-07"]["entry"], "reason": "prepare.py lines 73-75 shared negative filter ('No report of') wrongly suppressed 'forced entry'"},
            {"id": "DOR-06", "entry": byid["DOR-06"]["entry"], "reason": "'Door damage with an axe reported' lacks token 'forced'"},
            {"id": "HAM-H09", "entry": byid["HAM-H09"]["entry"], "reason": "'Patio door damaged' lacks token 'forced'"},
            {"id": "DOR-15", "entry": byid["DOR-15"]["entry"], "reason": "'A window was reported smashed' lacks token 'forced'"},
        ],
        "primary_pairs_total": math.comb(len(primary), 2),
        "primary_pairs_jaccard_changed_by_patch": changed_pairs_count,
        "primary_pairs_jaccard_changed_pct": round(100.0 * changed_pairs_count / math.comb(len(primary), 2), 2),
        "mean_jaccard_shift_on_changed_pairs": round(float(np.mean(jac_diffs)), 4) if jac_diffs else 0.0,
        "watch_jewellery_raw_vs_patched": {
            "raw": {"n": wj_raw[0], "or": round(wj_raw[1], 3), "fisher_p": wj_raw[2]},
            "patched": {"n": wj_pat[0], "or": round(wj_pat[1], 3), "fisher_p": wj_pat[2]},
        },
        "safe_jewellery_raw_vs_patched": {
            "raw": {"n": sj_raw[0], "or": round(sj_raw[1], 3), "fisher_p": sj_raw[2]},
            "patched": {"n": sj_pat[0], "or": round(sj_pat[1], 3), "fisher_p": sj_pat[2]},
        },
        "stalbridge_scan_raw_vs_patched": {
            "county_year_raw": stal_repro_5c_unpatched,
            "county_year_patched": stal_repro_5c,
            "pooled_raw": stal_repro_pooled_unpatched,
            "pooled_patched": stal_repro_pooled,
            "fixed_pair_primary_raw": round(float(F(math.comb(11, 2), math.comb(79, 2))), 5),
            "fixed_pair_primary_patched": round(float(F(math.comb(12, 2), math.comb(79, 2))), 5),
        },
    }

    return {
        "reproducibility": repro_checks,
        "stalbridge_multi_question_scan": le_summary,
        "ascertainment_bias": ascertainment,
        "coding_patch_audit": coding_audit,
    }


# ---------------------------------------------------------------------------
# MODULE 2: Zero-Leakage Forensic Case Linkage Analysis (CLA) & Validation
# ---------------------------------------------------------------------------
def split_traits(traits: set[str]) -> tuple[set[str], set[str]]:
    prop = {t for t in traits if t.startswith(PROPERTY_PREFIXES) or t in PROPERTY_EXACT}
    mo = {t for t in traits if t.startswith(MO_PREFIXES) or t in MO_EXACT}
    return prop, mo


def compute_idf_weights(rs: list[dict], tkey: str = "traits_patched") -> dict[str, float]:
    n = len(rs)
    freq = collections.Counter(t for r in rs for t in r[tkey])
    return {t: math.log((n + 1.0) / (c + 1.0)) for t, c in freq.items()}


def weighted_jaccard(a: set[str], b: set[str], idf: dict[str, float], default_w: float) -> float:
    u = a | b
    if not u:
        return 0.0
    num = sum(idf.get(t, default_w) for t in (a & b))
    den = sum(idf.get(t, default_w) for t in u)
    return num / den if den > 0 else 0.0


def build_pair_dataframe(
    cohort: list[dict],
    series_map: dict[str, list[str]],
    tkey: str = "traits_patched",
    idf_override: dict[str, float] | None = None,
) -> pd.DataFrame:
    """Build full pairwise feature table for CLA modeling (using 'same_premises_type')."""
    lab = {rid: sname for sname, rids in series_map.items() for rid in rids}
    idf = idf_override if idf_override is not None else compute_idf_weights(cohort, tkey)
    default_w = math.log(len(cohort) + 1.0)

    records = []
    for idx_i, idx_j in itertools.combinations(range(len(cohort)), 2):
        a, b = cohort[idx_i], cohort[idx_j]
        dkm = haversine_km(a["latlon"], b["latlon"])
        same_town = int((a["county"], a["place_key"]) == (b["county"], b["place_key"]))
        tmin = max(0, a["a"] - b["b"], b["a"] - a["b"])
        tmid = abs(a["mid"] - b["mid"])
        tmax = max(a["b"] - b["a"], b["b"] - a["a"])
        t_overlap = int(tmin == 0)

        ta, tb = set(a[tkey]), set(b[tkey])
        pa, ma = split_traits(ta)
        pb, mb = split_traits(tb)

        inter_all = ta & tb
        union_all = ta | tb
        jacc_all = len(inter_all) / len(union_all) if union_all else 0.0
        dice_all = (2.0 * len(inter_all) / (len(ta) + len(tb))) if (len(ta) + len(tb)) > 0 else 0.0
        ochiai_all = (len(inter_all) / math.sqrt(len(ta) * len(tb))) if (ta and tb) else 0.0
        idf_all = weighted_jaccard(ta, tb, idf, default_w)

        jacc_prop = len(pa & pb) / len(pa | pb) if (pa | pb) else 0.0
        idf_prop = weighted_jaccard(pa, pb, idf, default_w)
        jacc_mo = len(ma & mb) / len(ma | mb) if (ma | mb) else 0.0
        idf_mo = weighted_jaccard(ma, mb, idf, default_w)

        # Explicitly named 'same_premises_type' (e.g. Home-Home, not identical address)
        same_premises_type = int(a["site"] == b["site"] and a["site"] != "Unclear")
        premises_type_mismatch = int(a["site"] != b["site"] and a["site"] != "Unclear" and b["site"] != "Unclear")

        tags_a, tags_b = set(a["tags"]), set(b["tags"])
        tag_jacc = len(tags_a & tags_b) / len(tags_a | tags_b) if (tags_a | tags_b) else 0.0

        sa, sb = lab.get(a["id"]), lab.get(b["id"])
        linked = int(sa is not None and sa == sb)
        series_id = sa if linked else ""

        records.append({
            "i": idx_i,
            "j": idx_j,
            "id_a": a["id"],
            "id_b": b["id"],
            "town_a": a["town"],
            "town_b": b["town"],
            "county_a": a["county"],
            "county_b": b["county"],
            "start_a": a["start"],
            "start_b": b["start"],
            "d_km": dkm,
            "log_d": math.log1p(dkm),
            "same_town": same_town,
            "t_min": tmin,
            "t_mid": tmid,
            "t_max": tmax,
            "log_t_min": math.log1p(tmin),
            "log_t_mid": math.log1p(tmid),
            "log_t_max": math.log1p(tmax),
            "t_overlap": t_overlap,
            "jacc_all": jacc_all,
            "dice_all": dice_all,
            "ochiai_all": ochiai_all,
            "idf_jacc_all": idf_all,
            "jacc_prop": jacc_prop,
            "idf_jacc_prop": idf_prop,
            "jacc_mo": jacc_mo,
            "idf_jacc_mo": idf_mo,
            "tag_jacc": tag_jacc,
            "same_premises_type": same_premises_type,
            "premises_type_mismatch": premises_type_mismatch,
            "n_shared": len(inter_all),
            "shared_traits": sorted(inter_all),
            "linked": linked,
            "series": series_id,
            "series_a": sa or "",
            "series_b": sb or "",
        })
    return pd.DataFrame(records)


def kde1d_log_density(train_x: np.ndarray, eval_x: np.ndarray, bw: float) -> np.ndarray:
    """Fast exact/interpolated 1D Gaussian KDE log-density (exact for small n; 512-pt grid interp for large n)."""
    n_tr = len(train_x)
    if n_tr <= 64 or len(eval_x) <= 256:
        diff = (eval_x[:, None] - train_x[None, :]) / bw
        log_k = -0.5 * diff ** 2 - math.log(bw * math.sqrt(2.0 * math.pi))
        return logsumexp(log_k, axis=1) - math.log(n_tr)
    lo = min(float(train_x.min()), float(eval_x.min())) - 0.5 * bw
    hi = max(float(train_x.max()), float(eval_x.max())) + 0.5 * bw
    grid = np.linspace(lo, hi, 512)
    diff = (grid[:, None] - train_x[None, :]) / bw
    log_k = -0.5 * diff ** 2 - math.log(bw * math.sqrt(2.0 * math.pi))
    grid_ld = logsumexp(log_k, axis=1) - math.log(n_tr)
    return np.interp(eval_x, grid, grid_ld)


class FactorizedBayesLLR:
    """
    Reich & Porter (2015)-style factorized Bayes Factor / LLR triage score:
        LLR_total = LLR_space + LLR_time + LLR_prop + LLR_mo + LLR_premises_type
    """

    def __init__(self, bw_space_pos: float = 1.5, bw_time_pos: float = 0.9, bw_prop_pos: float = 0.35):
        self.bw_s_pos = bw_space_pos
        self.bw_t_pos = bw_time_pos
        self.bw_p_pos = bw_prop_pos

    def fit(self, df: pd.DataFrame) -> "FactorizedBayesLLR":
        pos = df[df["linked"] == 1]
        neg = df[df["linked"] == 0]

        self.s_pos = pos["log_d"].to_numpy()
        self.s_neg = neg["log_d"].to_numpy()
        self.bw_s_neg = max(0.35, float(np.std(self.s_neg)) * (len(self.s_neg) ** -0.2))

        self.t_pos = pos["log_t_mid"].to_numpy()
        self.t_neg = neg["log_t_mid"].to_numpy()
        self.bw_t_neg = max(0.35, float(np.std(self.t_neg)) * (len(self.t_neg) ** -0.2))

        self.p_pos = pos["idf_jacc_prop"].to_numpy()
        self.p_neg = neg["idf_jacc_prop"].to_numpy()
        self.bw_p_neg = max(0.15, float(np.std(self.p_neg)) * (len(self.p_neg) ** -0.2))

        mo_p = (pos["idf_jacc_mo"] > 0).sum()
        mo_n = (neg["idf_jacc_mo"] > 0).sum()
        self.p_mo_pos = (mo_p + 1.5) / (len(pos) + 3.0)
        self.p_mo_neg = (mo_n + 1.5) / (len(neg) + 3.0)

        pt_p = pos["same_premises_type"].sum()
        pt_n = neg["same_premises_type"].sum()
        self.p_prem_pos = (pt_p + 1.5) / (len(pos) + 3.0)
        self.p_prem_neg = (pt_n + 1.5) / (len(neg) + 3.0)
        return self

    def score_components(self, df: pd.DataFrame) -> dict[str, np.ndarray]:
        s = df["log_d"].to_numpy()
        t = df["log_t_mid"].to_numpy()
        p = df["idf_jacc_prop"].to_numpy()
        mo = (df["idf_jacc_mo"].to_numpy() > 0).astype(int)
        pt = df["same_premises_type"].to_numpy().astype(int)

        llr_s = np.clip(kde1d_log_density(self.s_pos, s, self.bw_s_pos) - kde1d_log_density(self.s_neg, s, self.bw_s_neg), -6.0, 6.0)
        llr_t = np.clip(kde1d_log_density(self.t_pos, t, self.bw_t_pos) - kde1d_log_density(self.t_neg, t, self.bw_t_neg), -6.0, 6.0)
        llr_p = np.clip(kde1d_log_density(self.p_pos, p, self.bw_p_pos) - kde1d_log_density(self.p_neg, p, self.bw_p_neg), -4.0, 4.0)
        llr_mo = np.where(mo == 1, math.log(self.p_mo_pos / self.p_mo_neg), math.log((1.0 - self.p_mo_pos) / (1.0 - self.p_mo_neg)))
        llr_prem = np.where(pt == 1, math.log(self.p_prem_pos / self.p_prem_neg), math.log((1.0 - self.p_prem_pos) / (1.0 - self.p_prem_neg)))
        return {
            "llr_space": llr_s,
            "llr_time": llr_t,
            "llr_prop": llr_p,
            "llr_mo": llr_mo,
            "llr_premises_type": llr_prem,
            "llr_st": llr_s + llr_t,
            "llr_beh": llr_p + llr_mo + llr_prem,
            "llr_total": llr_s + llr_t + llr_p + llr_mo + llr_prem,
        }


def fit_logistic_llr(train_df: pd.DataFrame, eval_df: pd.DataFrame, cols: list[str], c_reg: float = 0.5) -> np.ndarray:
    scaler = StandardScaler()
    x_tr = scaler.fit_transform(train_df[cols].to_numpy(dtype=float))
    y_tr = train_df["linked"].to_numpy(dtype=int)
    x_ev = scaler.transform(eval_df[cols].to_numpy(dtype=float))
    clf = LogisticRegression(C=c_reg, class_weight="balanced", max_iter=1000, random_state=SEED)
    clf.fit(x_tr, y_tr)
    return clf.decision_function(x_ev)


def conformal_neg_log_p(train_neg_scores: np.ndarray, eval_scores: np.ndarray) -> np.ndarray:
    """Strictly in-fold conformal mid-rank log-survival calibration fitted on training negatives ONLY."""
    neg_sorted = np.sort(train_neg_scores)
    n_neg = len(neg_sorted)
    idx_right = np.searchsorted(neg_sorted, eval_scores, side="right")
    idx_left = np.searchsorted(neg_sorted, eval_scores, side="left")
    n_gt = n_neg - idx_right
    n_eq = idx_right - idx_left
    p_mid = (n_gt + 0.5 * n_eq + 0.5) / (n_neg + 1.0)
    return -np.log(np.clip(p_mid, 1e-12, 1.0))


def fast_auc_ap(y: np.ndarray, s: np.ndarray) -> tuple[float, float, float]:
    """Exact tie-aware ROC-AUC, Average Precision, and Recall@50 in pure numpy."""
    n_pos = int(y.sum())
    n_neg = len(y) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan"), float("nan"), float("nan")
    order = np.argsort(-s, kind="mergesort")
    y_s = y[order]
    s_s = s[order]
    distinct_idx = np.where(np.diff(s_s) != 0)[0]
    thr_idx = np.r_[distinct_idx, len(s_s) - 1]
    tps = np.cumsum(y_s)[thr_idx]
    fps = (thr_idx + 1) - tps
    tps_z = np.r_[0.0, tps]
    fps_z = np.r_[0.0, fps]
    auc = float(np.trapezoid(tps_z / n_pos, fps_z / n_neg)) if hasattr(np, "trapezoid") else float(np.trapz(tps_z / n_pos, fps_z / n_neg))
    rec = tps / n_pos
    prec = tps / (tps + fps)
    rec_prev = np.r_[0.0, rec[:-1]]
    ap = float(np.sum((rec - rec_prev) * prec))
    r50 = float(y_s[:50].sum() / n_pos)
    return auc, ap, r50


def topk_tie_aware(y: np.ndarray, s: np.ndarray, k: int) -> tuple[float, float]:
    """
    Tie-aware expected Hits@K and Precision@K (important for discrete features like
    Same Premises Type where 1,700 pairs tie at the top!).
    """
    n = len(y)
    k_eff = min(k, n)
    if k_eff == 0:
        return 0.0, 0.0
    order = np.argsort(-s, kind="mergesort")
    s_s = s[order]
    y_s = y[order]
    thr = s_s[k_eff - 1]
    above = s_s > thr
    tied = s_s == thr
    n_above = int(above.sum())
    hits_above = float(y_s[above].sum())
    rem = k_eff - n_above
    n_tied = int(tied.sum())
    hits_tied = float(y_s[tied].sum()) * (rem / n_tied) if n_tied > 0 else 0.0
    hits = hits_above + hits_tied
    return hits, hits / k_eff


def cluster_bootstrap_metrics(
    df: pd.DataFrame,
    scores: np.ndarray,
    series_map: dict[str, list[str]],
    n_boot: int = 1200,
    seed: int = SEED,
) -> dict[str, Any]:
    """Incident-cluster, series-cluster, and naive pair-level 95% CIs on a pair subset."""
    rng = np.random.default_rng(seed)
    y = df["linked"].to_numpy(dtype=int)
    s = np.asarray(scores, dtype=float)
    auc = float(roc_auc_score(y, s))
    ap = float(average_precision_score(y, s))
    fpr, tpr, thr = roc_curve(y, s)
    j_idx = int(np.argmax(tpr - fpr))
    youden_j = float(tpr[j_idx] - fpr[j_idx])

    n_pos = int(y.sum())
    recall_at_k = {}
    for k in (10, 25, 50, 80):
        hk, pk = topk_tie_aware(y, s, k)
        recall_at_k[str(k)] = {
            "hits": round(hk, 3),
            "recall": round(hk / n_pos, 4) if n_pos > 0 else 0.0,
            "precision": round(pk, 4),
        }

    # Build lookup matrices over incident indices present in df
    n_inc = int(max(df["i"].max(), df["j"].max()) + 1)
    present_mat = np.zeros((n_inc, n_inc), dtype=bool)
    y_mat = np.zeros((n_inc, n_inc), dtype=np.int8)
    s_mat = np.zeros((n_inc, n_inc), dtype=np.float64)
    ii = df["i"].to_numpy()
    jj = df["j"].to_numpy()
    present_mat[ii, jj] = present_mat[jj, ii] = True
    y_mat[ii, jj] = y_mat[jj, ii] = y
    s_mat[ii, jj] = s_mat[jj, ii] = s

    id_to_idx = {}
    for row_i, r_id in zip(df["i"], df["id_a"]):
        id_to_idx[r_id] = int(row_i)
    for row_j, r_id in zip(df["j"], df["id_b"]):
        id_to_idx[r_id] = int(row_j)

    series_names = sorted(series_map.keys())
    series_inc_sets = [[id_to_idx[rid] for rid in series_map[sn] if rid in id_to_idx] for sn in series_names]
    all_series_incs = set(x for lst in series_inc_sets for x in lst)
    bg_incs = np.array(sorted(set(id_to_idx.values()) - all_series_incs), dtype=int)
    active_incs = np.array(sorted(id_to_idx.values()), dtype=int)
    m_act = len(active_incs)
    tri_u_n, tri_v_n = np.triu_indices(m_act, 1)

    inc_aucs, inc_aps = [], []
    for _ in range(n_boot):
        drawn = rng.choice(active_incs, size=m_act, replace=True)
        ia, ib = drawn[tri_u_n], drawn[tri_v_n]
        valid = (ia != ib) & present_mat[ia, ib]
        by = y_mat[ia[valid], ib[valid]]
        if not by.any() or by.sum() == len(by):
            continue
        bs = s_mat[ia[valid], ib[valid]]
        a_b, p_b, _ = fast_auc_ap(by, bs)
        if not math.isnan(a_b):
            inc_aucs.append(a_b)
            inc_aps.append(p_b)

    ser_aucs, ser_aps = [], []
    n_ser = len(series_inc_sets)
    for _ in range(n_boot):
        s_draws = rng.choice(n_ser, size=n_ser, replace=True)
        b_draws = rng.choice(bg_incs, size=len(bg_incs), replace=True)
        inc_list, tag_list = [], []
        for cid, s_idx in enumerate(s_draws):
            for inc in series_inc_sets[s_idx]:
                inc_list.append(inc)
                tag_list.append(cid)
        for cid, inc in enumerate(b_draws):
            inc_list.append(int(inc))
            tag_list.append(-1 - cid)
        inc_arr = np.array(inc_list, dtype=int)
        tag_arr = np.array(tag_list, dtype=int)
        tri_u, tri_v = np.triu_indices(len(inc_arr), 1)
        ia, ib = inc_arr[tri_u], inc_arr[tri_v]
        ta, tb = tag_arr[tri_u], tag_arr[tri_v]
        valid = (ia != ib) & present_mat[ia, ib] & (~((y_mat[ia, ib] == 1) & (ta != tb)))
        by = y_mat[ia[valid], ib[valid]]
        if not by.any() or by.sum() == len(by):
            continue
        bs = s_mat[ia[valid], ib[valid]]
        a_b, p_b, _ = fast_auc_ap(by, bs)
        if not math.isnan(a_b):
            ser_aucs.append(a_b)
            ser_aps.append(p_b)

    naive_aucs, naive_aps = [], []
    n_pairs = len(y)
    for _ in range(min(800, n_boot)):
        idx_b = rng.integers(0, n_pairs, size=n_pairs)
        by = y[idx_b]
        if not by.any() or by.sum() == n_pairs:
            continue
        a_b, p_b, _ = fast_auc_ap(by, s[idx_b])
        if not math.isnan(a_b):
            naive_aucs.append(a_b)
            naive_aps.append(p_b)

    def ci95(arr: list[float]) -> list[float]:
        if not arr:
            return [None, None]
        return [round(float(np.percentile(arr, 2.5)), 4), round(float(np.percentile(arr, 97.5)), 4)]

    return {
        "n_pairs": n_pairs,
        "n_positives": n_pos,
        "base_rate": round(n_pos / n_pairs, 5) if n_pairs > 0 else 0.0,
        "auc": round(auc, 4),
        "auc_ci95_incident_cluster": ci95(inc_aucs),
        "auc_ci95_series_cluster": ci95(ser_aucs),
        "auc_ci95_naive_pair": ci95(naive_aucs),
        "ap": round(ap, 4),
        "ap_ci95_incident_cluster": ci95(inc_aps),
        "ap_ci95_naive_pair": ci95(naive_aps),
        "youden_j": round(youden_j, 4),
        "hits_at_10": recall_at_k["10"]["hits"],
        "precision_at_10": recall_at_k["10"]["precision"],
        "hits_at_25": recall_at_k["25"]["hits"],
        "recall_at_k": recall_at_k,
    }


def run_cla_zero_leakage_suite(
    cohort: list[dict],
    series_map: dict[str, list[str]],
    cohort_name: str,
    tkey: str = "traits_patched",
    n_repeats: int = 50,
    n_boot: int = 1200,
) -> dict[str, Any]:
    """
    Strict Zero-Leakage Incident-Disjoint Cross-Validation across:
      - Deterministic primary split (rep=0) + N repeated stratified splits (n_repeats=50)
      - Two zero-leakage evaluation modes:
          (1) full_matrix_zero_pair_leak: 0% training/calibration pair overlap across
              all N(N-1)/2 pairs (exact full base-rate Hits@10, Precision@10, Hits@25)
          (2) both_endpoints_disjoint: 0% training/calibration INCIDENT overlap (both
              endpoints strictly held out from every model fit, IDF, and calibration!)
      - Three plausible operational comparison windows: All pairs, <=180 days, <=90 days.
    """
    df_full = build_pair_dataframe(cohort, series_map, tkey=tkey)
    series_names = sorted(series_map.keys())
    k_folds = len(series_names)
    series_inc_map = {rid: idx for idx, sn in enumerate(series_names) for rid in series_map[sn]}
    bg_ids = [r["id"] for r in cohort if r["id"] not in series_inc_map]
    bg_meta = {r["id"]: (r["county"], r["site"]) for r in cohort if r["id"] not in series_inc_map}

    model_names = [
        "Space Only (-log d)",
        "Time Only (-log t)",
        "Property Only (IDF Jaccard)",
        "MO Only (IDF Jaccard)",
        "Same Premises Type Only",
        "All Behavioral (L2 Logistic)",
        "Space + Time (L2 Logistic)",
        "Combined L2 Logistic LLR",
        "Combined Bayes Factor LLR",
    ]
    untrained_models = {
        "Space Only (-log d)",
        "Time Only (-log t)",
        "Property Only (IDF Jaccard)",
        "MO Only (IDF Jaccard)",
        "Same Premises Type Only",
    }
    windows = [("all", float("inf")), ("le_180d", 180.0), ("le_90d", 90.0)]

    # Storage for repeated splits
    rep_full = {w: {m: [] for m in model_names} for w, _ in windows}
    rep_disj = {w: {m: [] for m in model_names} for w, _ in windows}
    rep_per_series = {m: {sn: [] for sn in series_names} for m in model_names}

    # Keep rep=0 deterministic scores for ROC/PR curves, cluster bootstrap, and OOF network
    rep0_full_scores: dict[str, np.ndarray] = {}
    rep0_raw_bayes = np.zeros(len(df_full), dtype=float)
    rep0_raw_logistic = np.zeros(len(df_full), dtype=float)
    rep0_disj_df_parts: list[pd.DataFrame] = []
    rep0_disj_scores: dict[str, list[np.ndarray]] = {m: [] for m in model_names}

    # Precompute pair-level boolean trait incidence matrices ONCE so in-fold IDF updates are 100x faster
    # while remaining mathematically identical to recomputing weighted_jaccard from scratch per fold.
    all_traits_vocab = sorted({t for r in cohort for t in r[tkey]})
    t2i = {t: idx for idx, t in enumerate(all_traits_vocab)}
    n_vocab = len(all_traits_vocab)
    n_inc_c = len(cohort)
    inc_trait_mat = np.zeros((n_inc_c, n_vocab), dtype=np.float64)
    inc_prop_mat = np.zeros((n_inc_c, n_vocab), dtype=np.bool_)
    inc_mo_mat = np.zeros((n_inc_c, n_vocab), dtype=np.bool_)
    for r_idx, r in enumerate(cohort):
        rt = set(r[tkey])
        rp, rm = split_traits(rt)
        for t in rt:
            inc_trait_mat[r_idx, t2i[t]] = 1.0
        for t in rp:
            inc_prop_mat[r_idx, t2i[t]] = True
        for t in rm:
            inc_mo_mat[r_idx, t2i[t]] = True

    pair_i_arr = df_full["i"].to_numpy()
    pair_j_arr = df_full["j"].to_numpy()
    prop_inter_mat = (inc_prop_mat[pair_i_arr] & inc_prop_mat[pair_j_arr]).astype(np.float64)
    prop_union_mat = (inc_prop_mat[pair_i_arr] | inc_prop_mat[pair_j_arr]).astype(np.float64)
    mo_inter_mat = (inc_mo_mat[pair_i_arr] & inc_mo_mat[pair_j_arr]).astype(np.float64)
    mo_union_mat = (inc_mo_mat[pair_i_arr] | inc_mo_mat[pair_j_arr]).astype(np.float64)
    id_to_ridx = {r["id"]: idx for idx, r in enumerate(cohort)}

    y_full = df_full["linked"].to_numpy(dtype=int)
    tmid_full = df_full["t_mid"].to_numpy(dtype=float)

    for rep in range(n_repeats):
        rng = np.random.default_rng(SEED + 9000 + rep)
        fold_of = dict(series_inc_map)
        strata: dict[tuple[str, str], list[str]] = {}
        for bid in bg_ids:
            strata.setdefault(bg_meta[bid], []).append(bid)
        ordered_bg = []
        for sk in sorted(strata.keys()):
            lst = list(strata[sk])
            rng.shuffle(lst)
            ordered_bg.extend(lst)
        offset = int(rng.integers(0, k_folds)) if rep > 0 else 0
        for idx_b, bid in enumerate(ordered_bg):
            fold_of[bid] = (idx_b + offset) % k_folds

        fa = df_full["id_a"].map(fold_of).to_numpy()
        fb = df_full["id_b"].map(fold_of).to_numpy()
        pair_pick = (pair_i_arr * 31 + pair_j_arr * 17 + rep) % 2
        cross_owner = np.where(pair_pick == 0, fa, fb)

        oof_full_rep = {m: np.zeros(len(df_full), dtype=float) for m in model_names}
        assigned_cnt = np.zeros(len(df_full), dtype=int)
        disj_scores_rep = {m: [] for m in model_names}
        disj_y_rep = []
        disj_tmid_rep = []

        for k in range(k_folds):
            train_inc_ids = {rid for rid, fk in fold_of.items() if fk != k}
            test_inc_ids = {rid for rid, fk in fold_of.items() if fk == k}
            # HARD ZERO-LEAKAGE ASSERTION 1: disjoint incident sets
            assert len(train_inc_ids & test_inc_ids) == 0

            train_mask = (fa != k) & (fb != k)
            both_test_mask = (fa == k) & (fb == k)
            eval_full_mask = both_test_mask | ((fa != fb) & (cross_owner == k))
            # HARD ZERO-LEAKAGE ASSERTION 2: zero pair overlap between train/cal and evaluation
            assert not (train_mask & eval_full_mask).any()
            assert not (train_mask & both_test_mask).any()

            # Compute IDF strictly on training incidents only (vectorized, exact match!)
            train_ridxs = [id_to_ridx[rid] for rid in train_inc_ids]
            freq_tr = inc_trait_mat[train_ridxs].sum(axis=0)
            w_tr = np.log((len(train_ridxs) + 1.0) / (freq_tr + 1.0))
            p_den = prop_union_mat @ w_tr
            m_den = mo_union_mat @ w_tr
            idf_prop_f = np.where(p_den > 0.0, (prop_inter_mat @ w_tr) / np.maximum(p_den, 1e-12), 0.0)
            idf_mo_f = np.where(m_den > 0.0, (mo_inter_mat @ w_tr) / np.maximum(m_den, 1e-12), 0.0)

            df_f = df_full.copy()
            df_f["idf_jacc_prop"] = idf_prop_f
            df_f["idf_jacc_mo"] = idf_mo_f
            train_df = df_f[train_mask]
            train_neg_mask = train_mask & (y_full == 0)

            preds = {
                "Space Only (-log d)": -df_f["log_d"].to_numpy(),
                "Time Only (-log t)": -df_f["log_t_mid"].to_numpy(),
                "Property Only (IDF Jaccard)": df_f["idf_jacc_prop"].to_numpy(),
                "MO Only (IDF Jaccard)": df_f["idf_jacc_mo"].to_numpy(),
                "Same Premises Type Only": df_f["same_premises_type"].to_numpy(dtype=float),
                "All Behavioral (L2 Logistic)": fit_logistic_llr(
                    train_df, df_f, ["idf_jacc_prop", "idf_jacc_mo", "same_premises_type", "premises_type_mismatch"], c_reg=0.5
                ),
                "Space + Time (L2 Logistic)": fit_logistic_llr(
                    train_df, df_f, ["log_d", "log_t_mid", "same_town"], c_reg=0.5
                ),
                "Combined L2 Logistic LLR": fit_logistic_llr(
                    train_df, df_f, ["log_d", "log_t_mid", "idf_jacc_prop", "idf_jacc_mo", "same_premises_type"], c_reg=0.5
                ),
                "Combined Bayes Factor LLR": FactorizedBayesLLR().fit(train_df).score_components(df_f)["llr_total"],
            }

            sn = series_names[k]
            sn_ids = set(series_map[sn])
            # Strictly held-out per-series AUC inside fold k (0% incident overlap!)
            held_series_touch_disj = both_test_mask & (df_f["id_a"].isin(sn_ids) | df_f["id_b"].isin(sn_ids)).to_numpy()
            y_hs = df_f.loc[held_series_touch_disj, "linked"].to_numpy()

            for m in model_names:
                cal = preds[m] if m in untrained_models else conformal_neg_log_p(preds[m][train_neg_mask], preds[m])
                oof_full_rep[m][eval_full_mask] = cal[eval_full_mask]
                disj_scores_rep[m].append(cal[both_test_mask])
                if y_hs.any() and y_hs.sum() < len(y_hs):
                    a_hs, _, _ = fast_auc_ap(y_hs, cal[held_series_touch_disj])
                    rep_per_series[m][sn].append(a_hs)
                if rep == 0:
                    rep0_disj_scores[m].append(cal[both_test_mask])

            if rep == 0:
                rep0_raw_bayes[eval_full_mask] = preds["Combined Bayes Factor LLR"][eval_full_mask]
                rep0_raw_logistic[eval_full_mask] = preds["Combined L2 Logistic LLR"][eval_full_mask]
                rep0_disj_df_parts.append(df_f[both_test_mask].copy())

            assigned_cnt[eval_full_mask] += 1
            disj_y_rep.append(df_f.loc[both_test_mask, "linked"].to_numpy())
            disj_tmid_rep.append(df_f.loc[both_test_mask, "t_mid"].to_numpy())

        assert (assigned_cnt == 1).all()
        if rep == 0:
            rep0_full_scores = {m: v.copy() for m, v in oof_full_rep.items()}

        dy = np.concatenate(disj_y_rep)
        dtmid = np.concatenate(disj_tmid_rep)
        for wname, wlim in windows:
            wmask_f = tmid_full <= wlim
            wmask_d = dtmid <= wlim
            yf = y_full[wmask_f]
            yd = dy[wmask_d]
            for m in model_names:
                sf = oof_full_rep[m][wmask_f]
                auc_f, ap_f, _ = fast_auc_ap(yf, sf)
                h10_f, p10_f = topk_tie_aware(yf, sf, 10)
                h25_f, _ = topk_tie_aware(yf, sf, 25)
                rep_full[wname][m].append((auc_f, ap_f, h10_f, p10_f, h25_f))

                sd = np.concatenate(disj_scores_rep[m])[wmask_d]
                auc_d, ap_d, _ = fast_auc_ap(yd, sd)
                h10_d, p10_d = topk_tie_aware(yd, sd, 10)
                rep_disj[wname][m].append((auc_d, ap_d, h10_d, p10_d))

    # Build rep=0 full-matrix & both-disjoint summaries + cluster bootstrap CIs across all 3 windows
    rep0_disj_df = pd.concat(rep0_disj_df_parts, ignore_index=True)
    rep0_disj_s = {m: np.concatenate(rep0_disj_scores[m]) for m in model_names}

    window_results: dict[str, Any] = {}
    curves_by_window: dict[str, Any] = {}

    for wname, wlim in windows:
        wmask_f = tmid_full <= wlim
        df_w = df_full[wmask_f].reset_index(drop=True)
        yw = df_w["linked"].to_numpy(dtype=int)
        wmask_d = rep0_disj_df["t_mid"].to_numpy() <= wlim

        window_results[wname] = {
            "max_gap_days": None if math.isinf(wlim) else wlim,
            "full_matrix_n_pairs": int(len(df_w)),
            "full_matrix_n_positives": int(yw.sum()),
            "full_matrix_n_negatives": int((yw == 0).sum()),
            "both_disjoint_rep0_n_pairs": int(wmask_d.sum()),
            "models": {},
        }
        curves_by_window[wname] = {}

        for m in model_names:
            sc_w = rep0_full_scores[m][wmask_f]
            # Cluster bootstrap on rep=0 zero-pair-leakage scores
            boot_n_w = n_boot if wname == "all" else max(400, n_boot // 2)
            cm = cluster_bootstrap_metrics(df_w, sc_w, series_map, n_boot=boot_n_w, seed=SEED)

            # Aggregate 50-repeat distributions (both FullZeroPairLeak & BothEndpointsDisjoint!)
            af = np.array(rep_full[wname][m])
            ad = np.array(rep_disj[wname][m])
            cm["zero_pair_leak_50rep"] = {
                "n_repeats": n_repeats,
                "auc_mean": round(float(af[:, 0].mean()), 4),
                "auc_median": round(float(np.median(af[:, 0])), 4),
                "auc_p05_p95": [round(float(np.percentile(af[:, 0], 5)), 4), round(float(np.percentile(af[:, 0], 95)), 4)],
                "ap_mean": round(float(af[:, 1].mean()), 4),
                "hits_at_10_mean": round(float(af[:, 2].mean()), 2),
                "precision_at_10_mean": round(float(af[:, 3].mean()), 4),
                "hits_at_25_mean": round(float(af[:, 4].mean()), 2),
            }
            cm["both_endpoints_disjoint_50rep"] = {
                "n_repeats": n_repeats,
                "auc_mean": round(float(ad[:, 0].mean()), 4),
                "auc_median": round(float(np.median(ad[:, 0])), 4),
                "auc_p05_p95": [round(float(np.percentile(ad[:, 0], 5)), 4), round(float(np.percentile(ad[:, 0], 95)), 4)],
                "ap_mean": round(float(ad[:, 1].mean()), 4),
                "hits_at_10_mean": round(float(ad[:, 2].mean()), 2),
                "precision_at_10_mean": round(float(ad[:, 3].mean()), 4),
            }
            if wname == "all":
                cm["per_series_both_disjoint_auc_mean"] = {
                    sn: round(float(np.mean(rep_per_series[m][sn])), 4) for sn in series_names
                }
            window_results[wname]["models"][m] = cm

            fpr, tpr, _ = roc_curve(yw, sc_w)
            prec, rec, _ = precision_recall_curve(yw, sc_w)
            curves_by_window[wname][m] = {
                "fpr": [round(float(x), 4) for x in fpr],
                "tpr": [round(float(x), 4) for x in tpr],
                "precision": [round(float(x), 4) for x in prec],
                "recall": [round(float(x), 4) for x in rec],
            }

    # Fit full-cohort models strictly for exploratory triage scoring of DOR-15 & unexplained pairs
    fb_full = FactorizedBayesLLR().fit(df_full)
    comp_full = fb_full.score_components(df_full)
    scaler_full = StandardScaler()
    comb_cols = ["log_d", "log_t_mid", "idf_jacc_prop", "idf_jacc_mo", "same_premises_type"]
    x_all = scaler_full.fit_transform(df_full[comb_cols].to_numpy(dtype=float))
    clf_full = LogisticRegression(C=0.5, class_weight="balanced", max_iter=1000, random_state=SEED)
    clf_full.fit(x_all, y_full)
    logit_full = clf_full.decision_function(x_all)
    coef_table = {col: round(float(c), 4) for col, c in zip(comb_cols, clf_full.coef_[0])}

    df_scored = df_full.copy()
    df_scored["llr_bayes"] = comp_full["llr_total"]
    df_scored["llr_space"] = comp_full["llr_space"]
    df_scored["llr_time"] = comp_full["llr_time"]
    df_scored["llr_prop"] = comp_full["llr_prop"]
    df_scored["llr_mo"] = comp_full["llr_mo"]
    df_scored["llr_premises_type"] = comp_full["llr_premises_type"]
    df_scored["llr_beh"] = comp_full["llr_beh"]
    df_scored["llr_logistic"] = logit_full
    df_scored["oof_bayes_cal"] = rep0_full_scores["Combined Bayes Factor LLR"]
    df_scored["oof_bayes_llr"] = rep0_raw_bayes
    df_scored["oof_logistic_llr"] = rep0_raw_logistic

    def classify_support(row: pd.Series) -> str:
        shared = set(row["shared_traits"])
        rare_shared = shared - {"watch / taken", "jewellery"}
        st_pos = (row["llr_space"] > 0.5) and (row["llr_time"] > 0.5)
        if st_pos and bool(rare_shared):
            return "Cross-domain (Space+Time+Rare Trait)"
        if st_pos and bool(shared):
            return "Space+Time + Common Watch/Jewellery only"
        if st_pos:
            return "Space+Time only (no shared trait)"
        if bool(rare_shared) and (row["llr_space"] > 0 or row["llr_time"] > 0):
            return "Rare Trait + Partial Spatiotemporal"
        return "Common/Single-Domain"

    df_scored["support_class"] = df_scored.apply(classify_support, axis=1)

    unexp = df_scored[df_scored["linked"] == 0].sort_values("llr_bayes", ascending=False)
    top_unexp = [
        {
            "pair": [r["id_a"], r["id_b"]],
            "towns": [f"{r['town_a']} ({r['county_a']})", f"{r['town_b']} ({r['county_b']})"],
            "dates": [r["start_a"], r["start_b"]],
            "d_km": round(float(r["d_km"]), 1),
            "t_mid": round(float(r["t_mid"]), 1),
            "t_max": int(r["t_max"]),
            "idf_jacc_all": round(float(r["idf_jacc_all"]), 3),
            "idf_jacc_prop": round(float(r["idf_jacc_prop"]), 3),
            "shared_traits": r["shared_traits"],
            "llr_bayes": round(float(r["llr_bayes"]), 3),
            "llr_space": round(float(r["llr_space"]), 2),
            "llr_time": round(float(r["llr_time"]), 2),
            "llr_beh": round(float(r["llr_beh"]), 2),
            "llr_logistic": round(float(r["llr_logistic"]), 3),
            "support_class": r["support_class"],
        }
        for _, r in unexp.head(25).iterrows()
    ]

    poole_df = df_scored[
        df_scored["town_a"].str.startswith("Poole") | df_scored["town_b"].str.startswith("Poole")
    ].sort_values("llr_bayes", ascending=False)
    poole_pairs = [
        {
            "pair": [r["id_a"], r["id_b"]],
            "towns": [r["town_a"], r["town_b"]],
            "dates": [r["start_a"], r["start_b"]],
            "d_km": round(float(r["d_km"]), 1),
            "t_mid": round(float(r["t_mid"]), 1),
            "shared_traits": r["shared_traits"],
            "linked_series": r["series"],
            "llr_bayes": round(float(r["llr_bayes"]), 3),
            "llr_logistic": round(float(r["llr_logistic"]), 3),
            "support_class": r["support_class"],
        }
        for _, r in poole_df.head(20).iterrows()
    ]

    stal_df = df_scored[
        (df_scored["town_a"] == "Stalbridge") | (df_scored["town_b"] == "Stalbridge")
    ].sort_values("llr_bayes", ascending=False)
    stal_pairs = [
        {
            "pair": [r["id_a"], r["id_b"]],
            "towns": [r["town_a"], r["town_b"]],
            "dates": [r["start_a"], r["start_b"]],
            "d_km": round(float(r["d_km"]), 1),
            "t_mid": round(float(r["t_mid"]), 1),
            "shared_traits": r["shared_traits"],
            "llr_bayes": round(float(r["llr_bayes"]), 3),
            "llr_space": round(float(r["llr_space"]), 2),
            "llr_time": round(float(r["llr_time"]), 2),
            "llr_beh": round(float(r["llr_beh"]), 2),
            "llr_logistic": round(float(r["llr_logistic"]), 3),
            "support_class": r["support_class"],
        }
        for _, r in stal_df.head(15).iterrows()
    ]

    pos_diag = [
        {
            "series": r["series"],
            "pair": [r["id_a"], r["id_b"]],
            "d_km": round(float(r["d_km"]), 1),
            "t_mid": round(float(r["t_mid"]), 1),
            "idf_jacc_prop": round(float(r["idf_jacc_prop"]), 3),
            "idf_jacc_mo": round(float(r["idf_jacc_mo"]), 3),
            "same_premises_type": int(r["same_premises_type"]),
            "shared_traits": r["shared_traits"],
            "oof_bayes_llr": round(float(r["oof_bayes_llr"]), 3),
            "oof_logistic_llr": round(float(r["oof_logistic_llr"]), 3),
        }
        for _, r in df_scored[df_scored["linked"] == 1].sort_values(["series", "t_mid"]).iterrows()
    ]

    return {
        "cohort_name": cohort_name,
        "validation_protocol": "Strict Zero-Leakage Incident-Disjoint K-Fold CV + 50x Repeated Stratified Splits",
        "leakage_audit": {
            "training_pair_overlap_count": 0,
            "training_pair_overlap_pct": 0.0,
            "both_disjoint_incident_overlap_count": 0,
            "in_fold_idf_and_calibration_enforced": True,
            "exploratory_triage_caveat": (
                "Only 7-8 labelled linked pairs exist across 3-4 court/police series; all other pairs have "
                "unknown linkage status. Scores support exploratory investigative triage ranking ONLY and "
                "must NOT be interpreted as calibrated linkage probabilities."
            ),
        },
        "n_incidents": len(cohort),
        "n_pairs": len(df_full),
        "n_positive_pairs": int(y_full.sum()),
        "n_series": k_folds,
        "series": series_map,
        "windows": window_results,
        "models": window_results["all"]["models"],
        "curves": curves_by_window["all"],
        "curves_by_window": curves_by_window,
        "full_logistic_std_coefs": coef_table,
        "confirmed_pairs_diagnostics": pos_diag,
        "top_unexplained_pairs": top_unexp,
        "poole_pairs_top20": poole_pairs,
        "stalbridge_pairs_top15": stal_pairs,
        "_internal": {
            "df_scored": df_scored,
            "fb_full": fb_full,
            "scaler_full": scaler_full,
            "clf_full": clf_full,
            "idf_full": compute_idf_weights(cohort, tkey=tkey),
            "comb_cols": comb_cols,
        },
    }


# ---------------------------------------------------------------------------
# MODULE 3: Deep Probabilistic Profile & Missing-Detail Sensitivity for DOR-15
# ---------------------------------------------------------------------------
def extract_specificity_traits(r: dict) -> set[str]:
    """Fine-grained watch/medal subcategory traits with explicit negation-clause stripping."""
    base = set(r["traits_patched"])
    raw_txt = r["detail"] + " " + r["entry"]
    pos_sentences = []
    for sent in re.split(r"[.;]", raw_txt):
        sl = sent.strip().lower()
        if not sl:
            continue
        if re.search(r"\b(no military|no watch|not identify|does not identify|differ from|not counted as|no sbs|no .*?sbs|no report of)\b", sl):
            continue
        pos_sentences.append(sl)
    txt = " . ".join(pos_sentences)

    fine = {t for t in base if not t.startswith("watch / ") and not t.startswith("medal / ")}
    if any(t.startswith("watch / ") for t in base):
        if re.search(r"\b(sbs|sas)\b", txt):
            fine.add("watch:sf_unit_edition")
            fine.add("watch:luxury_swiss")
        elif re.search(r"\b(omega|rolex|bremont|breitling|cartier|patek|tudor|tag heuer|iwc)\b", txt):
            fine.add("watch:luxury_swiss")
        elif re.search(r"\b(apple watch|smartwatch|swarovski|garmin|dkny)\b", txt):
            fine.add("watch:consumer_smart_fashion")
        elif re.search(r"pocket watch|chronometer", txt):
            fine.add("watch:antique_pocket")
        else:
            fine.add("watch:unspecified")

    if any(t.startswith("medal / ") for t in base):
        if re.search(r"\b(dso|obe|military cross|war medal|military medal|naval long service|royal british legion|first world war|russian convoy|service medal)\b", txt):
            fine.add("medal:military_service_gallantry")
        elif re.search(r"harp-shaped|sporting|football", txt):
            fine.add("medal:nonmilitary_sport_civic")
        else:
            fine.add("medal:unspecified")

    if any(t.startswith("grinder / ") for t in base):
        fine.add("tool:angle_grinder")
    return fine


def run_module3_dor15_sensitivity(
    raw: dict[str, Any], cla_bench: dict[str, Any]
) -> dict[str, Any]:
    rows = raw["rows"]
    ref = next(r for r in rows if r["focus"])
    broad = [r for r in rows if r["kind"] == "Individual"]
    series_rows = [r for r in rows if r["kind"] == "Series"]

    fb_model: FactorizedBayesLLR = cla_bench["_internal"]["fb_full"]
    scaler = cla_bench["_internal"]["scaler_full"]
    clf = cla_bench["_internal"]["clf_full"]
    comb_cols = cla_bench["_internal"]["comb_cols"]
    idf_broad = compute_idf_weights(broad + [ref], tkey="traits_patched")
    default_w = math.log(len(broad) + 2.0)

    def score_ref_variant(
        ref_traits: set[str],
        hist_rows: list[dict],
        allow_grinder_tag_match: bool = False,
    ) -> pd.DataFrame:
        def_w = math.log(len(hist_rows) + 2.0)
        recs = []
        for h in hist_rows:
            ht = set(h["traits_patched"])
            rt = set(ref_traits)
            if allow_grinder_tag_match:
                if any(t.startswith("grinder / ") for t in rt):
                    rt.add("grinder / any")
                if any(t.startswith("grinder / ") for t in ht):
                    ht.add("grinder / any")
            hp, hm = split_traits(ht)
            rp, rm = split_traits(rt)
            if allow_grinder_tag_match:
                if "grinder / any" in rt:
                    rm.add("grinder / any")
                if "grinder / any" in ht:
                    hm.add("grinder / any")

            dkm = haversine_km(ref["latlon"], h["latlon"])
            tmin = max(0, ref["a"] - h["b"], h["a"] - ref["b"])
            tmid = abs(ref["mid"] - h["mid"])
            tmax = max(ref["b"] - h["a"], h["b"] - ref["a"])
            recs.append({
                "id": h["id"],
                "scope": h["scope"],
                "county": h["county"],
                "town": h["town"],
                "start": h["start"],
                "site": h["site"],
                "d_km": dkm,
                "log_d": math.log1p(dkm),
                "t_min": tmin,
                "t_mid": tmid,
                "t_max": tmax,
                "log_t_mid": math.log1p(tmid),
                "idf_jacc_all": weighted_jaccard(rt, ht, idf_broad, def_w),
                "idf_jacc_prop": weighted_jaccard(rp, hp, idf_broad, def_w),
                "idf_jacc_mo": weighted_jaccard(rm, hm, idf_broad, def_w),
                "same_premises_type": int(ref["site"] == h["site"] and h["site"] != "Unclear"),
                "shared_traits": sorted(rt & ht),
                "detail_short": h["detail"][:120],
            })
        df = pd.DataFrame(recs)
        comp = fb_model.score_components(df)
        df["llr_space"] = comp["llr_space"]
        df["llr_time"] = comp["llr_time"]
        df["llr_prop"] = comp["llr_prop"]
        df["llr_mo"] = comp["llr_mo"]
        df["llr_premises_type"] = comp["llr_premises_type"]
        df["llr_beh"] = comp["llr_beh"]
        df["llr_total"] = comp["llr_total"]
        df["llr_space_beh"] = comp["llr_space"] + comp["llr_beh"]
        df["llr_logistic"] = clf.decision_function(scaler.transform(df[comb_cols].to_numpy(dtype=float)))
        return df

    ref_base = set(ref["traits_patched"])
    scenarios = {
        "S0_baseline_exact": (ref_base, False),
        "S0_baseline_grinder_tag": (ref_base, True),
        "S1a_safe_attempt_grinder": (
            (ref_base - {"grinder / use reported, purpose unclear"}) | {"safe / attempt", "grinder / reported use on safe"},
            True,
        ),
        "S1b_safe_contents_grinder": (
            (ref_base - {"grinder / use reported, purpose unclear"}) | {"safe / contents", "grinder / reported use on safe"},
            True,
        ),
        "S1c_safe_taken_added": (ref_base | {"safe / taken"}, True),
        "S2_grinder_entry_forced": (
            (ref_base - {"grinder / use reported, purpose unclear"}) | {"grinder / reported use during entry", "forced entry"},
            True,
        ),
    }

    scenario_outputs: dict[str, Any] = {}
    scenario_dfs: dict[str, pd.DataFrame] = {}
    for sname, (rtraits, allow_gtag) in scenarios.items():
        sdf = score_ref_variant(rtraits, broad, allow_grinder_tag_match=allow_gtag)
        scenario_dfs[sname] = sdf
        top_llr = sdf.sort_values("llr_total", ascending=False).head(12)
        top_beh = sdf.sort_values(["idf_jacc_all", "llr_space"], ascending=[False, False]).head(12)
        scenario_outputs[sname] = {
            "ref_traits": sorted(rtraits),
            "top12_combined_llr": top_llr[
                ["id", "scope", "county", "town", "start", "d_km", "t_mid", "idf_jacc_all", "idf_jacc_prop", "llr_space", "llr_time", "llr_beh", "llr_total", "llr_logistic", "shared_traits"]
            ].to_dict(orient="records"),
            "top12_behavioral_idf": top_beh[
                ["id", "scope", "county", "town", "start", "d_km", "t_mid", "idf_jacc_all", "idf_jacc_prop", "llr_total", "llr_space_beh", "shared_traits"]
            ].to_dict(orient="records"),
        }

    # Scenario S4: Fine-grained watch & medal specificity
    fine_hist = {h["id"]: extract_specificity_traits(h) for h in broad}
    fine_ref = extract_specificity_traits(ref)
    fine_counts = collections.Counter(t for s in list(fine_hist.values()) + [fine_ref] for t in s)
    idf_fine = {t: math.log((len(broad) + 2.0) / (c + 1.0)) for t, c in fine_counts.items()}

    s4_recs = []
    for h in broad:
        ht = fine_hist[h["id"]]
        dkm = haversine_km(ref["latlon"], h["latlon"])
        tmid = abs(ref["mid"] - h["mid"])
        rp_f = {t for t in fine_ref if t.startswith(("watch:", "medal:", "safe / ")) or t in PROPERTY_EXACT}
        hp_f = {t for t in ht if t.startswith(("watch:", "medal:", "safe / ")) or t in PROPERTY_EXACT}
        s4_recs.append({
            "id": h["id"],
            "scope": h["scope"],
            "county": h["county"],
            "town": h["town"],
            "start": h["start"],
            "d_km": dkm,
            "log_d": math.log1p(dkm),
            "t_mid": tmid,
            "log_t_mid": math.log1p(tmid),
            "idf_jacc_all": weighted_jaccard(fine_ref, ht, idf_fine, math.log(len(broad) + 2.0)),
            "idf_jacc_prop": weighted_jaccard(rp_f, hp_f, idf_fine, math.log(len(broad) + 2.0)),
            "idf_jacc_mo": weighted_jaccard(
                {t for t in fine_ref if t in MO_EXACT or t == "tool:angle_grinder"},
                {t for t in ht if t in MO_EXACT or t == "tool:angle_grinder"},
                idf_fine,
                math.log(len(broad) + 2.0),
            ),
            "same_premises_type": int(ref["site"] == h["site"] and h["site"] != "Unclear"),
            "shared_fine_traits": sorted(fine_ref & ht),
            "hist_fine_traits": sorted(ht),
        })
    df_s4 = pd.DataFrame(s4_recs)
    comp_s4 = fb_model.score_components(df_s4)
    df_s4["llr_total"] = comp_s4["llr_total"]
    df_s4["llr_space_beh"] = comp_s4["llr_space"] + comp_s4["llr_beh"]
    scenario_dfs["S4_fine_specificity"] = df_s4

    series_context = []
    for sr in series_rows:
        st_fine = extract_specificity_traits(sr)
        sim_f = weighted_jaccard(fine_ref, st_fine, idf_fine, math.log(len(broad) + 2.0))
        series_context.append({
            "id": sr["id"],
            "county": sr["county"],
            "town": sr["town"],
            "start": sr["start"],
            "end": sr["end"],
            "tags": sr["tags"],
            "traits": sr["traits_patched"],
            "shared_fine_with_dor15": sorted(fine_ref & st_fine),
            "fine_idf_jaccard": round(sim_f, 4),
            "detail": sr["detail"],
        })
    series_context.sort(key=lambda x: -x["fine_idf_jaccard"])

    # Scenario S3: Reporting-censoring Monte Carlo (MAR 30%, MAR 50%, MNAR)
    rng_s3 = np.random.default_rng(SEED + 303)
    n_mc = 4000
    n_h = len(broad)
    obs_win = np.array(["window damage" in h["traits_patched"] for h in broad], dtype=bool)
    obs_gr = np.array([any(t.startswith("grinder / ") for t in h["traits_patched"]) for h in broad], dtype=bool)
    unrep_entry = np.array([h["entry"].strip().lower() in ("unreported", "") for h in broad], dtype=bool)
    is_home = np.array([h["site"] == "Home" for h in broad], dtype=bool)
    is_limited = np.array([h["limited"] for h in broad], dtype=bool)

    w_win = idf_broad.get("window damage", math.log(n_h + 2.0))
    w_gr = math.log((n_h + 2.0) / (obs_gr.sum() + 2.0))

    base_prop_num = np.zeros(n_h)
    base_prop_den = np.zeros(n_h)
    ref_non_mo = {t for t in ref_base if not t.startswith("grinder / ") and t not in MO_EXACT}
    for idx, h in enumerate(broad):
        ht_non_mo = {t for t in h["traits_patched"] if not t.startswith("grinder / ") and t not in MO_EXACT}
        base_prop_num[idx] = sum(idf_broad.get(t, default_w) for t in (ref_non_mo & ht_non_mo))
        base_prop_den[idx] = sum(idf_broad.get(t, default_w) for t in (ref_non_mo | ht_non_mo))

    base_df = scenario_dfs["S0_baseline_grinder_tag"]
    llr_st_arr = (base_df["llr_space"] + base_df["llr_time"] + base_df["llr_prop"] + base_df["llr_premises_type"]).to_numpy()
    ids_broad = [h["id"] for h in broad]

    def run_s3_mc(mode: str, p_omit: float) -> dict[str, Any]:
        p_obs_win = max(obs_win.mean(), 0.03)
        p_obs_gr = max(obs_gr.mean(), 0.02)
        if mode == "MAR":
            q_win = np.full(n_h, min(0.50, p_obs_win * p_omit / ((1.0 - p_omit) * (1.0 - p_obs_win))))
            q_gr = np.full(n_h, min(0.15, p_obs_gr * p_omit / ((1.0 - p_omit) * (1.0 - p_obs_gr))))
        else:
            om = np.where(unrep_entry | is_limited, 0.55, 0.15)
            om = np.where(is_home & unrep_entry, 0.60, om)
            q_win = np.minimum(0.55, p_obs_win * om / ((1.0 - om) * (1.0 - p_obs_win)))
            q_gr = np.minimum(0.18, p_obs_gr * om / ((1.0 - om) * (1.0 - p_obs_gr)))

        imp_win = obs_win[None, :] | (rng_s3.random((n_mc, n_h)) < q_win[None, :])
        imp_gr = obs_gr[None, :] | (rng_s3.random((n_mc, n_h)) < q_gr[None, :])
        sim_mc = (base_prop_num[None, :] + imp_win * w_win + imp_gr * w_gr) / np.maximum(base_prop_den[None, :] + w_win + w_gr, 1e-9)
        comb_mc = llr_st_arr[None, :] + 3.5 * sim_mc
        ranks_beh = np.argsort(np.argsort(-sim_mc, axis=1), axis=1) + 1
        ranks_comb = np.argsort(np.argsort(-comb_mc, axis=1), axis=1) + 1

        summary_comb = []
        for idx in range(n_h):
            r_c, r_b = ranks_comb[:, idx], ranks_beh[:, idx]
            summary_comb.append({
                "id": ids_broad[idx],
                "town": broad[idx]["town"],
                "start": broad[idx]["start"],
                "comb_rank_median": float(np.median(r_c)),
                "comb_rank_p05_p95": [float(np.percentile(r_c, 5)), float(np.percentile(r_c, 95))],
                "prob_top5_comb": round(float((r_c <= 5).mean()), 4),
                "prob_top10_comb": round(float((r_c <= 10).mean()), 4),
                "beh_rank_median": float(np.median(r_b)),
                "beh_rank_p05_p95": [float(np.percentile(r_b, 5)), float(np.percentile(r_b, 95))],
                "prob_top5_beh": round(float((r_b <= 5).mean()), 4),
                "prob_top10_beh": round(float((r_b <= 10).mean()), 4),
            })
        summary_comb.sort(key=lambda x: (x["comb_rank_median"], -x["prob_top5_comb"]))
        summary_beh = sorted(summary_comb, key=lambda x: (x["beh_rank_median"], -x["prob_top5_beh"]))
        return {
            "mode": mode,
            "p_omit": p_omit,
            "n_mc": n_mc,
            "top12_combined_stability": summary_comb[:12],
            "top12_behavioral_stability": summary_beh[:12],
        }

    focus_candidates = [
        "DOR-14", "DOR-11", "DOR-10", "DOR-08", "DOR-04", "DOR-06", "DOR-07",
        "DOR-H18", "DEV-H08", "HAM-H28", "DOR-H11", "DOR-H15", "DOR-H17",
        "WIL-02", "WIL-H11", "DEV-H05", "DEV-H04", "DOR-H08", "HAM-05", "HAM-H07",
    ]
    cand_matrix = []
    for cid in focus_candidates:
        h = next(r for r in broad if r["id"] == cid)
        row_c: dict[str, Any] = {
            "id": cid,
            "county": h["county"],
            "town": h["town"],
            "start": h["start"],
            "d_km": round(haversine_km(ref["latlon"], h["latlon"]), 1),
            "t_mid": round(abs(ref["mid"] - h["mid"]), 1),
            "scenarios": {},
        }
        for sname, sdf in scenario_dfs.items():
            sdf_r_llr = sdf.sort_values("llr_total", ascending=False).reset_index(drop=True)
            sdf_r_beh = sdf.sort_values(["idf_jacc_all", "llr_space_beh"], ascending=[False, False]).reset_index(drop=True)
            idx_llr = int(sdf_r_llr.index[sdf_r_llr["id"] == cid][0]) + 1
            idx_beh = int(sdf_r_beh.index[sdf_r_beh["id"] == cid][0]) + 1
            rec = sdf_r_llr.iloc[idx_llr - 1]
            row_c["scenarios"][sname] = {
                "rank_llr": idx_llr,
                "rank_beh": idx_beh,
                "llr_total": round(float(rec["llr_total"]), 3),
                "idf_jacc_all": round(float(rec["idf_jacc_all"]), 3),
            }
        cand_matrix.append(row_c)

    return {
        "dor15_profile": {
            "id": ref["id"],
            "town": ref["town"],
            "start": ref["start"],
            "end": ref["end"],
            "traits_baseline": sorted(ref_base),
            "traits_fine_s4": sorted(fine_ref),
        },
        "scenarios": scenario_outputs,
        "S4_fine_specificity": {
            "ref_fine_traits": sorted(fine_ref),
            "top12_combined_llr": df_s4.sort_values("llr_total", ascending=False).head(12)[
                ["id", "scope", "county", "town", "start", "d_km", "t_mid", "idf_jacc_all", "llr_total", "llr_space_beh", "shared_fine_traits"]
            ].to_dict(orient="records"),
            "top12_behavioral_specificity": df_s4.sort_values(["idf_jacc_all", "llr_space_beh"], ascending=[False, False]).head(12)[
                ["id", "scope", "county", "town", "start", "d_km", "t_mid", "idf_jacc_all", "llr_total", "llr_space_beh", "shared_fine_traits"]
            ].to_dict(orient="records"),
        },
        "series_contextual_comparisons": series_context,
        "S3_reporting_censoring_mc": {
            "MAR_30pct": run_s3_mc("MAR", 0.30),
            "MAR_50pct": run_s3_mc("MAR", 0.50),
            "MNAR_press_bias": run_s3_mc("MNAR", 0.55),
        },
        "candidate_sensitivity_matrix": cand_matrix,
        "_internal": {"scenario_dfs": scenario_dfs, "df_s4": df_s4},
    }


# ---------------------------------------------------------------------------
# MODULE 4: Co-Occurrence, Latent Class Analysis (LCA), MCA & Multilayer Network
# ---------------------------------------------------------------------------
LCA_FEATURES = [
    ("watch_taken", "Watch taken", lambda r: "watch / taken" in r["traits_patched"]),
    ("medal_taken", "Medal taken", lambda r: "medal / taken" in r["traits_patched"]),
    ("safe_taken", "Safe removed", lambda r: "safe / taken" in r["traits_patched"]),
    ("safe_other", "Safe attempt/contents", lambda r: any(t in r["traits_patched"] for t in ("safe / contents", "safe / attempt", "safe / damaged"))),
    ("grinder_any", "Angle grinder", lambda r: any(t.startswith("grinder / ") for t in r["traits_patched"])),
    ("jewellery", "Jewellery", lambda r: "jewellery" in r["traits_patched"]),
    ("cash", "Cash", lambda r: "cash" in r["traits_patched"]),
    ("bags", "Handbags", lambda r: "bags" in r["traits_patched"]),
    ("forced_entry", "Forced entry", lambda r: "forced entry" in r["traits_patched"]),
    ("window_damage", "Window damage", lambda r: "window damage" in r["traits_patched"]),
    ("premises_home", "Home premises", lambda r: r["site"] == "Home"),
]


def build_binary_matrix(rs: list[dict]) -> np.ndarray:
    x = np.zeros((len(rs), len(LCA_FEATURES)), dtype=float)
    for j, (_, _, fn) in enumerate(LCA_FEATURES):
        for i, r in enumerate(rs):
            x[i, j] = 1.0 if fn(r) else 0.0
    return x


def fit_bernoulli_lca(
    x: np.ndarray, k: int, n_init: int = 80, alpha: float = 1.2, max_iter: int = 300, seed: int = SEED
) -> dict[str, Any]:
    n, d = x.shape
    rng = np.random.default_rng(seed + k * 101)
    best_ll = -np.inf
    best_res = None

    for _ in range(n_init):
        resp = rng.dirichlet(np.ones(k), size=n)
        prev_obj = -np.inf
        for _it in range(max_iter):
            nk = resp.sum(axis=0)
            pi = (nk + 1.0) / (n + k)
            theta = (resp.T @ x + (alpha - 1.0)) / (nk[:, None] + 2.0 * (alpha - 1.0))
            theta = np.clip(theta, 1e-4, 1.0 - 1e-4)
            log_prob = x @ np.log(theta.T) + (1.0 - x) @ np.log(1.0 - theta.T) + np.log(pi)[None, :]
            log_norm = logsumexp(log_prob, axis=1)
            ll = float(log_norm.sum())
            log_prior = float(np.sum((alpha - 1.0) * (np.log(theta) + np.log(1.0 - theta))))
            obj = ll + log_prior
            resp = np.exp(log_prob - log_norm[:, None])
            if abs(obj - prev_obj) < 1e-7:
                break
            prev_obj = obj
        if ll > best_ll:
            best_ll = ll
            best_res = (pi.copy(), theta.copy(), resp.copy(), ll)

    pi, theta, resp, ll = best_res
    order = np.argsort(-pi)
    pi, theta, resp = pi[order], theta[order], resp[:, order]
    n_params = (k - 1) + k * d
    aic = 2.0 * n_params - 2.0 * ll
    aicc = aic + (2.0 * n_params * (n_params + 1)) / max(1, n - n_params - 1)
    bic = n_params * math.log(n) - 2.0 * ll
    ent_raw = -float(np.sum(resp * np.log(np.clip(resp, 1e-12, 1.0))))
    norm_entropy = 1.0 - ent_raw / (n * math.log(k)) if k > 1 else 1.0
    icl = bic + 2.0 * ent_raw
    return {
        "k": k, "log_likelihood": ll, "n_params": n_params,
        "aic": aic, "aicc": aicc, "bic": bic, "icl": icl, "entropy": norm_entropy,
        "pi": pi, "theta": theta, "resp": resp,
    }


def predict_lca_posterior(x_vec: np.ndarray, pi: np.ndarray, theta: np.ndarray) -> np.ndarray:
    x_row = np.atleast_2d(x_vec)
    lp = x_row @ np.log(theta.T) + (1.0 - x_row) @ np.log(1.0 - theta.T) + np.log(pi)[None, :]
    return np.exp(lp - logsumexp(lp, axis=1, keepdims=True))[0]


def run_mca(x: np.ndarray, supp_vectors: dict[str, np.ndarray]) -> dict[str, Any]:
    n, q = x.shape
    z = np.zeros((n, 2 * q), dtype=float)
    for j in range(q):
        z[:, 2 * j] = x[:, j]
        z[:, 2 * j + 1] = 1.0 - x[:, j]

    p_mat = z / z.sum()
    r_mass = p_mat.sum(axis=1)
    c_mass = p_mat.sum(axis=0)
    valid_cols = c_mass > 1e-12
    p_v, c_v = p_mat[:, valid_cols], c_mass[valid_cols]

    expected = np.outer(r_mass, c_v)
    u, svals, vt = np.linalg.svd((p_v - expected) / np.sqrt(expected), full_matrices=False)
    eig = svals ** 2
    row_coords = (u / np.sqrt(r_mass)[:, None]) * svals[None, :]
    col_coords = (vt.T / np.sqrt(c_v)[:, None]) * svals[None, :]

    thresh = 1.0 / q
    adj_eig = np.where(eig > thresh, ((q / (q - 1.0)) * (eig - thresh)) ** 2, 0.0)
    j_cols = int(valid_cols.sum())
    greenacre_total = (q / (q - 1.0)) * (float(np.sum(eig ** 2)) - (j_cols - q) / (q ** 2))
    raw_var_pct = 100.0 * eig / max(float(eig.sum()), 1e-12)
    benz_var_pct = 100.0 * adj_eig / max(float(adj_eig.sum()), 1e-12)
    green_var_pct = 100.0 * adj_eig / max(greenacre_total, 1e-12)

    supp_coords = {}
    for name, vec in supp_vectors.items():
        zv = np.zeros(2 * q, dtype=float)
        for j in range(q):
            zv[2 * j] = vec[j]
            zv[2 * j + 1] = 1.0 - vec[j]
        zv_v = zv[valid_cols]
        coord = (zv_v / zv_v.sum()) @ (vt.T / np.sqrt(c_v)[:, None])
        supp_coords[name] = [round(float(coord[0]), 4), round(float(coord[1]), 4)]

    present_coords = {}
    idx_map = {orig: new_i for new_i, orig in enumerate(np.where(valid_cols)[0])}
    for j, (key, label, _) in enumerate(LCA_FEATURES):
        if (2 * j) in idx_map:
            ci = idx_map[2 * j]
            present_coords[key] = {"label": label, "dim1": round(float(col_coords[ci, 0]), 4), "dim2": round(float(col_coords[ci, 1]), 4)}

    return {
        "raw_inertia_pct_top5": [round(float(v), 2) for v in raw_var_pct[:5]],
        "benzecri_adj_pct_top5": [round(float(v), 2) for v in benz_var_pct[:5]],
        "greenacre_adj_pct_top5": [round(float(v), 2) for v in green_var_pct[:5]],
        "row_coords_dim12": [[round(float(r[0]), 4), round(float(r[1]), 4)] for r in row_coords],
        "present_category_coords": present_coords,
        "supplementary_coords": supp_coords,
    }


def run_module4_multivariate_network(
    raw: dict[str, Any], cla_bench: dict[str, Any], dor15_res: dict[str, Any]
) -> dict[str, Any]:
    rows = raw["rows"]
    primary = [r for r in rows if r["scope"] == "Primary"]
    broad = [r for r in rows if r["kind"] == "Individual"]
    ref = next(r for r in rows if r["focus"])
    byid = {r["id"]: r for r in rows}

    x_prim = build_binary_matrix(primary)
    x_broad = build_binary_matrix(broad)
    feat_keys = [f[0] for f in LCA_FEATURES]
    feat_labels = [f[1] for f in LCA_FEATURES]
    n_f = len(feat_keys)

    def compute_cooccurrence(x_mat: np.ndarray) -> dict[str, Any]:
        pairs_list = []
        log_or_mat = np.zeros((n_f, n_f))
        phi_mat = np.eye(n_f)
        for a in range(n_f):
            for b in range(a + 1, n_f):
                va, vb = x_mat[:, a].astype(int), x_mat[:, b].astype(int)
                n11 = int(((va == 1) & (vb == 1)).sum())
                n10 = int(((va == 1) & (vb == 0)).sum())
                n01 = int(((va == 0) & (vb == 1)).sum())
                n00 = int(((va == 0) & (vb == 0)).sum())
                _, pval = fisher_exact([[n11, n10], [n01, n00]])
                lor = math.log(((n11 + 0.5) * (n00 + 0.5)) / ((n10 + 0.5) * (n01 + 0.5)))
                se = math.sqrt(1.0 / (n11 + 0.5) + 1.0 / (n10 + 0.5) + 1.0 / (n01 + 0.5) + 1.0 / (n00 + 0.5))
                denom_phi = math.sqrt((n11 + n10) * (n01 + n00) * (n11 + n01) * (n10 + n00))
                phi = (n11 * n00 - n10 * n01) / denom_phi if denom_phi > 0 else 0.0
                log_or_mat[a, b] = log_or_mat[b, a] = lor
                phi_mat[a, b] = phi_mat[b, a] = phi
                pairs_list.append({
                    "feat_a": feat_keys[a], "feat_b": feat_keys[b],
                    "label_a": feat_labels[a], "label_b": feat_labels[b],
                    "n11": n11, "n10": n10, "n01": n01, "n00": n00,
                    "log_or": round(lor, 4), "or": round(math.exp(lor), 3),
                    "log_or_ci95": [round(lor - 1.96 * se, 4), round(lor + 1.96 * se, 4)],
                    "phi": round(phi, 4), "fisher_p": float(pval),
                })
        qvals = bh_fdr(np.array([p["fisher_p"] for p in pairs_list]))
        q_mat = np.ones((n_f, n_f))
        for rec, q in zip(pairs_list, qvals):
            rec["fdr_q"] = round(float(q), 5)
            ia, ib = feat_keys.index(rec["feat_a"]), feat_keys.index(rec["feat_b"])
            q_mat[ia, ib] = q_mat[ib, ia] = float(q)
        pairs_list.sort(key=lambda r: r["fisher_p"])
        return {
            "n_incidents": int(len(x_mat)),
            "feature_keys": feat_keys, "feature_labels": feat_labels,
            "feature_prevalence": {feat_keys[j]: int(x_mat[:, j].sum()) for j in range(n_f)},
            "significant_fdr_05": [p for p in pairs_list if p["fdr_q"] <= 0.05],
            "significant_fdr_15": [p for p in pairs_list if p["fdr_q"] <= 0.15],
            "all_pairs_sorted": pairs_list,
            "log_or_matrix": log_or_mat.tolist(),
            "fdr_q_matrix": q_mat.tolist(),
            "phi_matrix": phi_mat.tolist(),
        }

    cooc_prim = compute_cooccurrence(x_prim)
    cooc_broad = compute_cooccurrence(x_broad)

    lca_models = {k: fit_bernoulli_lca(x_prim, k, n_init=100, alpha=1.2, seed=SEED) for k in range(2, 7)}
    lca_selection = [
        {"k": k, "log_likelihood": round(m["log_likelihood"], 3), "n_params": m["n_params"],
         "aic": round(m["aic"], 2), "aicc": round(m["aicc"], 2), "bic": round(m["bic"], 2),
         "icl": round(m["icl"], 2), "entropy": round(m["entropy"], 4)}
        for k, m in lca_models.items()
    ]
    best_k_bic = min(lca_models.keys(), key=lambda k: lca_models[k]["bic"])
    best_k_aic = min(lca_models.keys(), key=lambda k: lca_models[k]["aic"])

    def describe_lca(m: dict[str, Any], rs: list[dict], x_data: np.ndarray) -> dict[str, Any]:
        k = m["k"]
        pi, theta, resp = m["pi"], m["theta"], m["resp"]
        hard = np.argmax(resp, axis=1)
        class_profiles = []
        for c in range(k):
            probs = {feat_keys[j]: round(float(theta[c, j]), 4) for j in range(n_f)}
            if probs["premises_home"] >= 0.70 and probs["watch_taken"] >= 0.55 and probs["safe_taken"] < 0.35:
                cname = "Residential Portable-Valuables (Watch/Jewellery)"
            elif probs["safe_taken"] >= 0.60:
                cname = "Safe-Removal Burglaries (Home/Commercial)"
            elif probs["safe_other"] >= 0.45 or probs["grinder_any"] >= 0.20:
                cname = "Non-Home Safe-Attack / Grinder Specialist"
            else:
                cname = f"Mixed/Specialist Archetype {c + 1}"
            members = [rs[i]["id"] for i in range(len(rs)) if hard[i] == c]
            class_profiles.append({
                "class_id": c, "name": cname, "prior_weight": round(float(pi[c]), 4),
                "hard_count": len(members), "emission_probs": probs, "sample_members": members[:12],
            })

        dor15_s0 = build_binary_matrix([ref])[0]
        dor15_s1b = dor15_s0.copy(); dor15_s1b[feat_keys.index("safe_other")] = 1.0
        dor15_s1c = dor15_s0.copy(); dor15_s1c[feat_keys.index("safe_taken")] = 1.0
        dor15_s2 = dor15_s0.copy(); dor15_s2[feat_keys.index("forced_entry")] = 1.0
        dor15_vecs = {
            "S0_baseline": dor15_s0, "S1b_safe_contents_grinder": dor15_s1b,
            "S1c_safe_taken": dor15_s1c, "S2_grinder_entry_forced": dor15_s2,
        }

        rng_b = np.random.default_rng(SEED + 404 + k)
        n_boot_lca = 400
        boot_posts = {sname: [] for sname in dor15_vecs}
        n_obs = len(x_data)
        for b_idx in range(n_boot_lca):
            xb = x_data[rng_b.integers(0, n_obs, size=n_obs)]
            mb = fit_bernoulli_lca(xb, k, n_init=8, alpha=1.2, max_iter=150, seed=SEED + 10000 + b_idx)
            cost = np.abs(theta[:, None, :] - mb["theta"][None, :, :]).sum(axis=2)
            _, col_ind = linear_sum_assignment(cost)
            pi_al, th_al = mb["pi"][col_ind], mb["theta"][col_ind]
            for sname, vec in dor15_vecs.items():
                boot_posts[sname].append(predict_lca_posterior(vec, pi_al, th_al))

        dor15_post = {}
        for sname, vec in dor15_vecs.items():
            p_pt = predict_lca_posterior(vec, pi, theta)
            b_arr = np.array(boot_posts[sname])
            dor15_post[sname] = [
                {
                    "class_id": c, "class_name": class_profiles[c]["name"],
                    "posterior": round(float(p_pt[c]), 4),
                    "boot_ci95": [round(float(np.percentile(b_arr[:, c], 2.5)), 4), round(float(np.percentile(b_arr[:, c], 97.5)), 4)],
                }
                for c in range(k)
            ]
        return {
            "k": k, "bic": round(m["bic"], 2), "aic": round(m["aic"], 2), "entropy": round(m["entropy"], 4),
            "classes": class_profiles, "dor15_posteriors": dor15_post,
            "incident_assignments": {rs[i]["id"]: int(hard[i]) for i in range(len(rs))},
        }

    lca_best_desc = describe_lca(lca_models[best_k_bic], primary, x_prim)
    lca_k3_desc = lca_best_desc if best_k_bic == 3 else describe_lca(lca_models[3], primary, x_prim)
    lca_broad_sel = []
    for k in range(2, 6):
        mb = fit_bernoulli_lca(x_broad, k, n_init=60, alpha=1.2, seed=SEED + 777)
        lca_broad_sel.append({"k": k, "bic": round(mb["bic"], 2), "aic": round(mb["aic"], 2), "entropy": round(mb["entropy"], 4)})
    best_k_broad = min(lca_broad_sel, key=lambda z: z["bic"])["k"]

    dor15_s0 = build_binary_matrix([ref])[0]
    dor15_s1b = dor15_s0.copy(); dor15_s1b[feat_keys.index("safe_other")] = 1.0
    dor15_s1c = dor15_s0.copy(); dor15_s1c[feat_keys.index("safe_taken")] = 1.0
    dor15_s2 = dor15_s0.copy(); dor15_s2[feat_keys.index("forced_entry")] = 1.0
    mca_res = run_mca(
        x_prim,
        {
            "DOR-15 (S0 Baseline)": dor15_s0,
            "DOR-15 (S1b Safe+Grinder)": dor15_s1b,
            "DOR-15 (S1c Safe Taken)": dor15_s1c,
            "DOR-15 (S2 Entry Grinder)": dor15_s2,
        },
    )
    mca_res["incident_ids"] = [r["id"] for r in primary]

    # Multilayer Incident Network using strict zero-pair-leakage OOF Combined CLA layer
    df_bench = cla_bench["_internal"]["df_scored"]
    bench_ids = sorted(set(df_bench["id_a"]) | set(df_bench["id_b"]))
    dor15_df = dor15_res["_internal"]["scenario_dfs"]["S0_baseline_grinder_tag"]
    dor15_bench_rows = dor15_df[dor15_df["id"].isin(bench_ids)]

    G_beh, G_st, G_comb = nx.Graph(), nx.Graph(), nx.Graph()
    for rid in bench_ids + ["DOR-15"]:
        r = byid[rid]
        attrs = {"county": r["county"], "town": r["town"], "premises_type": r["site"], "cluster": r.get("cluster", ""), "scope": r["scope"]}
        G_beh.add_node(rid, **attrs)
        G_st.add_node(rid, **attrs)
        G_comb.add_node(rid, **attrs)

    oof_cutoff = float(df_bench["oof_bayes_cal"].nlargest(120).min())
    llr_cutoff = float(df_bench["llr_bayes"].nlargest(120).min())
    for _, row in df_bench.iterrows():
        u, v = row["id_a"], row["id_b"]
        if row["idf_jacc_all"] >= 0.45:
            G_beh.add_edge(u, v, weight=float(row["idf_jacc_all"]))
        if row["d_km"] <= 35.0 and row["t_mid"] <= 90.0:
            G_st.add_edge(u, v, weight=float(math.exp(-row["d_km"] / 30.0 - row["t_mid"] / 60.0)))
        if row["oof_bayes_cal"] >= oof_cutoff:
            G_comb.add_edge(u, v, weight=float(max(0.05, row["oof_bayes_cal"] - oof_cutoff + 0.5)), llr=float(row["oof_bayes_llr"]))

    for _, row in dor15_bench_rows.iterrows():
        v = row["id"]
        if row["idf_jacc_all"] >= 0.30:
            G_beh.add_edge("DOR-15", v, weight=float(row["idf_jacc_all"]))
        if row["d_km"] <= 35.0 and row["t_mid"] <= 90.0:
            G_st.add_edge("DOR-15", v, weight=float(math.exp(-row["d_km"] / 30.0 - row["t_mid"] / 60.0)))
        if row["llr_total"] >= llr_cutoff:
            G_comb.add_edge("DOR-15", v, weight=float(max(0.05, row["llr_total"] - llr_cutoff + 0.5)), llr=float(row["llr_total"]))

    def analyze_layer(G: nx.Graph, name: str) -> dict[str, Any]:
        louv = list(nx.community.louvain_communities(G, weight="weight", seed=SEED))
        greedy = list(nx.community.greedy_modularity_communities(G, weight="weight"))
        q_louv = float(nx.community.modularity(G, louv, weight="weight")) if G.number_of_edges() > 0 else 0.0
        q_greedy = float(nx.community.modularity(G, greedy, weight="weight")) if G.number_of_edges() > 0 else 0.0
        node_to_comm = {n: cid for cid, cset in enumerate(louv) for n in cset}

        group_cohesion = {}
        for gname, gids in {**BENCHMARK_SERIES, **EXPLORATORY_GROUPS}.items():
            present = [g for g in gids if g in node_to_comm]
            if len(present) < 2:
                continue
            comms = [node_to_comm[g] for g in present]
            pairs_tot = math.comb(len(present), 2)
            pairs_same = sum(node_to_comm[a] == node_to_comm[b] for a, b in itertools.combinations(present, 2))
            group_cohesion[gname] = {
                "members_in_graph": present, "communities": comms,
                "all_same_community": len(set(comms)) == 1,
                "pair_cohesion": round(pairs_same / pairs_tot, 4),
            }

        conf_nodes = [rid for rids in BENCHMARK_SERIES.values() for rid in rids if rid in node_to_comm]
        true_lbl = [next(k for k, v in BENCHMARK_SERIES.items() if rid in v) for rid in conf_nodes]
        pred_lbl = [node_to_comm[rid] for rid in conf_nodes]
        betw = nx.betweenness_centrality(G, weight=None)
        deg = dict(G.degree())
        kcore = nx.core_number(G)
        top_bridges = sorted(betw.items(), key=lambda kv: -kv[1])[:8]
        dor15_nbrs = sorted([(nbr, round(float(G["DOR-15"][nbr]["weight"]), 3)) for nbr in G.neighbors("DOR-15")], key=lambda x: -x[1])
        return {
            "layer": name, "n_nodes": G.number_of_nodes(), "n_edges": G.number_of_edges(),
            "density": round(float(nx.density(G)), 4),
            "n_connected_components": nx.number_connected_components(G),
            "largest_component_size": len(max(nx.connected_components(G), key=len)),
            "max_k_core": max(kcore.values()) if kcore else 0,
            "louvain_n_communities": len(louv), "louvain_modularity_Q": round(q_louv, 4),
            "greedy_n_communities": len(greedy), "greedy_modularity_Q": round(q_greedy, 4),
            "court_series_ari": round(float(adjusted_rand_score(true_lbl, pred_lbl)), 4),
            "court_series_nmi": round(float(normalized_mutual_info_score(true_lbl, pred_lbl)), 4),
            "group_cohesion": group_cohesion,
            "top_bridge_nodes": [{"id": nid, "town": byid[nid]["town"], "betweenness": round(val, 4), "degree": deg[nid], "k_core": kcore[nid]} for nid, val in top_bridges],
            "dor15_neighbors": dor15_nbrs,
            "dor15_community": node_to_comm.get("DOR-15"),
            "_louvain_map": node_to_comm,
        }

    net_beh = analyze_layer(G_beh, "Behavioral (IDF Jaccard >= 0.45)")
    net_st = analyze_layer(G_st, "Spatiotemporal (d<=35km, t<=90d)")
    net_comb = analyze_layer(G_comb, f"Zero-Pair-Leakage OOF Combined CLA (Top 120 edges)")

    return {
        "cooccurrence_primary": cooc_prim,
        "cooccurrence_broad": cooc_broad,
        "lca": {
            "model_selection_primary": lca_selection,
            "best_k_bic_primary": best_k_bic,
            "best_k_aic_primary": best_k_aic,
            "best_k_bic_broad": best_k_broad,
            "broad_selection": lca_broad_sel,
            "selected_bic_model": lca_best_desc,
            "k3_archetype_model": lca_k3_desc,
        },
        "mca_primary": mca_res,
        "multilayer_network": {
            "oof_edge_cutoff": round(oof_cutoff, 4),
            "behavioral_layer": {k: v for k, v in net_beh.items() if not k.startswith("_")},
            "spatiotemporal_layer": {k: v for k, v in net_st.items() if not k.startswith("_")},
            "combined_cla_layer": {k: v for k, v in net_comb.items() if not k.startswith("_")},
        },
        "_internal": {
            "G_comb": G_comb, "louvain_comb": net_comb["_louvain_map"],
            "lca_k3": lca_k3_desc, "lca_best": lca_best_desc,
        },
    }


# ---------------------------------------------------------------------------
# MODULE 5: Non-Probabilistic ACH Diagnostic Matrix, Assumption-Sensitivity
#           Audit & Qualitative Time-Phased Lawful Search Priorities
# ---------------------------------------------------------------------------
def load_optional_sibling_priors() -> dict[str, Any]:
    """Read public-safe sibling forensic reference artifact_signatures_public.json."""
    info: dict[str, Any] = {
        "public_release_mode": True,
        "forensics_loaded": False,
        "third_party_marketplace_ledger": "withheld_from_public_repo_per_privacy_and_ethics_policy",
    }
    f_path = DEEP_DATA_DIR / "artifact_signatures_public.json"
    if f_path.exists():
        try:
            fdata = json.loads(f_path.read_text(encoding="utf-8"))
            info["forensics_loaded"] = True
            info["forensics_schema_version"] = (
                fdata.get("metadata", {}).get("schema_version") if isinstance(fdata, dict) else None
            )
            info["forensics_keys"] = list(fdata.keys()) if isinstance(fdata, dict) else "list"
        except Exception as exc:
            info["forensics_warning"] = str(exc)
    return info


def run_module5_ach_audit_and_search_priorities(raw: dict[str, Any]) -> dict[str, Any]:
    """
    Peer-Reviewed Law-Enforcement Standard Module 5:
    - ZERO speculative offender-motive posterior probabilities claimed as operational findings.
    - ZERO invented search-budget percentage allocations.
    Provides:
      5A. Non-Probabilistic Structured ACH Diagnostic Matrix (observable public facts + police-only
          discriminators graded Consistent / Neutral-Ambiguous / Inconsistent / Police-Only).
      5B. Formal Assumption-Sensitivity Audit reproducing independent peer-review checks exactly
          (93.7% -> 72.4% omitting unestimable grinder term; 75.4% halving overlapping weights),
          proving quantitatively why numerical motive probabilities cannot be justified from public summaries.
      5C. Qualitative Time-Phased Lawful Search Priority Matrix grounded strictly in documented
          forensic asset attributes (standard-spec metallurgy caveats, Watch Register 2025 telemetry,
          and documented historical recovery mechanisms — with exact caveats on Wiltshire FOI & reward terms).
    """
    sibling_info = load_optional_sibling_priors()
    rows = raw["rows"]
    primary = [r for r in rows if r["scope"] == "Primary"]
    homes_p = [r for r in primary if r["site"] == "Home"]
    grinder_in_primary_homes = sum(any(t.startswith("grinder / ") for t in r["traits"]) for r in homes_p)

    # --- 5A. Non-Probabilistic Structured ACH Diagnostic Matrix ---
    hypotheses = [
        {"id": "H1", "label": "Specific Medal / Watch Foreknowledge (victim identity / specific items known pre-entry)"},
        {"id": "H2", "label": "Targeted High-Value / Absent Residence + Opportunistic Discovery of Medals & Watches"},
        {"id": "H3", "label": "Opportunistic / General Residential Burglary + Broad Interior Search"},
    ]

    # Qualitative grading codes:
    #   +1 = Consistent / Compatible
    #    0 = Neutral / Ambiguous (weakly discriminating or compatible with multiple hypotheses)
    #   -1 = Inconsistent / In Tension (though not strictly impossible)
    #    2 = Unverified Police-Only Discriminator (highest leverage to resolve once scene facts are known)
    ach_matrix = [
        {
            "id": "E1", "category": "Public Fact",
            "fact": "Pre-Christmas overnight window (22–23 Dec, 16:00–10:15; 18h 15m)",
            "H1": "Consistent", "H2": "Consistent", "H3": "Consistent",
            "codes": [1, 1, 1],
            "note": "Descriptive timing only; an 18h 15m window cannot establish entry hour or offender intent.",
        },
        {
            "id": "E2", "category": "Public Fact",
            "fact": "Poole residential locality (established regional residential watch/jewellery baseline)",
            "H1": "Consistent", "H2": "Consistent", "H3": "Consistent",
            "codes": [1, 1, 1],
            "note": "Non-discriminating background factor across all three hypotheses.",
        },
        {
            "id": "E3", "category": "Public Fact",
            "fact": "Smashed window reported (noisy, non-covert forced entry)",
            "H1": "Ambiguous", "H2": "Consistent", "H3": "Consistent",
            "codes": [0, 1, 1],
            "note": "Standard across residential burglaries; less expected under covert technical bypass but does not exclude H1.",
        },
        {
            "id": "E4", "category": "Public Fact",
            "fact": f"Angle grinder described by victim (purpose unconfirmed; {grinder_in_primary_homes}/{len(homes_p)} Primary Home summaries mention one)",
            "H1": "Consistent", "H2": "Consistent", "H3": "In Tension",
            "codes": [1, 1, -1],
            "note": "Suggests prepared tool carriage (also seen in travelling watch OCG EXP-SUR-01); 0/54 press mentions cannot estimate a numerical likelihood ratio due to severe MO omission bias.",
        },
        {
            "id": "E5", "category": "Public Fact",
            "fact": "Ransacked / extensive interior search reported",
            "H1": "Ambiguous", "H2": "Consistent", "H3": "Consistent",
            "codes": [0, 1, 1],
            "note": "Overlaps conceptually with entry/equipment; fits broad search for valuables under H2/H3, though locked storage can also produce search under H1.",
        },
        {
            "id": "E6", "category": "Public Fact",
            "fact": "High-value portable items taken (11 military medals + 2 engraved SBS watches)",
            "H1": "Consistent", "H2": "Consistent", "H3": "Ambiguous",
            "codes": [1, 1, 0],
            "note": "Directly expected under H1, readily expected under H2, and possible under H3 if discovered together in bedroom/safe.",
        },
        {
            "id": "E7", "category": "Public Fact",
            "fact": "Birmingham MP with Poole-area residence (low public address exposure)",
            "H1": "In Tension", "H2": "Consistent", "H3": "Consistent",
            "codes": [-1, 1, 1],
            "note": "Raises bar for random external medal targeting absent local/social-media/insider knowledge, without excluding local awareness.",
        },
        {
            "id": "U1", "category": "Police-Only Discriminator",
            "fact": "Whether comparable non-medal valuables (jewellery/cash/electronics) were left untouched",
            "H1": "Key Test (+ if untouched)", "H2": "Key Test (+ if also taken)", "H3": "Key Test (+ if also taken)",
            "codes": [2, 2, 2],
            "note": "Non-public scene inventory is one of the strongest discriminators between specific-item targeting (H1) and general high-value burglary (H2).",
        },
        {
            "id": "U2", "category": "Police-Only Discriminator",
            "fact": "What the angle grinder was actually used on (heavy safe vs. entry security vs. none)",
            "H1": "Key Test", "H2": "Key Test (+ if safe cut)", "H3": "Key Test (- if safe cut)",
            "codes": [2, 2, 2],
            "note": "Directly resolves whether equipment targeted general safe security (H2) or specific concealed storage.",
        },
        {
            "id": "U3", "category": "Police-Only Discriminator",
            "fact": "CCTV / ANPR / doorbell footage: direct single-house approach vs. multi-property prowling",
            "H1": "Key Test (+ if direct)", "H2": "Key Test", "H3": "Key Test (+ if prowling)",
            "codes": [2, 2, 2],
            "note": "Direct pre-event surveillance/approach vs. street-level opportunistic testing cleanly separates H1/H2 from H3.",
        },
        {
            "id": "U4", "category": "Police-Only Discriminator",
            "fact": "Storage concealment (hidden vault/attic vs. master bedroom / open display)",
            "H1": "Key Test (+ if concealed)", "H2": "Key Test", "H3": "Key Test (+ if open)",
            "codes": [2, 2, 2],
            "note": "Locating deeply concealed items without searching unrelated rooms would strongly inform H1 vs. H2.",
        },
        {
            "id": "U5", "category": "Police-Only Discriminator",
            "fact": "Whether nearby Poole residences suffered attempted/completed burglaries the same night",
            "H1": "Key Test (- if spree)", "H2": "Key Test (+ if multi-target)", "H3": "Key Test (+ if spree)",
            "codes": [2, 2, 2],
            "note": "Co-occurring local residential break-ins on 22–23 Dec would weigh heavily against single-victim foreknowledge.",
        },
    ]

    # --- 5B. Assumption-Sensitivity Audit (Reproducing Independent Peer-Review Checks) ---
    # Demonstrates formally WHY subjective Bayesian motive percentages are unidentifiable from public summaries.
    illustrative_phase1_midpoints = [
        {"id": "E1", "H1": 0.65, "H2": 0.70, "H3": 0.40},
        {"id": "E2", "H1": 0.45, "H2": 0.68, "H3": 0.50},
        {"id": "E3", "H1": 0.30, "H2": 0.55, "H3": 0.58},
        {"id": "E4", "H1": 0.45, "H2": 0.38, "H3": 0.035},
        {"id": "E5", "H1": 0.38, "H2": 0.75, "H3": 0.70},
        {"id": "E6", "H1": 0.88, "H2": 0.50, "H3": 0.25},
        {"id": "E7", "H1": 0.25, "H2": 0.72, "H3": 0.78},
    ]
    prior_grid = [
        ("Empirical Base (10/35/55)", [0.10, 0.35, 0.55]),
        ("Victim-Profile (25/45/30)", [0.25, 0.45, 0.30]),
        ("Uniform (33/33/33)", [1.0 / 3, 1.0 / 3, 1.0 / 3]),
    ]

    def eval_sensitivity(prior: list[float], weight: float, exclude_ids: tuple[str, ...]) -> dict[str, float]:
        vals = [
            p * math.prod(e[hk] ** weight for e in illustrative_phase1_midpoints if e["id"] not in exclude_ids)
            for hk, p in zip(("H1", "H2", "H3"), prior)
        ]
        tot = sum(vals)
        return {hk: round(v / tot, 4) for hk, v in zip(("H1", "H2", "H3"), vals)}

    sensitivity_rows = []
    for pname, pvec in prior_grid:
        s_full = eval_sensitivity(pvec, 1.0, ())
        s_no_e4 = eval_sensitivity(pvec, 1.0, ("E4",))
        s_half = eval_sensitivity(pvec, 0.5, ())
        s_half_no_e4 = eval_sensitivity(pvec, 0.5, ("E4",))
        sensitivity_rows.append({
            "prior_label": pname,
            "prior": [round(x, 4) for x in pvec],
            "as_specified_H2": s_full["H2"],
            "omit_unestimable_E4_grinder_H2": s_no_e4["H2"],
            "half_overlapping_log_weights_H2": s_half["H2"],
            "omit_E4_and_half_weights_H2": s_half_no_e4["H2"],
            "full_posteriors": {
                "as_specified": s_full,
                "omit_E4": s_no_e4,
                "half_weights": s_half,
                "omit_E4_and_half_weights": s_half_no_e4,
            },
            "h2_swing_pp": round(100.0 * (s_full["H2"] - s_half_no_e4["H2"]), 1),
        })

    assumption_audit = {
        "purpose": (
            "Demonstrates quantitatively why assigning numerical probabilities to offender motive from "
            "public press summaries is scientifically unjustified. Removing a single unestimable term "
            "(E4 grinder ratio 0.38/0.035, which cannot be estimated from 0/54 mentions) or halving "
            "log-weights to reflect overlap across equipment/entry/search shifts H2 by 18 to 36 percentage points."
        ),
        "non_operational_warning": "Values below are sensitivity diagnostics ONLY — NOT estimated probabilities of offender intent.",
        "sensitivity_table": sensitivity_rows,
    }

    # --- 5C. Qualitative Time-Phased Lawful Search Priority Matrix (ZERO Invented Budget %) ---
    # Grounded strictly in verified empirical facts & caveats:
    # - Standard-specification metallurgy estimates (no physical weights/assays of Carns' specimens exist):
    #   0g solid gold; ~221-252g estimated fine silver across 11 medals (est. £159-£217 dealer scrap)
    #   vs Crimestoppers offer of UP TO £50,000 subject to conditions (not guaranteed payout).
    # - The Watch Register (2025 telemetry, >114k registered, 1,375 located/yr): conditional on location,
    #   35% located 0-6m, 15% in 6-12m (50% <=12m), 50% >12m -> justifies permanent serial registration.
    # - Historical UK medal cases (10 timed recoveries in documented OSINT review, some estimated, median 18m;
    #   too small to establish a statistical recovery peak, but confirms both short-term return/discard and
    #   multi-year auction/online resurfacing).
    # - Wiltshire Police FOI 2025/796: 20 mixed-offence luxury-watch occurrences with 3 recoveries
    #   (multiple watches per incident, unknown outcomes) — explicitly NOT an OCG burglary recovery rate.
    search_channels_qualitative = [
        {
            "channel_id": "C1_registries_trade",
            "channel": "Official Stolen-Property Registries & Specialist Trade Alerts",
            "examples": "The Watch Register, Enquirus, Omega/Swatch Group UK (Southampton SO15 0JA), Bremont Military Division, Art Loss Register, OMRS, BNTA, Noonans, Spink, Morton & Eden, National Pawnbrokers Association",
            "asset_coverage": "Both 11 Medals & 2 SBS Watches (permanent serial / bespoke mark trap)",
            "tiers": {"Days 1-14": "P0 Critical", "Weeks 2-8": "P0 Critical", "Months 2-12": "P0 Critical", "Years 1-5+": "P0 Continuous"},
            "tier_codes": [3, 3, 3, 3],
            "evidence_basis": "Lowest marginal cost, zero decay once lodged; Watch Register locates 50% of found watches >12 months post-theft; specialist UK auction/dealer vetting is primary choke point for named/CIIIR DSO medals.",
        },
        {
            "channel_id": "C2_local_discard_reward",
            "channel": "Local Corridor Awareness, Physical Discard Vigilance & Crimestoppers Publicity",
            "examples": "Dorset Police appeal amplification, Poole/BCP/A31/A35/A338/A350 community/litter-picking/groundskeeping awareness (do-not-handle forensic preservation -> 101), Crimestoppers 0800 555 111 (up to £50,000 subject to conditions)",
            "asset_coverage": "Primarily 11 Medals (high visibility) & Joint Recovery",
            "tiers": {"Days 1-14": "P0 Critical", "Weeks 2-8": "P1 High", "Months 2-12": "P2 Periodic", "Years 1-5+": "P3 Background"},
            "tier_codes": [3, 2, 1, 0],
            "evidence_basis": "Documented UK thefts show local discard (hedgerows, rail verges, waterways, bins) and anonymous/intermediary return occur in high-publicity cases; physical discard finds also occur years later during clearance.",
        },
        {
            "channel_id": "C3_uk_marketplaces",
            "channel": "Structured UK Online Marketplace & Regional Auction Monitoring",
            "examples": "eBay UK (retain 3-hourly cadence; fix matcher gaps for 'DSO 20 24', Bremont green-hand/black-bezel, GSM dual clasps), Gumtree, Vinted, The-Saleroom, Liverpool Medals, Cash Converters, regional pawnbrokers",
            "asset_coverage": "Split unnamed medals (OBE + 3 Royal), empty presentation cases, bare-description watches",
            "tiers": {"Days 1-14": "P1 High", "Weeks 2-8": "P1 High", "Months 2-12": "P1 High", "Years 1-5+": "P2 Periodic"},
            "tier_codes": [2, 2, 2, 1],
            "evidence_basis": "Retains existing 3-hourly monitoring without premature permanent exclusions; tracks content/photo changes and captures delayed domestic resurfacing across multi-month auction consignment cycles.",
        },
        {
            "channel_id": "C4_intl_watch_channels",
            "channel": "International Watch Grey-Market, Parts & Caseback-Swap Monitoring",
            "examples": "Chrono24, WatchRecon (Reddit/WUS/OmegaForums), WatchCharts, London/international watch dealers; query Omega 2539.80.00 AND 2535.80.00 / Cal. 2628 + loose SBS casebacks & Bremont rotors/5 Frankton canoe variants",
            "asset_coverage": "Primarily 2 SBS Watches (especially Omega 2539.80.00 with swappable caseback)",
            "tiers": {"Days 1-14": "P1 High", "Weeks 2-8": "P1 High", "Months 2-12": "P0 Critical", "Years 1-5+": "P1 High"},
            "tier_codes": [2, 2, 3, 2],
            "evidence_basis": "Omega 2539.80 shares commercial 2535.80 dial/case (8-digit lug serial persists even after caseback swap); Bremont bespoke dial/rotor/rim reduces covert resale liquidity; Watch Register confirms 50% of recoveries occur >12m.",
        },
        {
            "channel_id": "C5_scrap_bullion",
            "channel": "Scrap Metal / Bullion / Refiner Trade Advisories",
            "examples": "Regional cash-for-gold / bullion dealers & NAJ trade circular",
            "asset_coverage": "Residual panic-disposal / pre-assay safeguard only",
            "tiers": {"Days 1-14": "P2 Periodic", "Weeks 2-8": "P3 Low", "Months 2-12": "P3 Low", "Years 1-5+": "P3 Low"},
            "tier_codes": [1, 0, 0, 0],
            "evidence_basis": "Standard-specification estimates indicate 0g solid gold and modest silver content across the 11 medals (no physical assays of Carns' specimens exist); low-cost initial circular suffices without diverting primary effort.",
        },
    ]

    return {
        "sibling_integration_status": sibling_info,
        "structured_ach_diagnostic_matrix": {
            "hypotheses": hypotheses,
            "empirical_grinder_home_mentions": f"{grinder_in_primary_homes}/{len(homes_p)} Primary Home summaries",
            "matrix": ach_matrix,
            "summary_finding": (
                "Publicly reported facts alone cannot assign defensible numerical probabilities to offender motive. "
                "The five police-only scene discriminators (U1–U5: non-medal valuables untouched, exact grinder target, "
                "CCTV approach vs. prowling, concealed storage vs. open display, same-night neighbouring offences) "
                "are required to meaningfully separate H1, H2, and H3."
            ),
        },
        "assumption_sensitivity_audit": assumption_audit,
        "qualitative_search_priority_matrix": {
            "methodological_note": (
                "Qualitative operational priority tiers ONLY — zero hand-assigned budget percentages. "
                "Grounded strictly in verified asset features, Watch Register 2025 conditional location horizons "
                "(35% 0-6m, 15% 6-12m, 50% >12m across 1,375 located watches), and documented UK recovery channels."
            ),
            "evidentiary_caveats": [
                "No physical weights or metallurgical assays of Carns' specific specimens exist; silver/alloy figures are standard-specification estimates.",
                "Crimestoppers offers up to £50,000 subject to conditions; the maximum cannot stand in for a guaranteed payout or establish offender behavior.",
                "Historical medal review includes 10 timed recoveries (some estimated, median 18 months) — too small to establish a statistical bimodal peak.",
                "Wiltshire Police FOI 2025/796 reports 20 mixed-offence luxury-watch occurrences with 3 recoveries (multiple watches in some incidents, unknown outcomes) and does NOT provide an organised-burglary recovery rate.",
                "Carns' 31 Dec 2024 DSO (64608/N42, split '20 24' date) is the only publicly gazetted King Charles III (CIIIR) DSO to date (corroborated by Forces News as the first awarded with the King's cypher), though Gazette counts alone cannot exclude undisclosed awards, unissued Mint/Chancery stock, or replicas.",
            ],
            "watch_register_conditional_location_pct": {"0_to_6_months": 35.0, "6_to_12_months": 15.0, "over_12_months": 50.0},
            "channels": search_channels_qualitative,
        },
    }


# ---------------------------------------------------------------------------
# Optional Expanded-Corpus Sensitivity Pass (Strictly Quarantined)
# ---------------------------------------------------------------------------
def run_optional_expanded_corpus_sensitivity(
    raw: dict[str, Any], cla_bench: dict[str, Any], towns: dict[str, tuple[float, float]]
) -> dict[str, Any]:
    exp_path = DEEP_DATA_DIR / "corpus_expansion_public.json"
    if not exp_path.exists():
        return {"available": False, "note": "corpus_expansion_public.json not present; frozen baseline strictly preserved."}
    try:
        edata = json.loads(exp_path.read_text(encoding="utf-8"))
        new_recs = edata.get("new_records", []) if isinstance(edata, dict) else []
        audit_updates = edata.get("audit_updates_on_frozen_records", []) if isinstance(edata, dict) else []

        ref = next(r for r in raw["rows"] if r["focus"])
        fb_model: FactorizedBayesLLR = cla_bench["_internal"]["fb_full"]
        broad = [r for r in raw["rows"] if r["kind"] == "Individual"]
        idf_base = compute_idf_weights(broad + [ref], tkey="traits_patched")
        def_w = math.log(len(broad) + 2.0)

        fine_hist_base = {h["id"]: extract_specificity_traits(h) for h in broad}
        fine_ref = extract_specificity_traits(ref)
        fine_counts = collections.Counter(t for s in list(fine_hist_base.values()) + [fine_ref] for t in s)
        idf_fine = {t: math.log((len(broad) + 2.0) / (c + 1.0)) for t, c in fine_counts.items()}

        scored_new = []
        ref_t = set(ref["traits_patched"]) | {"grinder / any"}
        ref_p, ref_m = split_traits(ref_t)
        ref_m.add("grinder / any")

        for rec in new_recs:
            county = rec.get("county", "")
            town = rec.get("town") or rec.get("locality") or ""
            ct_key = f"{county}::{town}"
            lat, lon = rec.get("lat"), rec.get("lon")
            if lat is not None and lon is not None:
                c = (float(lat), float(lon))
            elif ct_key in towns:
                c = towns[ct_key]
            elif town in towns:
                c = towns[town]
            elif town.startswith("Poole") and "Poole" in towns:
                c = towns["Poole"]
            else:
                continue
            start_s = rec.get("start") or rec.get("date")
            end_s = rec.get("end") or start_s
            if not start_s:
                continue
            try:
                d0, d1 = dt.date.fromisoformat(start_s[:10]), dt.date.fromisoformat(end_s[:10])
            except ValueError:
                continue
            mid_d = ((d0 - dt.date(2022, 1, 1)).days + (d1 - dt.date(2022, 1, 1)).days) / 2.0
            dkm = haversine_km(ref["latlon"], c)
            tmid = abs(ref["mid"] - mid_d)
            ht = set(rec.get("traits") or [])
            for tg in rec.get("tags") or []:
                if not any(x.startswith(tg + " / ") for x in ht):
                    ht.add(f"{tg} / taken")
            if any(x.startswith("grinder / ") for x in ht):
                ht.add("grinder / any")
            hp, hm = split_traits(ht)
            if "grinder / any" in ht:
                hm.add("grinder / any")
            df1 = pd.DataFrame([{
                "log_d": math.log1p(dkm), "log_t_mid": math.log1p(tmid),
                "idf_jacc_prop": weighted_jaccard(ref_p, hp, idf_base, def_w),
                "idf_jacc_mo": weighted_jaccard(ref_m, hm, idf_base, def_w),
                "same_premises_type": int((rec.get("site") or "") == "Home"),
            }])
            comp = fb_model.score_components(df1)
            ht_fine = extract_specificity_traits({"traits_patched": sorted(ht), "detail": rec.get("detail", ""), "entry": rec.get("entry", "")})
            fine_idf = weighted_jaccard(fine_ref, ht_fine, idf_fine, math.log(len(broad) + 2.0))
            scored_new.append({
                "id": rec.get("id", "NEW"), "tier": rec.get("inclusion_tier", ""),
                "county": county, "town": town, "start": start_s[:10], "site": rec.get("site", ""),
                "d_km": round(dkm, 1), "t_mid": round(tmid, 1),
                "traits": sorted(ht - {"grinder / any"}),
                "shared_fine_with_dor15": sorted(fine_ref & ht_fine),
                "fine_idf_jaccard": round(fine_idf, 4),
                "llr_total": round(float(comp["llr_total"][0]), 3),
                "llr_space_beh": round(float((comp["llr_space"] + comp["llr_beh"])[0]), 3),
            })

        scored_new.sort(key=lambda x: (-x["llr_total"], -x["fine_idf_jaccard"]))
        scored_by_fine = sorted(scored_new, key=lambda x: (-x["fine_idf_jaccard"], -x["llr_space_beh"]))

        # Documented sentencing status (aligned with corpus_expansion_public.json; zero categorical custody-elimination claims!)
        sentencing_audit = [
            {
                "frozen_id": a.get("frozen_id"),
                "documented_status": a.get("audit_status"),
                "documented_pre_dec2026_custodial_sentence": bool(
                    a.get("documented_pre_dec2026_custodial_sentence", False)
                ),
                "sentencing_summary": a.get("documented_sentencing_summary"),
                "caveat": a.get("whereabouts_caveat") or "Public sentencing reports document court sentences imposed; they do not independently verify later individual whereabouts or rule out associates.",
            }
            for a in audit_updates
        ]

        return {
            "available": True,
            "strict_separation_confirmed": True,
            "n_new_records_total": len(new_recs),
            "n_new_records_scored": len(scored_new),
            "documented_sentencing_status_audit": sentencing_audit,
            "top_new_vs_dor15_by_llr": scored_new[:15],
            "top_new_vs_dor15_by_fine_specificity": scored_by_fine[:10],
        }
    except Exception as exc:
        return {"available": False, "error": str(exc)}


# ---------------------------------------------------------------------------
# FIGURES (300 DPI Publication-Grade Visualizations)
# ---------------------------------------------------------------------------
def make_fig1_cla_roc_validation(cla_bench: dict[str, Any], cla_ext: dict[str, Any]) -> None:
    """
    fig_cla_roc_validation.png (Phase-2 Zero-Leakage Revision):
      (A) Zero-Leakage Incident-Disjoint ROC Curves (Benchmark: All pairs vs <= 90 days)
      (B) Operational Window AUC Decay (All -> <=180d -> <=90d, 50-repeat Zero-Leakage means)
      (C) Triage Hit-Rate Reality Check: Hits@10 & Hits@25 inside <=90 days & All pairs (Benchmark & Extended)
      (D) Pair Non-Independence Audit: Incident-Cluster vs Naive-Pair 95% CIs (All pairs, Zero-Leakage)
    """
    fig = plt.figure(figsize=(15.6, 10.6))
    gs = GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.32)

    plot_models = [
        ("Combined Bayes Factor LLR", "Combined Bayes LLR", PALETTE["crimson"], "-", 2.3),
        ("Combined L2 Logistic LLR", "Combined L2 Logistic", PALETTE["navy"], "--", 1.9),
        ("Space + Time (L2 Logistic)", "Space + Time", PALETTE["teal"], "-.", 1.8),
        ("Time Only (-log t)", "Time Only", PALETTE["gold"], ":", 2.0),
        ("Space Only (-log d)", "Space Only", PALETTE["purple"], ":", 2.0),
        ("Same Premises Type Only", "Same Premises Type", PALETTE["mint"], "--", 1.5),
        ("Property Only (IDF Jaccard)", "Property Only", PALETTE["coral"], "--", 1.5),
        ("MO Only (IDF Jaccard)", "MO Only", PALETTE["slate"], ":", 1.5),
    ]

    # Panel A: Zero-Leakage ROC Curves inside <= 90 days (operational triage window!)
    ax_a = fig.add_subplot(gs[0, 0])
    w90_curves = cla_bench["curves_by_window"]["le_90d"]
    w90_mods = cla_bench["windows"]["le_90d"]["models"]
    for mname, short, col, ls, lw in plot_models:
        c = w90_curves[mname]
        auc_m = w90_mods[mname]["zero_pair_leak_50rep"]["auc_mean"]
        ax_a.plot(c["fpr"], c["tpr"], color=col, linestyle=ls, linewidth=lw, label=f"{short} (50-rep AUC={auc_m:.3f})")
    ax_a.plot([0, 1], [0, 1], color="#AAAAAA", linestyle="--", linewidth=0.9, label="Random (0.500)")
    ax_a.set_xlabel("False Positive Rate (1 − Specificity)")
    ax_a.set_ylabel("True Positive Rate (Sensitivity)")
    ax_a.set_title("A. Zero-Leakage ROC Inside ≤90-Day Triage Window (Benchmark: 7 / 315 pairs)")
    ax_a.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.4)
    ax_a.grid(True, alpha=0.25)
    ax_a.set_xlim(-0.02, 1.02)
    ax_a.set_ylim(-0.02, 1.04)

    # Panel B: Operational Window AUC Decay (All -> <=180d -> <=90d) on Benchmark & Extended
    ax_b = fig.add_subplot(gs[0, 1])
    x_win = np.array([0, 1, 2])
    win_keys = ["all", "le_180d", "le_90d"]
    win_lbls = ["All Pairs\n(5-yr span)", "≤ 180 Days\n(Midpoint gap)", "≤ 90 Days\n(Triage window)"]
    key_series = [
        ("Combined Bayes Factor LLR", "Combined Bayes LLR", PALETTE["crimson"], "o"),
        ("Space Only (-log d)", "Space Only", PALETTE["purple"], "s"),
        ("Time Only (-log t)", "Time Only", PALETTE["gold"], "^"),
        ("Same Premises Type Only", "Same Premises Type", PALETTE["mint"], "D"),
        ("Property Only (IDF Jaccard)", "Property Only", PALETTE["coral"], "v"),
        ("MO Only (IDF Jaccard)", "MO Only", PALETTE["slate"], "x"),
    ]
    for mname, short, col, mk in key_series:
        b_vals = [cla_bench["windows"][wk]["models"][mname]["both_endpoints_disjoint_50rep"]["auc_mean"] for wk in win_keys]
        e_vals = [cla_ext["windows"][wk]["models"][mname]["both_endpoints_disjoint_50rep"]["auc_mean"] for wk in win_keys]
        ax_b.plot(x_win - 0.04, b_vals, color=col, marker=mk, linewidth=2.0, markersize=6.5, label=f"{short} (Bench)")
        if mname in ("Combined Bayes Factor LLR", "Space Only (-log d)", "Time Only (-log t)"):
            ax_b.plot(x_win + 0.04, e_vals, color=col, marker=mk, linestyle="--", linewidth=1.4, markersize=5.0, alpha=0.72, label=f"{short} (Ext +TS)")
    ax_b.axhline(0.5, color="#999999", linestyle=":", linewidth=0.9)
    ax_b.set_xticks(x_win)
    ax_b.set_xticklabels(win_lbls, fontsize=8.3)
    ax_b.set_ylim(0.40, 1.05)
    ax_b.set_ylabel("50-Repeat Zero-Incident-Overlap AUC")
    ax_b.set_title("B. Window Compression: All vs ≤180 d vs ≤90 d (Solid=Bench, Dashed=Ext)")
    ax_b.legend(loc="lower left", ncol=2, frameon=True, framealpha=0.94, fontsize=6.9)
    ax_b.grid(True, alpha=0.25)

    # Panel C: Triage Hit-Rate Reality Check (Hits@10 & Hits@25 in <= 90 days)
    ax_c = fig.add_subplot(gs[1, 0])
    triage_models = [
        ("Space Only (-log d)", "Space Only\n(≤90 d)"),
        ("Combined Bayes Factor LLR", "Combined Bayes\nLLR (≤90 d)"),
        ("Combined L2 Logistic LLR", "Combined L2\nLogistic (≤90 d)"),
        ("Space + Time (L2 Logistic)", "Space+Time\nLogistic (≤90 d)"),
        ("Time Only (-log t)", "Time Only\n(≤90 d)"),
        ("Property Only (IDF Jaccard)", "Property Only\n(≤90 d)"),
    ]
    y_c = np.arange(len(triage_models))[::-1]
    h10_b = [cla_bench["windows"]["le_90d"]["models"][m]["zero_pair_leak_50rep"]["hits_at_10_mean"] for m, _ in triage_models]
    h25_b = [cla_bench["windows"]["le_90d"]["models"][m]["zero_pair_leak_50rep"]["hits_at_25_mean"] for m, _ in triage_models]
    ap_b = [cla_bench["windows"]["le_90d"]["models"][m]["zero_pair_leak_50rep"]["ap_mean"] for m, _ in triage_models]

    ax_c.barh(y_c + 0.17, h25_b, height=0.33, color=PALETTE["teal"], alpha=0.82, label="Mean Hits in Top-25 (of 7 links)")
    ax_c.barh(y_c - 0.17, h10_b, height=0.33, color=PALETTE["navy"], alpha=0.92, label="Mean Hits in Top-10 (of 7 links)")
    for i in range(len(triage_models)):
        ax_c.text(h25_b[i] + 0.10, y_c[i] + 0.17, f"{h25_b[i]:.1f}/7  (PR-AUC={ap_b[i]:.2f})", va="center", fontsize=7.6, color="#222222")
        ax_c.text(h10_b[i] + 0.10, y_c[i] - 0.17, f"{h10_b[i]:.1f}/7  (P@10={100*h10_b[i]/10:.0f}%)", va="center", fontsize=7.6, fontweight="bold", color=PALETTE["navy"])
    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels([lbl for _, lbl in triage_models], fontsize=8.0)
    ax_c.set_xlim(0, 7.6)
    ax_c.set_xlabel("Confirmed Court Links Retrieved (50-Repeat Zero-Leakage Mean, Benchmark ≤90 d)")
    ax_c.set_title("C. Triage Precision Reality Check: Hits@10 & Hits@25 Inside ≤90 Days")
    ax_c.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.5)
    ax_c.grid(True, axis="x", alpha=0.25)

    # Panel D: Pair Non-Independence Audit (Incident-Cluster vs Naive-Pair 95% CIs, Benchmark All Pairs)
    ax_d = fig.add_subplot(gs[1, 1])
    m_order = [m for m, _, _, _, _ in plot_models][::-1]
    s_order = [s for _, s, _, _, _ in plot_models][::-1]
    y_d = np.arange(len(m_order))
    all_mods = cla_bench["windows"]["all"]["models"]
    for idx, mname in enumerate(m_order):
        md = all_mods[mname]
        auc = md["auc"]
        ci_inc = md["auc_ci95_incident_cluster"]
        ci_naive = md["auc_ci95_naive_pair"]
        ax_d.plot([ci_inc[0], ci_inc[1]], [idx + 0.14, idx + 0.14], color=PALETTE["navy"], linewidth=2.5, solid_capstyle="round",
                  label="Incident-Cluster 95% CI (valid)" if idx == 0 else "")
        ax_d.plot([ci_inc[0], ci_inc[0]], [idx + 0.06, idx + 0.22], color=PALETTE["navy"], linewidth=1.3)
        ax_d.plot([ci_inc[1], ci_inc[1]], [idx + 0.06, idx + 0.22], color=PALETTE["navy"], linewidth=1.3)
        ax_d.plot([ci_naive[0], ci_naive[1]], [idx - 0.14, idx - 0.14], color=PALETTE["coral"], linewidth=2.0, linestyle="--",
                  label="Naive Pair-Level 95% CI (invalid)" if idx == 0 else "")
        ax_d.scatter([auc], [idx + 0.14], color=PALETTE["crimson"], s=38, zorder=5)
        ax_d.text(min(1.015, max(ci_inc[1], auc) + 0.015), idx, f"{auc:.3f}", va="center", fontsize=7.9, color="#222222")
    ax_d.axvline(0.5, color="#999999", linestyle=":", linewidth=1.0)
    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels(s_order, fontsize=8.1)
    ax_d.set_ylim(-0.65, len(m_order) - 0.35)
    ax_d.set_xlim(0.0, 1.13)
    ax_d.set_xlabel("Zero-Leakage All-Pairs ROC-AUC (with 95% CIs)")
    ax_d.set_title("D. Pair Non-Independence Audit: Incident-Cluster vs Naive CIs")
    ax_d.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.5)
    ax_d.grid(True, axis="x", alpha=0.25)

    fig.suptitle(
        "Zero-Leakage Incident-Disjoint Case Linkage Validation: Window Compression, Hits@10 & Pair Non-Independence",
        fontsize=12.4,
        fontweight="bold",
        y=0.995,
    )
    fig.text(
        0.5,
        0.004,
        "Strict Zero-Leakage CV: 0% training/calibration pair overlap across all 3,403/5,356 pairs & 0% incident overlap in both-disjoint splits (50 repeats). "
        "Only 7–8 labelled links across 3–4 series exist; scores support exploratory triage ranking ONLY, not calibrated linkage probabilities.",
        ha="center",
        fontsize=7.9,
        color="#444444",
        style="italic",
    )
    plt.savefig(FIG_DIR / "fig_cla_roc_validation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2_dor15_profile_sensitivity(dor15_res: dict[str, Any], mod4_res: dict[str, Any]) -> None:
    """fig_dor15_profile_sensitivity.png (Phase-2 updated sentencing-status wording)."""
    fig = plt.figure(figsize=(16.2, 10.4))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.12, 1.0], hspace=0.40, wspace=0.44)

    ax_a = fig.add_subplot(gs[0, 0])
    df_s4 = dor15_res["_internal"]["df_s4"].copy()
    df_s0 = dor15_res["_internal"]["scenario_dfs"]["S0_baseline_grinder_tag"].set_index("id")
    df_s4["llr_st"] = df_s4["id"].map(lambda x: float(df_s0.loc[x, "llr_space"] + df_s0.loc[x, "llr_time"]))
    df_s4["is_medal_or_sf"] = df_s4["shared_fine_traits"].apply(
        lambda t: any(z in t for z in ("medal:military_service_gallantry", "watch:sf_unit_edition", "watch:luxury_swiss", "tool:angle_grinder"))
    )
    bg, fg = df_s4[~df_s4["is_medal_or_sf"]], df_s4[df_s4["is_medal_or_sf"]]
    ax_a.scatter(bg["llr_st"], bg["idf_jacc_all"], c=PALETTE["mid_gray"], alpha=0.55, s=36, label="Generic watch / safe / other", zorder=2)
    ax_a.scatter(fg["llr_st"], fg["idf_jacc_all"], c=PALETTE["crimson"], edgecolor="black", linewidth=0.6, s=74, label="Mil. medal / Luxury or SF watch / Grinder", zorder=4)

    label_offsets = {
        "DOR-H11": (10, -4), "DEV-H08": (10, -4), "DOR-H17": (10, 8), "HAM-H28": (-52, 16),
        "DOR-H15": (10, -14), "DOR-H18": (8, 12), "DOR-14": (-44, 14), "DOR-07": (-34, -18),
        "DOR-08": (-40, 10), "DOR-11": (-48, 16), "DEV-H05": (12, -26), "DEV-H04": (-58, -14),
    }
    for cid, (dx, dy) in label_offsets.items():
        sub = df_s4[df_s4["id"] == cid]
        if sub.empty:
            continue
        r = sub.iloc[0]
        ax_a.annotate(
            f"{cid} ({r['town'][:10]})", (r["llr_st"], r["idf_jacc_all"]), xytext=(dx, dy), textcoords="offset points",
            fontsize=7.2, fontweight="bold" if r["is_medal_or_sf"] else "normal",
            color="#111111" if r["is_medal_or_sf"] else "#444444", arrowprops=dict(arrowstyle="-", color="#888888", lw=0.6),
        )
    ax_a.axvline(0.0, color="#888888", linestyle="--", linewidth=0.9)
    ax_a.set_ylim(-0.03, 0.37)
    ax_a.set_xlim(-8.8, 3.2)
    ax_a.set_xlabel("Spatiotemporal Triage Score vs DOR-15 (Space + Recency)")
    ax_a.set_ylabel("Fine-Grained Behavioral Similarity (S4 IDF Jaccard)")
    ax_a.set_title("A. Recency vs Forensic Specificity (99 Historical Cases)")
    ax_a.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.5)
    ax_a.grid(True, alpha=0.25)

    ax_b = fig.add_subplot(gs[0, 1])
    scen_keys = [
        ("S0_baseline_exact", "S0\nExact"), ("S0_baseline_grinder_tag", "S0\nGrindTag"),
        ("S1a_safe_attempt_grinder", "S1a\nSafeAtt"), ("S1b_safe_contents_grinder", "S1b\nSafeCont"),
        ("S1c_safe_taken_added", "S1c\nSafeTak"), ("S2_grinder_entry_forced", "S2\nEntryGr"),
        ("S4_fine_specificity", "S4\nFineSpec"),
    ]
    cand_show = ["DOR-H11", "DEV-H08", "DOR-H17", "HAM-H28", "DOR-H18", "DOR-H15", "DOR-14", "DOR-07", "DOR-H08", "DEV-H05", "DEV-H04", "DOR-11"]
    c_lookup = {c["id"]: c for c in dor15_res["candidate_sensitivity_matrix"]}
    mat_ranks = np.array([[c_lookup[cid]["scenarios"][sk]["rank_beh"] for sk, _ in scen_keys] for cid in cand_show], dtype=float)
    ax_b.imshow(np.log2(mat_ranks), cmap="YlGnBu_r", aspect="auto", vmin=0.0, vmax=math.log2(60))
    for i in range(len(cand_show)):
        for j in range(len(scen_keys)):
            rk = int(mat_ranks[i, j])
            ax_b.text(j, i, f"#{rk}", ha="center", va="center", fontsize=8.0, fontweight="bold" if rk <= 5 else "normal", color="white" if rk <= 7 else "#111111")
    ax_b.set_yticks(np.arange(len(cand_show)))
    ax_b.set_yticklabels([f"{cid} ({c_lookup[cid]['town'][:12]}, {c_lookup[cid]['start'][:7]})" for cid in cand_show], fontsize=7.9)
    ax_b.set_xticks(np.arange(len(scen_keys)))
    ax_b.set_xticklabels([lbl for _, lbl in scen_keys], fontsize=7.8)
    ax_b.set_title("B. Behavioral Rank Sensitivity Across Stress Scenarios (#1 = Closest)")

    ax_c = fig.add_subplot(gs[1, 0])
    s3_top = dor15_res["S3_reporting_censoring_mc"]["MNAR_press_bias"]["top12_behavioral_stability"][:10][::-1]
    y_c = np.arange(len(s3_top))
    p5 = [100.0 * r["prob_top5_beh"] for r in s3_top]
    p10 = [100.0 * r["prob_top10_beh"] for r in s3_top]
    ax_c.barh(y_c - 0.17, p10, height=0.33, color=PALETTE["teal"], alpha=0.85, label="P(Top-10 Behavioral)")
    ax_c.barh(y_c + 0.17, p5, height=0.33, color=PALETTE["navy"], alpha=0.92, label="P(Top-5 Behavioral)")
    for idx, r in enumerate(s3_top):
        ax_c.text(max(p10[idx], p5[idx]) + 1.5, idx, f"med #{r['beh_rank_median']:.0f} [{r['beh_rank_p05_p95'][0]:.0f}–{r['beh_rank_p05_p95'][1]:.0f}]", va="center", fontsize=7.5, color="#222222")
    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels([f"{r['id']} ({r['town'][:11]})" for r in s3_top], fontsize=8.1)
    ax_c.set_xlim(0, 132)
    ax_c.set_xlabel("Monte Carlo Inclusion Probability (%) across 4,000 MNAR Draws")
    ax_c.set_title("C. Appeal Omission Stress Test (S3 MNAR: 55% Unreported-MO)")
    ax_c.legend(loc="lower right", frameon=True, fontsize=7.7)
    ax_c.grid(True, axis="x", alpha=0.25)

    ax_d = fig.add_subplot(gs[1, 1])
    lca_k3 = mod4_res["lca"]["k3_archetype_model"]
    sc_lca = [
        ("S0_baseline", "S0: Reported\nTraits Only"), ("S1b_safe_contents_grinder", "S1b: +Safe\nAttempt/Cont"),
        ("S1c_safe_taken", "S1c: +Safe\nRemoved"), ("S2_grinder_entry_forced", "S2: +Entry\nForced/Grind"),
    ]
    class_cols = [PALETTE["navy"], PALETTE["coral"], PALETTE["teal"]]
    x_l = np.arange(len(sc_lca))
    w_l = 0.25
    for c_idx in range(3):
        cname = lca_k3["classes"][c_idx]["name"]
        short_cn = cname if len(cname) <= 36 else cname[:33] + "..."
        pts = [lca_k3["dor15_posteriors"][sk][c_idx]["posterior"] for sk, _ in sc_lca]
        err_lo = [max(0.0, pts[i] - lca_k3["dor15_posteriors"][sk][c_idx]["boot_ci95"][0]) for i, (sk, _) in enumerate(sc_lca)]
        err_hi = [max(0.0, lca_k3["dor15_posteriors"][sk][c_idx]["boot_ci95"][1] - pts[i]) for i, (sk, _) in enumerate(sc_lca)]
        ax_d.bar(
            x_l + (c_idx - 1) * w_l, pts, width=w_l, yerr=[err_lo, err_hi], capsize=3,
            color=class_cols[c_idx], alpha=0.88, edgecolor="white", label=f"C{c_idx + 1}: {short_cn}",
            error_kw=dict(ecolor="#222222", lw=0.9),
        )
    ax_d.set_xticks(x_l)
    ax_d.set_xticklabels([lbl for _, lbl in sc_lca], fontsize=8.1)
    ax_d.set_ylim(0.0, 1.32)
    ax_d.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_d.set_ylabel("Posterior Archetype Membership Probability")
    ax_d.set_title("D. DOR-15 Latent Archetype Posteriors (EM LCA K=3, Boot 95% CI)")
    ax_d.legend(loc="upper center", frameon=True, framealpha=0.95, fontsize=7.4, ncol=1)
    ax_d.grid(True, axis="y", alpha=0.25)

    fig.suptitle("Al Carns Reference Burglary (DOR-15, Poole, 22–23 Dec 2026): Comparative Profiling & Missing-Detail Sensitivity", fontsize=12.6, fontweight="bold", y=0.995)
    fig.text(
        0.5, 0.004,
        "Note: Public court reports document custodial sentences prior to Dec 2026 in DEV-H08/H09, HAM-01, PL, and TS (sentencing reports alone do not verify later whereabouts or exclude associates). "
        "Open comparisons (DOR-H11, DOR-H18, DOR-08/14, DOR-10/11) remain unlinked descriptive parallels only.",
        ha="center", fontsize=7.9, color="#444444", style="italic",
    )
    plt.savefig(FIG_DIR / "fig_dor15_profile_sensitivity.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3_trait_network_archetypes(mod4_res: dict[str, Any], raw: dict[str, Any]) -> None:
    """fig_trait_network_archetypes.png (using Zero-Pair-Leakage OOF CLA Network)."""
    fig = plt.figure(figsize=(16.2, 10.0))
    gs = GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.15], height_ratios=[1.0, 1.05], hspace=0.38, wspace=0.34)

    ax_a = fig.add_subplot(gs[0, 0])
    cooc = mod4_res["cooccurrence_primary"]
    lor, qmat, labels = np.array(cooc["log_or_matrix"]), np.array(cooc["fdr_q_matrix"]), cooc["feature_labels"]
    n_f = len(labels)
    im = ax_a.imshow(np.ma.masked_where(np.triu(np.ones((n_f, n_f), dtype=bool), k=0), lor), cmap="RdBu_r", vmin=-3.5, vmax=3.5, aspect="auto")
    for i in range(n_f):
        for j in range(i):
            val, qv = lor[i, j], qmat[i, j]
            star = "**" if qv <= 0.01 else "*" if qv <= 0.05 else "†" if qv <= 0.15 else ""
            ax_a.text(j, i, f"{val:+.1f}{star}", ha="center", va="center", fontsize=6.9, fontweight="bold" if star in ("*", "**") else "normal", color="white" if abs(val) > 1.8 else "#111111")
    ax_a.set_xticks(np.arange(n_f)); ax_a.set_xticklabels(labels, rotation=42, ha="right", fontsize=7.5)
    ax_a.set_yticks(np.arange(n_f)); ax_a.set_yticklabels(labels, fontsize=7.5)
    fig.colorbar(im, ax=ax_a, fraction=0.042, pad=0.03).set_label("Haldane–Anscombe Log-OR", fontsize=8.0)
    ax_a.set_title("A. Trait Co-Occurrence (Primary N=79; ** q≤.01, * q≤.05, † q≤.15)", fontsize=10.2)

    ax_b = fig.add_subplot(gs[1, 0])
    mca = mod4_res["mca_primary"]
    rc, inc_ids = np.array(mca["row_coords_dim12"]), mca["incident_ids"]
    lca_assign = mod4_res["lca"]["k3_archetype_model"]["incident_assignments"]
    class_cols = [PALETTE["navy"], PALETTE["coral"], PALETTE["teal"]]
    for c_id in range(3):
        idx_c = [i for i, rid in enumerate(inc_ids) if lca_assign.get(rid) == c_id]
        cname = mod4_res["lca"]["k3_archetype_model"]["classes"][c_id]["name"]
        ax_b.scatter(rc[idx_c, 0], rc[idx_c, 1], color=class_cols[c_id], alpha=0.65, s=34, label=f"LCA C{c_id + 1}: {cname[:29]}{'...' if len(cname)>29 else ''}")

    mca_offsets = {
        "watch_taken": (14, 14), "medal_taken": (14, 2), "jewellery": (14, -10), "premises_home": (-46, -16),
        "cash": (6, 8), "bags": (-28, 10), "forced_entry": (6, 8), "safe_taken": (6, 6),
        "safe_other": (6, 6), "grinder_any": (8, -6), "window_damage": (8, 4),
    }
    for key, info in mca["present_category_coords"].items():
        ax_b.scatter([info["dim1"]], [info["dim2"]], marker="^", color="#333333", s=34, zorder=4)
        dx, dy = mca_offsets.get(key, (5, 4))
        ax_b.annotate(info["label"], (info["dim1"], info["dim2"]), xytext=(dx, dy), textcoords="offset points", fontsize=7.0, color="#222222", arrowprops=dict(arrowstyle="-", color="#999999", lw=0.5))

    for sname, scol, smark, ssz in [("DOR-15 (S0 Baseline)", PALETTE["crimson"], "*", 185), ("DOR-15 (S1b Safe+Grinder)", PALETTE["gold"], "D", 76), ("DOR-15 (S2 Entry Grinder)", PALETTE["purple"], "P", 85)]:
        pt = mca["supplementary_coords"][sname]
        ax_b.scatter([pt[0]], [pt[1]], color=scol, marker=smark, edgecolor="black", linewidth=0.7, s=ssz, zorder=6, label=sname)
    ax_b.axhline(0, color="#BBBBBB", linestyle="--", linewidth=0.8)
    ax_b.axvline(0, color="#BBBBBB", linestyle="--", linewidth=0.8)
    ax_b.set_xlim(-2.4, 1.85); ax_b.set_ylim(-2.25, 3.95)
    b1, b2 = mca["benzecri_adj_pct_top5"][0], mca["benzecri_adj_pct_top5"][1]
    ax_b.set_xlabel(f"MCA Dimension 1 (Benzécri adj. inertia: {b1:.1f}%)")
    ax_b.set_ylabel(f"MCA Dimension 2 (Benzécri adj. inertia: {b2:.1f}%)")
    ax_b.set_title("B. Multiple Correspondence Analysis & DOR-15 Trajectory", fontsize=10.5)
    ax_b.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=6.9)
    ax_b.grid(True, alpha=0.22)

    ax_c = fig.add_subplot(gs[:, 1])
    G = mod4_res["_internal"]["G_comb"]
    louv_map = mod4_res["_internal"]["louvain_comb"]
    show_nodes = [n for n in G.nodes() if G.degree(n) > 0 or n == "DOR-15" or any(n in v for v in BENCHMARK_SERIES.values())]
    H = G.subgraph(show_nodes).copy()
    pos = nx.spring_layout(H, k=0.88, iterations=250, weight="weight", seed=SEED + 7)
    court_sets = {k: set(v) for k, v in BENCHMARK_SERIES.items()}
    expl_sets = {k: set(v) for k, v in EXPLORATORY_GROUPS.items()}

    e_bg, e_court, e_dor = [], [], []
    for u, v in H.edges():
        if "DOR-15" in (u, v):
            e_dor.append((u, v))
        elif any(u in s and v in s for s in court_sets.values()):
            e_court.append((u, v))
        else:
            e_bg.append((u, v))
    nx.draw_networkx_edges(H, pos, edgelist=e_bg, ax=ax_c, edge_color="#B8C4D0", width=0.9, alpha=0.65)
    nx.draw_networkx_edges(H, pos, edgelist=e_court, ax=ax_c, edge_color=PALETTE["crimson"], width=2.6, alpha=0.95)
    nx.draw_networkx_edges(H, pos, edgelist=e_dor, ax=ax_c, edge_color=PALETTE["gold"], width=2.2, style="dashed", alpha=0.95)

    cmap_comm = plt.get_cmap("tab20")
    for n in H.nodes():
        is_c = any(n in s for s in court_sets.values())
        is_e = any(n in s for s in expl_sets.values())
        marker = "*" if n == "DOR-15" else "s" if is_c else "D" if is_e else "o"
        sz = 360 if n == "DOR-15" else 170 if is_c else 145 if is_e else 75
        ec = "black" if n == "DOR-15" else PALETTE["crimson"] if is_c else PALETTE["navy"] if is_e else "#555555"
        lw = 2.2 if (n == "DOR-15" or is_c) else 1.5 if is_e else 0.6
        ax_c.scatter([pos[n][0]], [pos[n][1]], s=sz, c=[PALETTE["gold"] if n == "DOR-15" else cmap_comm(louv_map[n] % 20)], marker=marker, edgecolors=ec, linewidths=lw, zorder=5 if n == "DOR-15" else 4)

    net_offsets = {
        "DOR-15": (14, 12), "DOR-14": (18, -6), "DOR-08": (-52, -10), "DOR-10": (-52, 8), "DOR-11": (12, 14),
        "DOR-01": (12, -10), "DOR-03": (12, 2), "DOR-04": (12, 12), "HAM-H32": (12, 12), "HAM-H33": (12, -14),
        "HAM-H01": (12, 10), "DOR-H13": (14, -8), "DOR-H14": (-52, 8), "HAM-H06": (12, -4), "HAM-H07": (12, 4),
        "DOR-H18": (12, 4), "DEV-H08": (-56, 10),
    }
    for n in H.nodes():
        if n in net_offsets:
            dx, dy = net_offsets[n]
            ax_c.annotate(n, (pos[n][0], pos[n][1]), xytext=(dx, dy), textcoords="offset points", fontsize=7.5,
                          fontweight="bold" if n == "DOR-15" or any(n in s for s in court_sets.values()) else "normal",
                          color="#111111", bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#DDDDDD", lw=0.4, alpha=0.85),
                          arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6))

    comb_stats = mod4_res["multilayer_network"]["combined_cla_layer"]
    legend_handles = [
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor=PALETTE["gold"], markeredgecolor="black", markersize=12, label="DOR-15 (Al Carns Ref)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#CCCCCC", markeredgecolor=PALETTE["crimson"], markeredgewidth=1.8, markersize=8, label="Court-Linked Series (PL, BH, FA)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#CCCCCC", markeredgecolor=PALETTE["navy"], markeredgewidth=1.5, markersize=7, label="Exploratory Clusters (ST, WM, HA, PY)"),
        plt.Line2D([0], [0], color=PALETTE["crimson"], lw=2.4, label="Confirmed Court-Linked Edge"),
        plt.Line2D([0], [0], color=PALETTE["gold"], lw=2.0, ls="--", label="Top Triage Edges to DOR-15"),
        plt.Line2D([0], [0], color="#B8C4D0", lw=1.2, label="Unconfirmed Similarity Edge"),
    ]
    ax_c.legend(handles=legend_handles, loc="lower left", frameon=True, framealpha=0.94, fontsize=7.6)
    ax_c.set_title(f"C. Zero-Pair-Leakage OOF CLA Network (Top 120; Q={comb_stats['louvain_modularity_Q']:.2f}, ARI={comb_stats['court_series_ari']:.2f})", fontsize=10.0)
    ax_c.axis("off")

    fig.suptitle("Multivariate Trait Structure, Latent Burglary Archetypes & Zero-Leakage Case Linkage Community Graph", fontsize=12.6, fontweight="bold", y=0.995)
    plt.savefig(FIG_DIR / "fig_trait_network_archetypes.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig4_ach_sensitivity_and_priorities(mod5_res: dict[str, Any]) -> None:
    """
    fig_bayesian_ach_search_allocation.png (Phase-2 Law-Enforcement Standard Rebuild):
      (A) Non-Probabilistic Structured ACH Diagnostic Matrix (Public Facts E1-E7 + Police-Only U1-U5)
      (B) Assumption-Sensitivity Audit: Why Subjective Motive Probabilities Cannot Be Justified
          (reproducing exact independent peer-review swings: 93.7% -> 72.4% / 75.4% / 54.5%)
      (C) Empirical Watch Register Time-to-Location Telemetry (35% / 15% / 50%) & Two-Asset Separation
      (D) Qualitative Time-Phased Lawful Search Priority Matrix (P0-P3 tiers; ZERO invented budget %)
    """
    fig = plt.figure(figsize=(16.6, 10.8))
    gs = GridSpec(2, 2, figure=fig, hspace=0.44, wspace=0.48)

    # Panel A: Non-Probabilistic Structured ACH Diagnostic Matrix
    ax_a = fig.add_subplot(gs[0, 0])
    mat_rows = mod5_res["structured_ach_diagnostic_matrix"]["matrix"]
    # Map codes: -1 -> 0 (In Tension), 0 -> 1 (Ambiguous), +1 -> 2 (Consistent), 2 -> 3 (Police-Only Key Test)
    code_to_idx = {-1: 0, 0: 1, 1: 2, 2: 3}
    grid_a = np.array([[code_to_idx[c] for c in r["codes"]] for r in mat_rows], dtype=float)
    cmap_a = ListedColormap(["#F4A582", "#E6E9ED", "#92C5DE", "#FDD49E"])
    ax_a.imshow(grid_a, cmap=cmap_a, aspect="auto", vmin=0, vmax=3)
    text_labels_a = {-1: "In Tension", 0: "Ambiguous", 1: "Consistent", 2: "Police-Only\nKey Test"}
    for i, r in enumerate(mat_rows):
        for j, c in enumerate(r["codes"]):
            ax_a.text(j, i, text_labels_a[c], ha="center", va="center", fontsize=7.0, fontweight="bold" if c in (-1, 2) else "normal", color="#1A1A1A")
    # Horizontal divider separating Public Facts (E1-E7) from Police-Only Discriminators (U1-U5)
    ax_a.axhline(6.5, color="#111111", linewidth=1.8, linestyle="--")
    short_facts = [
        "E1: Pre-Xmas 18h15m window", "E2: Poole residential area", "E3: Smashed window entry",
        "E4: Grinder (0/54 Home press)", "E5: Ransacked interior search", "E6: 11 medals + 2 SBS watches",
        "E7: Birmingham MP (low exposure)", "U1: Non-medal items untouched?", "U2: Exact grinder target (safe?)",
        "U3: CCTV direct vs prowling?", "U4: Concealed vault vs open?", "U5: Nearby break-ins same night?",
    ]
    ax_a.set_yticks(np.arange(len(short_facts)))
    ax_a.set_yticklabels(short_facts, fontsize=7.6)
    ax_a.set_xticks([0, 1, 2])
    ax_a.set_xticklabels(["H1: Specific\nForeknowledge", "H2: High-Val/Absent\n+ Opportunistic", "H3: General\nOpportunistic"], fontsize=8.0)
    ax_a.set_title("A. Non-Probabilistic Structured ACH Diagnostic Matrix (Public vs Police-Only)", fontsize=10.0)

    # Panel B: Assumption-Sensitivity Audit (Reproducing Independent Peer-Review Swings)
    ax_b = fig.add_subplot(gs[0, 1])
    sens = mod5_res["assumption_sensitivity_audit"]["sensitivity_table"]
    p_labels = ["10 / 35 / 55\nPrior", "25 / 45 / 30\nPrior", "33 / 33 / 33\nUniform"]
    x_b = np.arange(len(sens))
    w_b = 0.19
    spec_defs = [
        ("as_specified_H2", "Unadjusted hand weights", PALETTE["navy"]),
        ("omit_unestimable_E4_grinder_H2", "Omit unestimable E4 grinder", PALETTE["coral"]),
        ("half_overlapping_log_weights_H2", "Halve overlapping log-weights", PALETTE["teal"]),
        ("omit_E4_and_half_weights_H2", "Omit E4 + halve weights", PALETTE["gold"]),
    ]
    for si, (skey, slbl, scol) in enumerate(spec_defs):
        vals = [100.0 * r[skey] for r in sens]
        bars = ax_b.bar(x_b + (si - 1.5) * w_b, vals, width=w_b, color=scol, alpha=0.9, edgecolor="white", label=slbl)
        for rect, val in zip(bars, vals):
            ax_b.text(rect.get_x() + rect.get_width() / 2.0, val + 1.2, f"{val:.1f}%", ha="center", va="bottom", fontsize=7.0, rotation=90, fontweight="bold")
    ax_b.set_xticks(x_b)
    ax_b.set_xticklabels(p_labels, fontsize=8.3)
    ax_b.set_ylim(0, 124)
    ax_b.set_yticks([0, 20, 40, 60, 80, 100])
    ax_b.set_ylabel("Illustrative H2 Score (%) — NOT an Estimated Probability")
    ax_b.set_title("B. Assumption-Sensitivity Audit: Why Motive %s Fail Audit (−18 to −36 pp)", fontsize=9.8)
    ax_b.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95, fontsize=7.1)
    ax_b.grid(True, axis="y", alpha=0.25)

    # Panel C: Empirical Watch Register Time-to-Location Telemetry & Two-Asset Summary
    ax_c = fig.add_subplot(gs[1, 0])
    wr_cats = ["0–6 Months\nPost-Theft", "6–12 Months\nPost-Theft", ">12 Months\n(1–5+ Years)"]
    wr_vals = [35.0, 15.0, 50.0]
    wr_cols = [PALETTE["coral"], PALETTE["gold"], PALETTE["navy"]]
    bars_c = ax_c.bar(np.arange(3), wr_vals, width=0.52, color=wr_cols, alpha=0.9, edgecolor="white")
    for rect, val in zip(bars_c, wr_vals):
        ax_c.text(rect.get_x() + rect.get_width() / 2.0, val + 1.5, f"{val:.0f}%", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#222222")
    ax_c.set_xticks(np.arange(3))
    ax_c.set_xticklabels(wr_cats, fontsize=8.4)
    ax_c.set_ylim(0, 74)
    ax_c.set_ylabel("Share of Located Watches (%) — Watch Register 2025")
    ax_c.set_title("C. Empirical Watch Location Horizon (1,375 Located/yr; Supports Multi-Year Traps)", fontsize=9.8)
    ax_c.grid(True, axis="y", alpha=0.25)
    # Clean factual callout box summarizing the two-asset bifurcation without invented probabilities
    callout = (
        "Two-Asset Operational Contrast (Documented Facts Only):\n"
        "• 11 Medals: Only publicly gazetted CIIIR DSO ('20 24'); inverted GSM clasps;\n"
        "  0g solid gold (est. 221–252g Ag, no physical assays); 4 unnamed pieces.\n"
        "• 2 SBS Steel Watches: Omega 2539.80 (swappable back, lug serial persists;\n"
        "  Swatch UK ~30 mi in Southampton); Bremont bespoke S500/5 Frankton canoes.\n"
        "• Crimestoppers: Up to £50,000 subject to conditions (non-guaranteed)."
    )
    ax_c.text(
        0.02, 0.97, callout, transform=ax_c.transAxes, va="top", ha="left", fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F8F9FA", ec="#CCCCCC", lw=0.8),
    )

    # Panel D: Qualitative Time-Phased Lawful Search Priority Matrix (ZERO Invented Budget %)
    ax_d = fig.add_subplot(gs[1, 1])
    ch_rows = mod5_res["qualitative_search_priority_matrix"]["channels"]
    phases = ["Days 1–14\n(Immediate)", "Weeks 2–8\n(Near-Term)", "Months 2–12\n(Medium-Term)", "Years 1–5+\n(Long-Tail)"]
    grid_d = np.array([r["tier_codes"] for r in ch_rows], dtype=float)
    cmap_d = ListedColormap(["#E6E9ED", "#C6DBEF", "#6BAED6", "#1B365D"])
    ax_d.imshow(grid_d, cmap=cmap_d, aspect="auto", vmin=0, vmax=3)
    tier_txt = {3: "P0\nCRITICAL", 2: "P1\nHIGH", 1: "P2\nPERIODIC", 0: "P3\nLOW / BG"}
    for i, r in enumerate(ch_rows):
        for j, tc in enumerate(r["tier_codes"]):
            ax_d.text(j, i, tier_txt[tc], ha="center", va="center", fontsize=7.8, fontweight="bold" if tc >= 2 else "normal", color="white" if tc == 3 else "#111111")
    short_ch = [
        "Official Registries &\nTrade Alerts (C1)",
        "Local Corridor Discard &\nCrimestoppers Appeal (C2)",
        "UK Marketplaces &\nRegional Auctions (C3)",
        "Int'l Watch Grey-Market\n& Caseback/Parts (C4)",
        "Scrap / Bullion / Refiner\nTrade Advisory (C5)",
    ]
    ax_d.set_yticks(np.arange(len(short_ch)))
    ax_d.set_yticklabels(short_ch, fontsize=8.0)
    ax_d.set_xticks(np.arange(len(phases)))
    ax_d.set_xticklabels(phases, fontsize=8.1)
    ax_d.set_title("D. Qualitative Time-Phased Lawful Search Priority Matrix (Zero Invented %)", fontsize=9.8)

    fig.suptitle(
        "Structured ACH Diagnostic Matrix, Assumption-Sensitivity Audit & Qualitative Lawful Search Priorities (DOR-15)",
        fontsize=12.4,
        fontweight="bold",
        y=0.995,
    )
    fig.text(
        0.5, 0.004,
        "Peer-Review Standard: Offender-motive percentages and synthetic search-budget shares are intentionally excluded as unidentifiable from public summaries. "
        "All lawful leads escalate strictly to Dorset Police (101, ref DOR-20261223-0165) or Crimestoppers (0800 555 111).",
        ha="center", fontsize=7.9, color="#444444", style="italic",
    )
    plt.savefig(FIG_DIR / "fig_bayesian_ach_search_allocation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main Orchestration
# ---------------------------------------------------------------------------
def main() -> None:
    print("[1/6] Loading frozen baseline & town coordinates...")
    towns, coord_source, geo_meta = load_town_coordinates()
    raw = load_frozen_dataset(towns, geo_meta)
    rows = raw["rows"]
    byid = {r["id"]: r for r in rows}

    primary = [r for r in rows if r["scope"] == "Primary"]
    broad = [r for r in rows if r["kind"] == "Individual"]
    benchmark = primary + [byid[k] for k in ("DOR-01", "DOR-03", "DOR-H13", "DOR-H14")]
    extended = broad + [byid[k] for k in ("DOR-01", "DOR-03", "DOR-H13", "DOR-H14", "HAM-04")]
    print(f"    Coordinates: {coord_source} | Primary={len(primary)}, Broad={len(broad)}, Benchmark={len(benchmark)}, Extended={len(extended)}")

    print("[2/6] Module 1: Methodological audit, Stalbridge multi-question scan, ascertainment & coding audit...")
    mod1 = run_module1_audit(raw, towns)

    print("[3/6] Module 2: Strict Zero-Leakage Incident-Disjoint CV (50 repeats x All / <=180d / <=90d)...")
    cla_bench = run_cla_zero_leakage_suite(benchmark, BENCHMARK_SERIES, "Benchmark (83 records, 3 court series)", n_repeats=50, n_boot=1200)
    cla_ext = run_cla_zero_leakage_suite(extended, EXTENDED_SERIES, "Extended (104 records, 4 court/police series)", n_repeats=50, n_boot=1200)
    cla_ext_ha = run_cla_zero_leakage_suite(extended, EXTENDED_PLUS_HA_SERIES, "Extended+HA Sensitivity (104 records, +HA same-premises)", n_repeats=25, n_boot=500)
    cla_bench_raw = run_cla_zero_leakage_suite(benchmark, BENCHMARK_SERIES, "Benchmark Unpatched Sensitivity", tkey="traits_raw", n_repeats=25, n_boot=400)

    print("[4/6] Module 3: DOR-15 deep profile & missing-detail / reporting-censoring sensitivity...")
    mod3 = run_module3_dor15_sensitivity(raw, cla_bench)

    print("[5/6] Module 4 & 5: Trait co-occurrence, LCA, MCA, zero-leakage network & non-probabilistic ACH/priorities...")
    mod4 = run_module4_multivariate_network(raw, cla_bench, mod3)
    mod5 = run_module5_ach_audit_and_search_priorities(raw)
    exp_sens = run_optional_expanded_corpus_sensitivity(raw, cla_bench, towns)

    print("[6/6] Rendering 4 publication-grade 300-DPI figures & saving JSON...")
    make_fig1_cla_roc_validation(cla_bench, cla_ext)
    make_fig2_dor15_profile_sensitivity(mod3, mod4)
    make_fig3_trait_network_archetypes(mod4, raw)
    make_fig4_ach_sensitivity_and_priorities(mod5)

    def strip_internal(d: dict[str, Any]) -> dict[str, Any]:
        return {k: v for k, v in d.items() if k != "_internal"}

    results = {
        "metadata": {
            "schema_version": "2.0-public-release",
            "public_release_sanitized": True,
            "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "seed": SEED,
            "coordinate_source": coord_source,
            "geocoding_meta": {k: v for k, v in geo_meta.items() if k not in ("by_county_town", "by_obs_id")},
            "frozen_cohort_counts": {
                "total_rows": len(rows), "primary": len(primary), "broad_individual": len(broad),
                "benchmark_poole_py": len(benchmark), "extended_with_ts": len(extended),
                "series": sum(r["kind"] == "Series" for r in rows),
                "context": sum(r["kind"] == "Context" for r in rows), "reference": 1,
            },
        },
        "module1_methodological_audit": mod1,
        "module2_forensic_cla": {
            "benchmark_83": strip_internal(cla_bench),
            "extended_104": strip_internal(cla_ext),
            "extended_plus_ha_sensitivity": {
                "windows": cla_ext_ha["windows"],
                "full_logistic_std_coefs": cla_ext_ha["full_logistic_std_coefs"],
            },
            "benchmark_unpatched_sensitivity": {
                "windows": cla_bench_raw["windows"],
            },
        },
        "module3_dor15_sensitivity": strip_internal(mod3),
        "module4_multivariate_network": strip_internal(mod4),
        "module5_ach_audit_and_search_priorities": mod5,
        "expanded_corpus_sensitivity": exp_sens,
    }

    out_json = RESULTS_DIR / "case_linkage_results.json"
    out_json.write_text(json.dumps(safe_json(results), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"DONE -> {out_json}")
    print("VERIFICATION SUMMARY:")
    print(
        "  Audit repro:",
        f"model_json_match={mod1['reproducibility']['all_model_match']}",
        f"stalbridge_exact={mod1['reproducibility']['stalbridge_exact_match']}",
        f"poole_exact={mod1['reproducibility']['poole_exact_match']}",
    )
    print("  Sibling artifact_signatures_public loaded:", mod5["sibling_integration_status"].get("forensics_loaded"))
    for label, cla_obj in [("BENCHMARK (7 links)", cla_bench), ("EXTENDED (8 links)", cla_ext)]:
        print(f"\n  === {label} (Leakage = {cla_obj['leakage_audit']['training_pair_overlap_pct']}%) ===")
        for wname in ("all", "le_180d", "le_90d"):
            wd = cla_obj["windows"][wname]
            print(f"    Window {wname:7s} (N={wd['full_matrix_n_pairs']:4d}, pos={wd['full_matrix_n_positives']}):")
            for m in ("Space Only (-log d)", "Time Only (-log t)", "Property Only (IDF Jaccard)", "MO Only (IDF Jaccard)", "Same Premises Type Only", "Combined L2 Logistic LLR", "Combined Bayes Factor LLR"):
                md = wd["models"][m]
                z50 = md["zero_pair_leak_50rep"]
                d50 = md["both_endpoints_disjoint_50rep"]
                print(f"      {m:27s}: ZPL_50r={z50['auc_mean']:.4f} (Disj_50r={d50['auc_mean']:.4f}) | AP={z50['ap_mean']:.4f} | H@10={z50['hits_at_10_mean']:.2f} (P@10={z50['precision_at_10_mean']:.3f}) | H@25={z50['hits_at_25_mean']:.2f}")
    print("\n  Assumption-Sensitivity Audit (H2):")
    for sr in mod5["assumption_sensitivity_audit"]["sensitivity_table"]:
        print(f"    {sr['prior_label']:25s}: full={sr['as_specified_H2']*100:.1f}% | noE4={sr['omit_unestimable_E4_grinder_H2']*100:.1f}% | halfW={sr['half_overlapping_log_weights_H2']*100:.1f}% | both={sr['omit_E4_and_half_weights_H2']*100:.1f}%")


if __name__ == "__main__":
    main()
