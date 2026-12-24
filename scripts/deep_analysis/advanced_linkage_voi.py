#!/usr/bin/env python3
"""
Phase 4 Advanced Forensic Case Linkage, Specification Curve Analysis,
Reich-Porter Bayesian Hierarchical Linkage, Independent Prospective Validation,
Positive-Unlabelled (PU) Learning & Prior-Robust Bayesian Value-of-Information (VoI/EVSI).

Reference Case: Al Carns burglary (DOR-15, Poole area, Dorset, 22-23 Dec 2026;
Dorset Police ref DOR-20261223-0165).

Guardrails:
- Read-only on all frozen SHA256SUMS files and public_release/.
- Runs offline against portable repository paths relative to REPO_ROOT.
- Writes results/advanced_linkage_voi_results.json and 3 figures under figures/.
- Deterministic seed (20261224), portable relative-capable paths anchored to repo root.
- Strictly separates verified historical records from exploratory sensitivity analyses;
  never equates linkage score or shortlist rank with proof of common authorship.
- Zero OPSEC leaks (no personal service numbers, no residential addresses/postcodes, no private handles,
  no unconvicted suspect names).
"""

from __future__ import annotations

import collections
import datetime as dt
import itertools
import json
import math
from functools import lru_cache
from pathlib import Path
from statistics import median, pstdev
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit, gammaln, logsumexp
from scipy.stats import gamma as sp_gamma, kendalltau, spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.preprocessing import StandardScaler

# ---------------------------------------------------------------------------
# Portable Paths & Constants
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parents[2]
BASELINE_DIR = REPO_ROOT / "data" / "baseline"
DATA_DIR = REPO_ROOT / "data" / "deep_analysis"
STATS_DIR = REPO_ROOT / "results"
FIG_DIR = REPO_ROOT / "figures"

STATS_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

SEED = 20261224
EPS = 1e-9

SERIES = {
    "PL": ("DOR-01", "DOR-03", "DOR-04"),
    "BH": ("DOR-H13", "DOR-H14", "HAM-H01"),
    "FA": ("HAM-H32", "HAM-H33"),
}
EXTENDED_SERIES = {
    **SERIES,
    "TS": ("HAM-04", "DEV-01"),
}
JEWELLERY_PATCH = {"DEV-05", "DEV-H08", "HAM-H25", "SOM-H01", "WIL-H02", "SOM-H06", "DOR-H01"}

FOCAL_IDS = ["DOR-14", "DOR-11", "DOR-10", "DOR-07", "DOR-06", "DOR-H11", "DOR-08"]
FOCAL_BUNDLES = [
    ("DOR-14", "DOR-14 (Stalbridge Nov)"),
    ("DOR-10", "DOR-10/11 (West Moors)"),
    ("DOR-07", "DOR-07 (Penn Hill)"),
    ("DOR-06", "DOR-06 (Canford Heath E)"),
    ("DOR-H11", "DOR-H11 (W. Houghton)"),
    ("DOR-08", "DOR-08 (Stalbridge Aug)"),
]

PALETTE = {
    "navy": "#1B365D",
    "crimson": "#B2182B",
    "teal": "#008080",
    "gold": "#D99B00",
    "coral": "#E05A47",
    "purple": "#6A3D9A",
    "slate": "#4A607A",
    "gray": "#7F8C8D",
    "light_gray": "#D5DBDB",
    "green": "#2E7D32",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 10.6,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.3,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


# ---------------------------------------------------------------------------
# General Utilities
# ---------------------------------------------------------------------------
def safe_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): safe_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [safe_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, np.ndarray):
        return safe_json(obj.tolist())
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def haversine_km_rad(p1: tuple[float, float], p2: tuple[float, float]) -> float:
    u, v = p1
    w, z = p2
    val = math.sin((w - u) / 2.0) ** 2 + math.cos(u) * math.cos(w) * math.sin((z - v) / 2.0) ** 2
    return 12742.0176 * math.asin(min(1.0, math.sqrt(max(0.0, val))))


def haversine_km_deg(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    return haversine_km_rad(
        (math.radians(lat1), math.radians(lon1)),
        (math.radians(lat2), math.radians(lon2)),
    )


def compute_ranks(scores: dict[str, float]) -> dict[str, float]:
    vals = list(scores.items())
    return {
        i: 1.0 + sum(x > v + EPS for _, x in vals) + 0.5 * sum(abs(x - v) <= EPS for k, x in vals if k != i)
        for i, v in vals
    }


def date_bounds(bands: dict[str, tuple[float, float]]) -> dict[str, tuple[int, int]]:
    return {
        i: (
            1 + sum(l > hi + EPS for j, (l, h) in bands.items() if j != i),
            1 + sum(h >= lo - EPS for j, (l, h) in bands.items() if j != i),
        )
        for i, (lo, hi) in bands.items()
    }


def aggregate_bands(bands: dict[str, tuple[float, float]], grp: dict[str, list[str]]) -> dict[str, tuple[float, float]]:
    return {g: (max(bands[i][0] for i in ids), max(bands[i][1] for i in ids)) for g, ids in grp.items()}


def build_evidence_bundles(candidates: list[dict[str, Any]]) -> dict[str, list[str]]:
    """Connected components of shared source URLs or reference numbers (identical to Astra)."""
    parent = {r["id"]: r["id"] for r in candidates}

    def find(x: str) -> str:
        while parent[x] != x:
            x = parent[x]
        return x

    seen: dict[str, str] = {}
    for r in candidates:
        i = r["id"]
        tokens = [s["url"].split("#")[0].rstrip("/") for s in r.get("sources", []) if s.get("url")] + [
            (r.get("ref") or "").strip()
        ]
        for tok in tokens:
            if tok:
                other = seen.setdefault(tok, i)
                a, b = sorted((find(i), find(other)))
                parent[b] = a
    grp: dict[str, list[str]] = collections.defaultdict(list)
    for i in parent:
        grp[find(i)].append(i)
    return {k: sorted(v) for k, v in grp.items()}


def load_data() -> dict[str, Any]:
    """Load frozen baseline register, geocoded WGS84 centroids, OSRM matrix & published Phase-2/3 reference."""
    obs_path = BASELINE_DIR / "observations.json"
    geo_path = DATA_DIR / "geocoded_towns.json"
    osrm_path = DATA_DIR / "osrm_pairwise_cache.json"
    ref_res_path = STATS_DIR / "case_linkage_results.json"

    raw_obs = json.loads(obs_path.read_text(encoding="utf-8"))
    geo = json.loads(geo_path.read_text(encoding="utf-8"))
    by_oid = geo["by_observation_id"]
    osrm = json.loads(osrm_path.read_text(encoding="utf-8")) if osrm_path.exists() else None
    saved_ref = json.loads(ref_res_path.read_text(encoding="utf-8")) if ref_res_path.exists() else None

    rows = raw_obs["rows"]
    for r in rows:
        i = r["id"]
        r["a"] = dt.date.fromisoformat(r["start"]).toordinal()
        r["b"] = dt.date.fromisoformat(r["end"]).toordinal()
        r["mid"] = (r["a"] + r["b"]) / 2.0
        r["year"] = int(r["start"][:4])
        pt = by_oid[i]
        r["lat"] = float(pt["lat"])
        r["lon"] = float(pt["lon"])
        r["point"] = (math.radians(r["lat"]), math.radians(r["lon"]))
        r["road_km_from_poole"] = float(pt.get("road_distance_km_from_poole", 0.0))
        traits = set(r["traits"]) | ({"jewellery"} if i in JEWELLERY_PATCH else set())
        r["traits_patched"] = sorted(traits)
        r["props"] = {
            t for t in traits if t.startswith(("watch / ", "medal / ", "safe / ")) or t in ("cash", "bags", "jewellery")
        }
        r["mo"] = {t for t in traits if t.startswith("grinder / ") or t in ("forced entry", "window damage")}
        r["tool"] = any(t.startswith("grinder / ") for t in traits)

    ix = {r["id"]: r for r in rows}
    hist = [r for r in rows if r["kind"] == "Individual"]
    primary = [r for r in rows if not r["omit"] and not r["focus"]]
    train = primary + [ix[k] for k in ("DOR-01", "DOR-03", "DOR-H13", "DOR-H14")]
    query = ix["DOR-15"]
    bundles = build_evidence_bundles(hist)
    owners = {i: k for k, ids in bundles.items() for i in ids}

    assert len(rows) == 115 and len(hist) == 99 and len(train) == 83 and len({r["id"] for r in train}) == 83
    assert len(bundles) == 96

    return {
        "rows": rows,
        "ix": ix,
        "hist": hist,
        "primary": primary,
        "train": train,
        "query": query,
        "bundles": bundles,
        "owners": owners,
        "osrm": osrm,
        "saved_ref": saved_ref,
        "geo": geo,
    }


def pair_distance_km(a: dict[str, Any], b: dict[str, Any], loc: str, osrm: dict[str, Any] | None) -> float:
    if loc == "grid_10km":
        return math.dist(a["grid"], b["grid"])
    if loc == "osrm_driving_km" and osrm is not None:
        o2i = osrm["obs_to_idx"]
        if a["id"] in o2i and b["id"] in o2i:
            return float(osrm["distance_km"][o2i[a["id"]]][o2i[b["id"]]])
        # Fallback if external observation: geodesic * empirical 1.29 road detour
        return 1.29 * haversine_km_rad(a["point"], b["point"])
    return haversine_km_rad(a["point"], b["point"])


def compute_idf(items: list[dict[str, Any]]) -> dict[str, float]:
    counts = collections.Counter(v for i in items for v in i["props"])
    return {v: math.log((len(items) + 1.0) / (n + 1.0)) for v, n in counts.items()}


def pair_raw_features(
    a: dict[str, Any],
    b: dict[str, Any],
    loc: str,
    idf: dict[str, float],
    osrm: dict[str, Any] | None,
    coarse_tool: bool = False,
    ablate_property: bool = False,
) -> tuple[float, float, float, int, int, float, float]:
    """Return (log_d, log_t, idf_prop, mo_match, same_premises, raw_d_km, raw_t_days)."""
    dkm = pair_distance_km(a, b, loc, osrm)
    tdays = abs(a["mid"] - b["mid"])
    if ablate_property:
        prop_sim = 0.0
    else:
        both = a["props"] & b["props"]
        union = a["props"] | b["props"]
        den = sum(idf.get(v, math.log(101.0)) for v in sorted(union))
        prop_sim = sum(idf.get(v, math.log(101.0)) for v in sorted(both)) / den if den > 0 else 0.0
    matched_mo = int(bool(a["mo"] & b["mo"]) or (coarse_tool and a["tool"] and b["tool"]))
    same_prem = int(a["site"] == b["site"] and a["site"] != "Unclear")
    return math.log1p(dkm), math.log1p(tdays), prop_sim, matched_mo, same_prem, dkm, tdays


# ---------------------------------------------------------------------------
# Scorer Implementations
# ---------------------------------------------------------------------------
def _exact_kde_component(pos: list[float], neg: list[float], bp: float, floor: float, lim: float):
    """Exact univariate Gaussian KDE LLR matching published case_linkage.py & Astra carns_rank_audit.py."""
    bn = max(floor, pstdev(neg) * (len(neg) ** (-0.2)))

    def make_density(xs: list[float], bw: float):
        n = float(len(xs))
        terms = [(x, math.log(k / n) - math.log(bw)) for x, k in collections.Counter(xs).items()]

        def calc(x: float) -> float:
            vals = [a - 0.5 * ((x - v) / bw) ** 2 for v, a in terms]
            m = max(vals)
            return m + math.log(sum(math.exp(q - m) for q in vals))

        return calc

    yes_fn, no_fn = make_density(pos, bp), make_density(neg, bn)

    @lru_cache(maxsize=None)
    def score(x: float) -> float:
        return min(lim, max(-lim, yes_fn(x) - no_fn(x)))

    return score


def _binary_llr_fn(pos: list[int], neg: list[int]):
    a = (sum(pos) + 1.5) / (len(pos) + 3.0)
    b = (sum(neg) + 1.5) / (len(neg) + 3.0)
    v1 = math.log(a / b)
    v0 = math.log((1.0 - a) / (1.0 - b))
    return lambda x: v1 if x else v0


class NaiveBayesKDEModel:
    """Exact published Factorized Bayes KDE LLR model."""

    def __init__(self, include_behavior: bool = True, include_property: bool = True):
        self.include_behavior = include_behavior
        self.include_property = include_property
        self.fns: list[Any] = []
        self.n_pos = 0
        self.n_neg = 0

    def fit(self, pos_feats: list[tuple], neg_feats: list[tuple]) -> "NaiveBayesKDEModel":
        self.n_pos = len(pos_feats)
        self.n_neg = len(neg_feats)
        pp = list(zip(*pos_feats))
        nn = list(zip(*neg_feats))
        f_space = _exact_kde_component(list(pp[0]), list(nn[0]), 1.5, 0.35, 6.0)
        f_time = _exact_kde_component(list(pp[1]), list(nn[1]), 0.9, 0.35, 6.0)
        if self.include_behavior:
            f_prop = (
                _exact_kde_component(list(pp[2]), list(nn[2]), 0.35, 0.15, 4.0)
                if self.include_property
                else (lambda _x: 0.0)
            )
            f_mo = _binary_llr_fn(list(pp[3]), list(nn[3]))
            f_prem = _binary_llr_fn(list(pp[4]), list(nn[4]))
        else:
            f_prop = lambda _x: 0.0
            f_mo = lambda _x: 0.0
            f_prem = lambda _x: 0.0
        self.fns = [f_space, f_time, f_prop, f_mo, f_prem]
        return self

    def score_components(self, feat: tuple) -> list[float]:
        return [self.fns[k](feat[k]) for k in range(5)]

    def score_time_only(self, log_t: float) -> float:
        return self.fns[1](log_t)


class ReichPorterBayesModel:
    """
    Reich & Porter (2015, Annals of Applied Statistics) Bayesian Hierarchical Crime Linkage Model:
    - Spatial distance d' = d_km + 0.5: Exponential decay with weakly informative conjugate
      Gamma(alpha_d=1.5, beta_d=15.0 km) prior -> exact Lomax posterior predictive for linked pairs,
      contrasted against MLE Gamma background density for unlinked pairs.
    - Temporal gap t' = t_days + 0.5: Exponential decay with conjugate Gamma(alpha_t=1.5, beta_t=30.0 d)
      prior -> exact Lomax posterior predictive vs. MLE Gamma background density.
    - Behavioral domains: spike-and-slab / KDE property similarity + Beta(1.5, 1.5)-Binomial
      MO and same-premises-type Bayes factors.
    """

    def __init__(
        self,
        alpha_d: float = 1.5,
        beta_d: float = 15.0,
        alpha_t: float = 1.5,
        beta_t: float = 30.0,
        include_property: bool = True,
    ):
        self.alpha_d = alpha_d
        self.beta_d = beta_d
        self.alpha_t = alpha_t
        self.beta_t = beta_t
        self.include_property = include_property

    def fit(self, pos_feats: list[tuple], neg_feats: list[tuple]) -> "ReichPorterBayesModel":
        pp = list(zip(*pos_feats))
        nn = list(zip(*neg_feats))

        d_pos = np.asarray(pp[5], dtype=float) + 0.5
        d_neg = np.asarray(nn[5], dtype=float) + 0.5
        t_pos = np.asarray(pp[6], dtype=float) + 0.5
        t_neg = np.asarray(nn[6], dtype=float) + 0.5

        self.post_alpha_d = self.alpha_d + len(d_pos)
        self.post_beta_d = self.beta_d + float(np.sum(d_pos))
        self.post_alpha_t = self.alpha_t + len(t_pos)
        self.post_beta_t = self.beta_t + float(np.sum(t_pos))

        # Background Gamma MLEs (floc=0)
        self.bg_d_shape, _, self.bg_d_scale = sp_gamma.fit(d_neg, floc=0.0)
        self.bg_t_shape, _, self.bg_t_scale = sp_gamma.fit(t_neg, floc=0.0)

        # Property spike-and-slab + KDE on positive overlap
        self.prop_fn = (
            _exact_kde_component(list(pp[2]), list(nn[2]), 0.35, 0.15, 4.0)
            if self.include_property
            else (lambda _x: 0.0)
        )
        self.mo_fn = _binary_llr_fn(list(pp[3]), list(nn[3]))
        self.prem_fn = _binary_llr_fn(list(pp[4]), list(nn[4]))
        return self

    @staticmethod
    def _lomax_logpdf(x: float, alpha: float, beta: float) -> float:
        return math.log(alpha) + alpha * math.log(beta) - (alpha + 1.0) * math.log(beta + x)

    def _space_llr(self, raw_d: float) -> float:
        x = max(0.0, raw_d) + 0.5
        lp1 = self._lomax_logpdf(x, self.post_alpha_d, self.post_beta_d)
        a, s = self.bg_d_shape, self.bg_d_scale
        lp0 = (a - 1.0) * math.log(x) - (x / s) - float(gammaln(a)) - a * math.log(s)
        return max(-6.0, min(6.0, lp1 - lp0))

    def _time_llr(self, raw_t: float) -> float:
        x = max(0.0, raw_t) + 0.5
        lp1 = self._lomax_logpdf(x, self.post_alpha_t, self.post_beta_t)
        a, s = self.bg_t_shape, self.bg_t_scale
        lp0 = (a - 1.0) * math.log(x) - (x / s) - float(gammaln(a)) - a * math.log(s)
        return max(-6.0, min(6.0, lp1 - lp0))

    def score_components(self, feat: tuple) -> list[float]:
        return [
            self._space_llr(feat[5]),
            self._time_llr(feat[6]),
            self.prop_fn(feat[2]),
            self.mo_fn(feat[3]),
            self.prem_fn(feat[4]),
        ]

    def score_time_days(self, raw_t: float) -> float:
        return self._time_llr(raw_t)


class L2LogisticModel:
    """Standardized L2-regularized Logistic Regression LLR model (decomposed by feature contribution)."""

    def __init__(self, include_property: bool = True, C: float = 1.0):
        self.include_property = include_property
        self.C = C

    def fit(self, pos_feats: list[tuple], neg_feats: list[tuple]) -> "L2LogisticModel":
        X_pos = np.array([[f[0], f[1], f[2] if self.include_property else 0.0, f[3], f[4]] for f in pos_feats], dtype=float)
        X_neg = np.array([[f[0], f[1], f[2] if self.include_property else 0.0, f[3], f[4]] for f in neg_feats], dtype=float)
        X = np.vstack([X_pos, X_neg])
        y = np.concatenate([np.ones(len(X_pos), dtype=int), np.zeros(len(X_neg), dtype=int)])
        self.scaler = StandardScaler()
        Xs = self.scaler.fit_transform(X)
        if not self.include_property:
            Xs[:, 2] = 0.0
        self.clf = LogisticRegression(C=self.C, class_weight="balanced", max_iter=1000, random_state=SEED)
        self.clf.fit(Xs, y)
        self.coef = self.clf.coef_[0].copy()
        if not self.include_property:
            self.coef[2] = 0.0
        self.intercept = float(self.clf.intercept_[0])
        return self

    def score_components(self, feat: tuple) -> list[float]:
        x = np.array([feat[0], feat[1], feat[2] if self.include_property else 0.0, feat[3], feat[4]], dtype=float)
        xs = (x - self.scaler.mean_) / np.where(self.scaler.scale_ > 0, self.scaler.scale_, 1.0)
        if not self.include_property:
            xs[2] = 0.0
        return [float(self.coef[k] * xs[k]) for k in range(5)]

    def score_time_only(self, log_t: float) -> float:
        sd = self.scaler.scale_[1] if self.scaler.scale_[1] > 0 else 1.0
        return float(self.coef[1] * ((log_t - self.scaler.mean_[1]) / sd))


# ---------------------------------------------------------------------------
# MODULE 0: Exact Verification of Astra's Carns-ranking-audit.zip
# ---------------------------------------------------------------------------
def run_module0_astra_verification(ctx: dict[str, Any]) -> dict[str, Any]:
    ix = ctx["ix"]
    hist = ctx["hist"]
    train = ctx["train"]
    query = ctx["query"]
    bundles = ctx["bundles"]
    saved_ref = ctx["saved_ref"]
    osrm = ctx["osrm"]
    idf_query = compute_idf(hist + [query])

    # Publication audit across PL, BH, FA, TS
    pub_audit = []
    for sname, sids in EXTENDED_SERIES.items():
        common = set.intersection(*[{x["url"] for x in ix[i]["sources"]} for i in sids])
        pubs = sorted({s["pub"] for j in sids for s in ix[j]["sources"] if s.get("pub")})
        last_end = max(ix[i]["end"] for i in sids)
        is_retro = bool(common) and (not pubs or min(pubs) > last_end)
        pub_audit.append({
            "series": sname,
            "records": list(sids),
            "n_pairs": len(list(itertools.combinations(sids, 2))),
            "shared_urls": len(common),
            "last_incident_date": last_end,
            "earliest_stored_publication": pubs[0] if pubs else "undated",
            "retrospective_post_incident_linkage": is_retro,
        })

    # Reconstruct exact 16 Astra configs + 24 reference score assertions + 17 property substitutions
    labels_all = {i: k for k, grp in SERIES.items() for i in grp}
    max_ref_err = 0.0
    n_ref_checked = 0
    astra_id_ranks: dict[str, list[float]] = collections.defaultdict(list)
    astra_bundle_ranks: dict[str, list[float]] = collections.defaultdict(list)
    astra_id_day_bounds: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    astra_bundle_day_bounds: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)

    prop_sub_summary: dict[str, Any] = {}
    st_bh_space_drop: dict[str, float] = {}

    for loc in ("town_geodesic", "grid_10km"):
        for omit in ("none", "PL", "BH", "FA"):
            use = [r for r in train if r["id"] not in SERIES.get(omit, ())]
            idf_tr = compute_idf(use)
            pos_f, neg_f = [], []
            for a, b in itertools.combinations(use, 2):
                good = a["id"] in labels_all and labels_all[a["id"]] == labels_all.get(b["id"])
                f = pair_raw_features(a, b, loc, idf_tr, osrm, coarse_tool=False)
                (pos_f if good else neg_f).append(f)
            mdl = NaiveBayesKDEModel(include_behavior=True, include_property=True).fit(pos_f, neg_f)

            for mode in ("as_published", "exact_grinder"):
                coarse = mode == "as_published"
                parts = {
                    r["id"]: mdl.score_components(pair_raw_features(query, r, loc, idf_query, osrm, coarse_tool=coarse))
                    for r in hist
                }
                totals = {i: sum(s) for i, s in parts.items()}
                rk_id = compute_ranks(totals)
                rk_bd = compute_ranks({g: max(totals[i] for i in ids) for g, ids in bundles.items()})

                if loc == "town_geodesic" and mode == "as_published" and omit in ("none", "BH"):
                    st_bh_space_drop[omit] = round(parts["DOR-14"][0], 4)

                # Verify 24 published reference scores within 1e-6
                if loc == "town_geodesic" and omit == "none" and saved_ref is not None:
                    tag = "S0_baseline_grinder_tag" if coarse else "S0_baseline_exact"
                    top12 = saved_ref["module3_dor15_sensitivity"]["scenarios"][tag]["top12_combined_llr"]
                    expected_order = [v["id"] for v in top12]
                    actual_order = sorted(totals, key=totals.get, reverse=True)[:12]
                    assert expected_order == actual_order, f"Order mismatch on {tag}"
                    for v in top12:
                        err = abs(v["llr_total"] - totals[v["id"]])
                        assert err < 1e-6, (tag, v["id"], err)
                        max_ref_err = max(max_ref_err, err)
                        n_ref_checked += 1

                # Date-interval sensitivity bounds
                rr_days, gr_days = [], []
                for qday in range(query["a"], query["b"] + 1):
                    bands = {}
                    for r in hist:
                        i = r["id"]
                        fixed = totals[i] - parts[i][1]
                        vals = [fixed + mdl.score_time_only(math.log1p(abs(qday - d))) for d in range(r["a"], r["b"] + 1)]
                        bands[i] = (min(vals), max(vals))
                    rr_days.append(date_bounds(bands))
                    gr_days.append(date_bounds(aggregate_bands(bands, bundles)))

                for i in rk_id:
                    astra_id_ranks[i].append(rk_id[i])
                    astra_id_day_bounds[i].append((min(t[i][0] for t in rr_days), max(t[i][1] for t in rr_days)))
                for g in rk_bd:
                    astra_bundle_ranks[g].append(rk_bd[g])
                    astra_bundle_day_bounds[g].append((min(t[g][0] for t in gr_days), max(t[g][1] for t in gr_days)))

                # Exact 17 residential property substitutions
                if loc == "town_geodesic" and omit == "none" and mode == "as_published":
                    donors = [r for r in ctx["primary"] if r["site"] == "Home"]
                    assert len(donors) == 54
                    uniq_props = collections.Counter(tuple(sorted(r["props"])) for r in donors)
                    uniq_props.pop(tuple(sorted(query["props"])), None)
                    assert len(uniq_props) == 17
                    base_top5 = set(sorted(totals, key=totals.get, reverse=True)[:5])
                    same_top5 = 0
                    dor14_rank1 = 0
                    dor14_top3 = 0
                    sub_details = []
                    for props, cnt in sorted(uniq_props.items()):
                        q_var = dict(query, props=set(props))
                        swapped = {}
                        for r in hist:
                            i = r["id"]
                            fx = pair_raw_features(q_var, r, loc, idf_query, osrm, coarse_tool=True)
                            swapped[i] = totals[i] - parts[i][2] + mdl.fns[2](fx[2])
                        vrk = compute_ranks(swapped)
                        top5_set = {k for k, v in vrk.items() if v <= 5.0 + EPS}
                        overlap5 = len(top5_set & base_top5)
                        if top5_set == base_top5:
                            same_top5 += 1
                        if vrk["DOR-14"] <= 1.0 + EPS:
                            dor14_rank1 += 1
                        if vrk["DOR-14"] <= 3.0 + EPS:
                            dor14_top3 += 1
                        sub_details.append({
                            "property_set": " + ".join(props),
                            "donor_count": cnt,
                            "top5_overlap_with_base": overlap5,
                            "dor14_rank": vrk["DOR-14"],
                            "dor11_rank": vrk["DOR-11"],
                            "dor10_rank": vrk["DOR-10"],
                        })
                    # Also check property removal exact order
                    no_prop_tot = {i: totals[i] - parts[i][2] for i in hist_ids(hist)}
                    no_prop_top5 = sorted(no_prop_tot, key=no_prop_tot.get, reverse=True)[:5]
                    base_top5_ord = sorted(totals, key=totals.get, reverse=True)[:5]
                    assert no_prop_top5 == base_top5_ord
                    assert same_top5 == 14 and dor14_rank1 == 13 and dor14_top3 == 17
                    prop_sub_summary = {
                        "n_primary_homes": len(donors),
                        "n_distinct_alternative_property_sets": len(uniq_props),
                        "property_removal_keeps_exact_top5_order": no_prop_top5 == base_top5_ord,
                        "same_top5_set_count": same_top5,
                        "dor14_rank1_count": dor14_rank1,
                        "dor14_top3_count": dor14_top3,
                        "substitutions": sub_details,
                    }

    multi_bundles = {g: ids for g, ids in bundles.items() if len(ids) > 1}
    focal_astra_check = {}
    for bkey, label in FOCAL_BUNDLES:
        rks = astra_bundle_ranks[bkey]
        dbs = astra_bundle_day_bounds[bkey]
        focal_astra_check[bkey] = {
            "label": label,
            "members": bundles[bkey],
            "bundle_rank_min": min(rks),
            "bundle_rank_median": median(rks),
            "bundle_rank_max": max(rks),
            "bundle_top5_count_of_16": sum(x <= 5.0 + EPS for x in rks),
            "bundle_day_best": min(x[0] for x in dbs),
            "bundle_day_worst": max(x[1] for x in dbs),
        }
    # Assert Astra's exact headline findings
    assert focal_astra_check["DOR-10"]["bundle_top5_count_of_16"] == 16
    assert focal_astra_check["DOR-10"]["bundle_day_best"] == 2 and focal_astra_check["DOR-10"]["bundle_day_worst"] == 4
    assert focal_astra_check["DOR-14"]["bundle_top5_count_of_16"] == 12

    return {
        "exact_reference_scores_checked": n_ref_checked,
        "max_abs_error_vs_published": max_ref_err,
        "all_24_scores_verified_within_1e6": n_ref_checked == 24 and max_ref_err < 1e-6,
        "n_candidates": len(hist),
        "n_evidence_bundles": len(bundles),
        "multi_record_bundles": multi_bundles,
        "stalbridge_space_llr_all_vs_drop_BH": st_bh_space_drop,
        "focal_bundle_16config_summary": focal_astra_check,
        "property_substitution_verification": prop_sub_summary,
        "retrospective_publication_audit": pub_audit,
    }


def hist_ids(hist: list[dict[str, Any]]) -> list[str]:
    return [r["id"] for r in hist]


# ---------------------------------------------------------------------------
# MODULE 1: 120-Specification Curve + Reich-Porter CRP MCMC + Exact Shapley
# ---------------------------------------------------------------------------
def run_reich_porter_crp_mcmc(
    ctx: dict[str, Any],
    rp_model: ReichPorterBayesModel,
    loc: str = "town_geodesic",
    coarse_tool: bool = True,
    n_chains: int = 4,
    n_iter: int = 1600,
    burn_in: int = 400,
) -> dict[str, Any]:
    """
    Reich & Porter (2015) Chinese Restaurant Process (CRP) Gibbs MCMC Sampler for
    posterior cluster-membership probabilities P(z_{DOR-15} = z_j | D) across
    multiple prior linkage prevalences (concentration theta).
    Fixes confirmed court series (PL, BH, FA) as anchored blocks while updating
    unlabelled historical incidents + DOR-15.
    """
    hist = ctx["hist"]
    query = ctx["query"]
    osrm = ctx["osrm"]
    idf_q = compute_idf(hist + [query])
    items = hist + [query]
    n = len(items)
    q_idx = n - 1
    id_to_idx = {r["id"]: idx for idx, r in enumerate(items)}

    # Precompute symmetric pairwise Reich-Porter log-BF matrix
    llr_mat = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            ct = coarse_tool if (i == q_idx or j == q_idx) else False
            f = pair_raw_features(items[i], items[j], loc, idf_q, osrm, coarse_tool=ct)
            val = sum(rp_model.score_components(f))
            llr_mat[i, j] = llr_mat[j, i] = val

    # Note: confirmed series among hist are mostly singletons except FA (HAM-H32/33);
    # keep FA anchored together, let all unlabelled records + DOR-15 mix freely.
    anchored_pairs = {id_to_idx["HAM-H32"]: id_to_idx["HAM-H33"], id_to_idx["HAM-H33"]: id_to_idx["HAM-H32"]}
    free_indices = [i for i in range(n) if i not in anchored_pairs]

    # Calibrate CRP concentration parameter theta to prior pairwise link probability pi0 = 1 / (1 + theta)
    # Wait: in a CRP over n items, P(i and j in same cluster) = 1 / (1 + theta).
    # So pi0 = 0.002 -> theta = 499; pi0 = 0.005 -> theta = 199; pi0 = 0.01 -> theta = 99.
    prior_grid = [
        ("conservative_pi_0.002", 0.002, 499.0),
        ("baseline_pi_0.005", 0.005, 199.0),
        ("liberal_pi_0.010", 0.010, 99.0),
    ]

    def gelman_rubin(chains_2d: np.ndarray) -> tuple[float, float]:
        # chains_2d: shape (m, T)
        m, T = chains_2d.shape
        c_means = chains_2d.mean(axis=1)
        c_vars = chains_2d.var(axis=1, ddof=1)
        W = float(c_vars.mean())
        B = float(T * c_means.var(ddof=1))
        if W <= 1e-12:
            return 1.0, float(m * T)
        var_hat = ((T - 1.0) / T) * W + (1.0 / T) * B
        rhat = math.sqrt(max(1.0, var_hat / W))
        # Lag-1 autocorrelation based ESS approximation
        ac_sum = 0.0
        for c in range(m):
            x = chains_2d[c] - c_means[c]
            denom = float(np.dot(x, x))
            if denom > 1e-12:
                r1 = float(np.dot(x[:-1], x[1:]) / denom)
                ac_sum += max(0.0, min(0.95, r1))
        rho1 = ac_sum / m
        ess = (m * T) * (1.0 - rho1) / (1.0 + rho1)
        return round(rhat, 4), round(ess, 1)

    crp_results: dict[str, Any] = {}
    for pname, pi0, theta in prior_grid:
        log_theta = math.log(theta)
        # Track chain traces for convergence diagnostics
        tr_singleton = np.zeros((n_chains, n_iter - burn_in))
        tr_k = np.zeros((n_chains, n_iter - burn_in))
        tr_dor14 = np.zeros((n_chains, n_iter - burn_in))
        tr_wm = np.zeros((n_chains, n_iter - burn_in))
        co_counts = np.zeros(n, dtype=float)
        wm_joint_count = 0.0
        total_draws = n_chains * (n_iter - burn_in)

        idx_dor14 = id_to_idx["DOR-14"]
        idx_dor10 = id_to_idx["DOR-10"]
        idx_dor11 = id_to_idx["DOR-11"]

        for ch in range(n_chains):
            rng = np.random.default_rng(SEED + 1000 * ch + int(round(theta)))
            # Initialize half chains as all-singletons, half as random small clusters for overdispersed R-hat
            if ch % 2 == 0:
                z = list(range(n))
            else:
                z = [int(rng.integers(0, 25)) for _ in range(n)]
            # Anchor FA
            z[id_to_idx["HAM-H33"]] = z[id_to_idx["HAM-H32"]]

            clusters: dict[int, set[int]] = collections.defaultdict(set)
            for idx, cid in enumerate(z):
                clusters[cid].add(idx)
            # Incremental cluster-sum vectors: c_sums[cid] = sum_{m in cluster cid} llr_mat[:, m]
            c_sums: dict[int, np.ndarray] = {
                cid: llr_mat[:, list(members)].sum(axis=1).copy() for cid, members in clusters.items()
            }
            c_sizes: dict[int, int] = {cid: len(members) for cid, members in clusters.items()}
            next_cid = max(clusters) + 1

            for it in range(n_iter):
                order = list(free_indices)
                rng.shuffle(order)
                for i in order:
                    old_c = z[i]
                    clusters[old_c].remove(i)
                    c_sizes[old_c] -= 1
                    if c_sizes[old_c] == 0:
                        del clusters[old_c]
                        del c_sums[old_c]
                        del c_sizes[old_c]
                    else:
                        c_sums[old_c] -= llr_mat[:, i]

                    # Vectorized average-linkage log-BF across all active clusters + new singleton
                    cids = list(clusters.keys())
                    nc = len(cids)
                    log_w = np.empty(nc + 1, dtype=float)
                    for ci, cid in enumerate(cids):
                        sz = c_sizes[cid]
                        log_w[ci] = math.log(sz) + c_sums[cid][i] / sz
                    log_w[nc] = log_theta

                    probs = np.exp(log_w - logsumexp(log_w))
                    pick = int(rng.choice(nc + 1, p=probs))
                    if pick == nc:
                        new_c = next_cid
                        next_cid += 1
                        clusters[new_c].add(i)
                        c_sums[new_c] = llr_mat[:, i].copy()
                        c_sizes[new_c] = 1
                        z[i] = new_c
                    else:
                        chosen_c = cids[pick]
                        clusters[chosen_c].add(i)
                        c_sums[chosen_c] += llr_mat[:, i]
                        c_sizes[chosen_c] += 1
                        z[i] = chosen_c

                if it >= burn_in:
                    s_idx = it - burn_in
                    q_c = z[q_idx]
                    q_members = clusters[q_c]
                    is_sing = 1.0 if len(q_members) == 1 else 0.0
                    tr_singleton[ch, s_idx] = is_sing
                    tr_k[ch, s_idx] = float(len(clusters))
                    tr_dor14[ch, s_idx] = 1.0 if idx_dor14 in q_members else 0.0
                    in_wm = 1.0 if (idx_dor10 in q_members or idx_dor11 in q_members) else 0.0
                    tr_wm[ch, s_idx] = in_wm
                    wm_joint_count += in_wm
                    for m in q_members:
                        if m != q_idx:
                            co_counts[m] += 1.0

        rhat_sing, ess_sing = gelman_rubin(tr_singleton)
        rhat_k, ess_k = gelman_rubin(tr_k)
        rhat_14, ess_14 = gelman_rubin(tr_dor14)
        rhat_wm, ess_wm = gelman_rubin(tr_wm)

        top_co = sorted(
            [
                {
                    "id": items[m]["id"],
                    "town": items[m]["town"],
                    "posterior_link_prob": round(float(co_counts[m] / total_draws), 4),
                    "pairwise_rp_llr": round(float(llr_mat[q_idx, m]), 3),
                }
                for m in range(n - 1)
            ],
            key=lambda x: -x["posterior_link_prob"],
        )
        crp_results[pname] = {
            "prior_pair_prevalence": pi0,
            "crp_concentration_theta": theta,
            "n_chains": n_chains,
            "draws_per_chain": n_iter - burn_in,
            "total_posterior_draws": total_draws,
            "p_dor15_unlinked_singleton": round(float(tr_singleton.mean()), 4),
            "p_dor15_linked_to_any_historical": round(float(1.0 - tr_singleton.mean()), 4),
            "p_dor15_linked_to_west_moors_bundle": round(float(wm_joint_count / total_draws), 4),
            "mean_total_clusters": round(float(tr_k.mean()), 2),
            "diagnostics": {
                "rhat_singleton": rhat_sing,
                "ess_singleton": ess_sing,
                "rhat_n_clusters": rhat_k,
                "ess_n_clusters": ess_k,
                "rhat_dor14": rhat_14,
                "ess_dor14": ess_14,
                "rhat_west_moors": rhat_wm,
                "ess_west_moors": ess_wm,
                "all_rhat_below_1_05": max(rhat_sing, rhat_k, rhat_14, rhat_wm) < 1.05,
            },
            "top10_posterior_link_probs": top_co[:10],
        }
    return crp_results


def compute_exact_shapley_attribution(
    ctx: dict[str, Any],
    model_name: str,
    model_obj: Any,
    loc: str = "town_geodesic",
    coarse_tool: bool = True,
) -> dict[str, Any]:
    """
    Exact 5-feature Shapley value decomposition over all 2^5 = 32 feature coalitions
    for BOTH additive score and non-linear rank improvement (on both 99 IDs and 96 bundles),
    plus single-feature Leave-One-Out ablations.
    """
    hist = ctx["hist"]
    query = ctx["query"]
    bundles = ctx["bundles"]
    osrm = ctx["osrm"]
    idf_q = compute_idf(hist + [query])
    fnames = ["Space", "Time", "Property", "Method", "Premises"]
    m = 5

    comp_map = {
        r["id"]: model_obj.score_components(pair_raw_features(query, r, loc, idf_q, osrm, coarse_tool=coarse_tool))
        for r in hist
    }

    # Precompute rank & score for every subset mask in 0..31
    subset_id_ranks: dict[int, dict[str, float]] = {}
    subset_bd_ranks: dict[int, dict[str, float]] = {}
    subset_id_scores: dict[int, dict[str, float]] = {}
    subset_bd_scores: dict[int, dict[str, float]] = {}

    for mask in range(1 << m):
        active = [k for k in range(m) if (mask >> k) & 1]
        sc_id = {i: sum(comp_map[i][k] for k in active) for i in comp_map}
        sc_bd = {g: max(sc_id[i] for i in ids) for g, ids in bundles.items()}
        subset_id_scores[mask] = sc_id
        subset_bd_scores[mask] = sc_bd
        subset_id_ranks[mask] = compute_ranks(sc_id)
        subset_bd_ranks[mask] = compute_ranks(sc_bd)

    fact = [math.factorial(k) for k in range(m + 1)]
    denom = float(fact[m])
    full_mask = (1 << m) - 1

    def shapley_for_key(key: str, is_bundle: bool) -> dict[str, Any]:
        rk_dict = subset_bd_ranks if is_bundle else subset_id_ranks
        sc_dict = subset_bd_scores if is_bundle else subset_id_scores
        phi_rank = {}
        phi_score = {}
        loo_rank_delta = {}
        loo_rank_without = {}
        full_rk = rk_dict[full_mask][key]
        empty_rk = rk_dict[0][key]
        full_sc = sc_dict[full_mask][key]

        for k, fn in enumerate(fnames):
            bit = 1 << k
            acc_r = 0.0
            acc_s = 0.0
            for mask in range(1 << m):
                if mask & bit:
                    continue
                s_sz = bin(mask).count("1")
                w = (fact[s_sz] * fact[m - s_sz - 1]) / denom
                # Positive Rank-Shapley means feature k improves (lowers) numerical rank!
                acc_r += w * (rk_dict[mask][key] - rk_dict[mask | bit][key])
                acc_s += w * (sc_dict[mask | bit][key] - sc_dict[mask][key])
            phi_rank[fn] = round(acc_r, 4)
            phi_score[fn] = round(acc_s, 4)
            rk_wo = rk_dict[full_mask ^ bit][key]
            loo_rank_without[fn] = rk_wo
            loo_rank_delta[fn] = round(rk_wo - full_rk, 2)  # positive => removing feature hurts rank

        # Assert Shapley efficiency axiom!
        assert abs(sum(phi_rank.values()) - (empty_rk - full_rk)) < 1e-2
        assert abs(sum(phi_score.values()) - full_sc) < 1e-2

        return {
            "full_rank": full_rk,
            "empty_rank": empty_rk,
            "full_score": round(full_sc, 4),
            "rank_shapley_improvement": phi_rank,
            "score_shapley": phi_score,
            "loo_rank_without_feature": loo_rank_without,
            "loo_rank_penalty_if_removed": loo_rank_delta,
        }

    return {
        "model": model_name,
        "focal_bundles": {bkey: shapley_for_key(bkey, True) for bkey, _ in FOCAL_BUNDLES},
        "focal_ids": {cid: shapley_for_key(cid, False) for cid in FOCAL_IDS},
    }


def run_module1_spec_curve_and_reich_porter(ctx: dict[str, Any]) -> dict[str, Any]:
    """
    Full 120-specification Simonsohn et al. (2020) Specification Curve crossing:
      - 3 behavioral models (NB-KDE, Reich-Porter Bayes, L2 Logistic) x 4 series drops
        x 3 locations (town_geodesic, osrm_driving_km, grid_10km) x 3 codings
        (as_published, exact_grinder, property_ablated) = 108 specs
      - 1 space_time_only baseline x 4 drops x 3 locations = 12 specs
    Every spec scored on both 99 individual IDs and 96 deduplicated evidence bundles,
    plus exact date-interval bounds, exact Shapley decompositions, and 4-chain Reich-Porter CRP MCMC.
    """
    hist = ctx["hist"]
    train = ctx["train"]
    query = ctx["query"]
    bundles = ctx["bundles"]
    osrm = ctx["osrm"]
    idf_query = compute_idf(hist + [query])
    labels_all = {i: k for k, grp in SERIES.items() for i in grp}

    locations = ("town_geodesic", "osrm_driving_km", "grid_10km")
    drops = ("none", "PL", "BH", "FA")
    beh_models = ("nb_kde_llr", "reich_porter_bayes", "l2_logistic_llr")
    codings = ("as_published", "exact_grinder", "property_ablated")

    spec_records: list[dict[str, Any]] = []
    fitted_full_geodesic: dict[str, Any] = {}

    for loc in locations:
        for omit in drops:
            use = [r for r in train if r["id"] not in SERIES.get(omit, ())]
            idf_tr = compute_idf(use)
            pos_f, neg_f = [], []
            for a, b in itertools.combinations(use, 2):
                good = a["id"] in labels_all and labels_all[a["id"]] == labels_all.get(b["id"])
                f = pair_raw_features(a, b, loc, idf_tr, osrm, coarse_tool=False)
                (pos_f if good else neg_f).append(f)

            # Build (model_family, coding_mode) jobs for this (loc, omit)
            jobs = [(m, c) for m in beh_models for c in codings] + [("space_time_only", "space_time_only")]

            for m_fam, coding in jobs:
                ablate_prop = coding == "property_ablated"
                coarse = coding in ("as_published", "property_ablated")

                if m_fam == "nb_kde_llr":
                    mdl = NaiveBayesKDEModel(include_behavior=True, include_property=not ablate_prop).fit(pos_f, neg_f)
                elif m_fam == "reich_porter_bayes":
                    mdl = ReichPorterBayesModel(include_property=not ablate_prop).fit(pos_f, neg_f)
                elif m_fam == "l2_logistic_llr":
                    mdl = L2LogisticModel(include_property=not ablate_prop, C=1.0).fit(pos_f, neg_f)
                else:
                    mdl = NaiveBayesKDEModel(include_behavior=False, include_property=False).fit(pos_f, neg_f)

                if loc == "town_geodesic" and omit == "none" and coding == "as_published":
                    fitted_full_geodesic[m_fam] = mdl

                parts = {
                    r["id"]: mdl.score_components(
                        pair_raw_features(query, r, loc, idf_query, osrm, coarse_tool=coarse, ablate_property=ablate_prop)
                    )
                    for r in hist
                }
                totals = {i: sum(s) for i, s in parts.items()}
                rk_id = compute_ranks(totals)
                bd_totals = {g: max(totals[i] for i in ids) for g, ids in bundles.items()}
                rk_bd = compute_ranks(bd_totals)

                # Date-interval sensitivity bounds on focal bundles
                rr_days, gr_days = [], []
                for qday in range(query["a"], query["b"] + 1):
                    bands = {}
                    for r in hist:
                        i = r["id"]
                        fixed = totals[i] - parts[i][1]
                        if m_fam == "reich_porter_bayes":
                            vals = [fixed + mdl.score_time_days(abs(qday - d)) for d in range(r["a"], r["b"] + 1)]
                        else:
                            vals = [fixed + mdl.score_time_only(math.log1p(abs(qday - d))) for d in range(r["a"], r["b"] + 1)]
                        bands[i] = (min(vals), max(vals))
                    rr_days.append(date_bounds(bands))
                    gr_days.append(date_bounds(aggregate_bands(bands, bundles)))

                top5_bundles = sorted(bd_totals, key=bd_totals.get, reverse=True)[:5]
                spec_records.append({
                    "spec_id": f"{m_fam}|{omit}|{loc}|{coding}",
                    "model_family": m_fam,
                    "series_holdout": omit,
                    "location_proxy": loc,
                    "coding_mode": coding,
                    "n_train_pos_pairs": len(pos_f),
                    "top5_bundles": top5_bundles,
                    "focal_bundle_ranks": {bk: rk_bd[bk] for bk, _ in FOCAL_BUNDLES},
                    "focal_bundle_scores": {bk: round(bd_totals[bk], 4) for bk, _ in FOCAL_BUNDLES},
                    "focal_bundle_day_bounds": {
                        bk: [min(t[bk][0] for t in gr_days), max(t[bk][1] for t in gr_days)] for bk, _ in FOCAL_BUNDLES
                    },
                    "focal_id_ranks": {cid: rk_id[cid] for cid in FOCAL_IDS},
                    "focal_id_scores": {cid: round(totals[cid], 4) for cid in FOCAL_IDS},
                })

    # Aggregate Specification Curve summaries across ALL 120 specs & per model family
    n_specs = len(spec_records)
    assert n_specs == 120

    def summarize_specs(subset: list[dict[str, Any]]) -> dict[str, Any]:
        out = {}
        for bk, label in FOCAL_BUNDLES:
            rks = [s["focal_bundle_ranks"][bk] for s in subset]
            scs = [s["focal_bundle_scores"][bk] for s in subset]
            db_lo = min(s["focal_bundle_day_bounds"][bk][0] for s in subset)
            db_hi = max(s["focal_bundle_day_bounds"][bk][1] for s in subset)
            out[bk] = {
                "label": label,
                "n_specs": len(subset),
                "rank_min": min(rks),
                "rank_p10": round(float(np.percentile(rks, 10)), 2),
                "rank_median": round(float(np.median(rks)), 2),
                "rank_mean": round(float(np.mean(rks)), 2),
                "rank_p90": round(float(np.percentile(rks, 90)), 2),
                "rank_max": max(rks),
                "pct_rank1": round(100.0 * sum(x <= 1.0 + EPS for x in rks) / len(subset), 1),
                "pct_top3": round(100.0 * sum(x <= 3.0 + EPS for x in rks) / len(subset), 1),
                "pct_top5": round(100.0 * sum(x <= 5.0 + EPS for x in rks) / len(subset), 1),
                "count_top5": int(sum(x <= 5.0 + EPS for x in rks)),
                "day_bound_min": int(db_lo),
                "day_bound_max": int(db_hi),
                "score_median": round(float(np.median(scs)), 3),
                "score_iqr": [round(float(np.percentile(scs, 25)), 3), round(float(np.percentile(scs, 75)), 3)],
            }
        return out

    by_model = {
        m: summarize_specs([s for s in spec_records if s["model_family"] == m])
        for m in ("nb_kde_llr", "reich_porter_bayes", "l2_logistic_llr", "space_time_only")
    }
    by_holdout = {
        d: summarize_specs([s for s in spec_records if s["series_holdout"] == d]) for d in drops
    }
    by_location = {
        loc: summarize_specs([s for s in spec_records if s["location_proxy"] == loc]) for loc in locations
    }

    # Exact 5-feature Shapley decomposition across the 3 behavioral models (town_geodesic, as_published)
    shapley = {
        m: compute_exact_shapley_attribution(ctx, m, fitted_full_geodesic[m], loc="town_geodesic", coarse_tool=True)
        for m in beh_models
    }

    # Reich-Porter CRP Gibbs MCMC posterior linkage probabilities
    rp_crp = run_reich_porter_crp_mcmc(ctx, fitted_full_geodesic["reich_porter_bayes"], loc="town_geodesic", coarse_tool=True)

    return {
        "n_total_specifications": n_specs,
        "design_axes": {
            "model_families": ["nb_kde_llr", "reich_porter_bayes", "l2_logistic_llr", "space_time_only"],
            "series_holdouts": list(drops),
            "location_proxies": list(locations),
            "coding_modes": list(codings) + ["space_time_only"],
            "evaluation_units": ["individual_id (99)", "evidence_bundle (96)"],
        },
        "overall_focal_bundle_summary": summarize_specs(spec_records),
        "by_model_family": by_model,
        "by_series_holdout": by_holdout,
        "by_location_proxy": by_location,
        "exact_shapley_attribution": shapley,
        "reich_porter_crp_mcmc": rp_crp,
        "all_specifications": spec_records,
    }


# ---------------------------------------------------------------------------
# MODULE 2: Independent Historical Prospective Validation (Track B)
# ---------------------------------------------------------------------------
def _parse_iso_ord(s: str | None) -> int | None:
    if not s:
        return None
    try:
        return dt.date.fromisoformat(str(s)[:10]).toordinal()
    except ValueError:
        return None


def _normalize_external_item(
    raw_item: dict[str, Any],
    default_id: str,
    use_decision_facts_only: bool = False,
) -> dict[str, Any] | None:
    """Normalize an external incident from independent_linked_series.json or matched_controls."""
    lat = raw_item.get("lat")
    lon = raw_item.get("lon")
    if lat is None or lon is None:
        return None
    s_date = raw_item.get("incident_start") or raw_item.get("start") or raw_item.get("date")
    e_date = raw_item.get("incident_end") or raw_item.get("end") or s_date
    a_ord = _parse_iso_ord(s_date)
    b_ord = _parse_iso_ord(e_date) or a_ord
    if a_ord is None or b_ord is None:
        return None

    pub_date = (
        raw_item.get("pre_linkage_publication_date")
        or raw_item.get("publication_date")
        or raw_item.get("pub_date")
        or raw_item.get("first_appeal_date")
    )
    pub_ord = _parse_iso_ord(pub_date)

    # Strictly use decision_date_public_facts when available/requested; else post_linkage_full_facts or raw_item
    if use_decision_facts_only and isinstance(raw_item.get("decision_date_public_facts"), dict):
        facts = raw_item["decision_date_public_facts"]
    elif isinstance(raw_item.get("decision_date_public_facts"), dict):
        facts = raw_item["decision_date_public_facts"]
    elif isinstance(raw_item.get("post_linkage_full_facts"), dict):
        facts = raw_item["post_linkage_full_facts"]
    else:
        facts = raw_item

    raw_props = set(facts.get("property_tags") or raw_item.get("property_tags") or [])
    raw_mo = set(facts.get("mo_tags") or raw_item.get("mo_tags") or [])
    text_blob = " ".join(
        str(x)
        for x in (
            facts.get("summary", ""),
            facts.get("items_reported", ""),
            facts.get("entry_method", ""),
            raw_item.get("summary", ""),
            " ".join(raw_props),
            " ".join(raw_mo),
        )
    ).lower()

    props: set[str] = set()
    if any(k in text_blob for k in ("watch", "rolex", "omega", "breitling", "tag heuer", "timepiece")):
        props.add("watch / taken")
    if any(k in text_blob for k in ("medal", "gallantry", "war medal", "military medal")):
        props.add("medal / taken")
    if any(k in text_blob for k in ("safe", "strongbox")):
        props.add("safe / taken")
    if any(k in text_blob for k in ("jewel", "ring", "necklace", "bracelet", "bangle", "earring", "gold", "chain")):
        props.add("jewellery")
    if any(k in text_blob for k in ("cash", "money", "currency", "£")):
        props.add("cash")
    if any(k in text_blob for k in ("handbag", "designer bag", "louis vuitton", "chanel", "gucci")):
        props.add("bags")

    mo: set[str] = set()
    if any(k in text_blob for k in ("grinder", "power tool", "disc cutter", "angle-grinder")):
        mo.add("grinder / reported")
    if any(k in text_blob for k in ("window", "smash", "glass", "glazing")):
        mo.add("window damage")
    if any(k in text_blob for k in ("forced", "crowbar", "jemm", "lever", "kicked", "pried", "rammed", "broken lock", "forced_entry")):
        mo.add("forced entry")

    site = raw_item.get("premises") or raw_item.get("site") or "Home"
    return {
        "id": raw_item.get("incident_id") or raw_item.get("id") or default_id,
        "county": raw_item.get("county") or raw_item.get("force") or "",
        "region": raw_item.get("region") or "",
        "town": raw_item.get("town") or raw_item.get("locality") or "",
        "lat": float(lat),
        "lon": float(lon),
        "point": (math.radians(float(lat)), math.radians(float(lon))),
        "grid": [0.0, 0.0],
        "a": a_ord,
        "b": b_ord,
        "mid": (a_ord + b_ord) / 2.0,
        "date_precision": raw_item.get("date_precision", "exact_day"),
        "pub_ord": pub_ord,
        "pub_date": pub_date,
        "start": s_date,
        "end": e_date,
        "site": site,
        "props": props,
        "mo": mo,
        "tool": any(t.startswith("grinder") for t in mo),
        "is_truly_prospective": bool(raw_item.get("is_truly_prospective", False)),
        "pre_linkage_appeal_url": raw_item.get("pre_linkage_appeal_url"),
        "raw_property_tags": sorted(raw_props),
        "raw_mo_tags": sorted(raw_mo),
    }


def _translate_series_to_region(
    incidents: list[dict[str, Any]], anchor_lat: float, anchor_lon: float
) -> list[dict[str, Any]]:
    """
    Rigidly translate an out-of-region series onto a matched Southern England anchor point
    (preserving exact inter-crime geodesic distances, bearings, dates, and traits) so that
    out-of-region series face realistic local background distractor density without an
    artificial 150+ km geographic moat.
    """
    if not incidents:
        return []
    lat0, lon0 = incidents[0]["lat"], incidents[0]["lon"]
    cos_src = math.cos(math.radians(lat0))
    cos_dst = math.cos(math.radians(anchor_lat))
    out = []
    for inc in incidents:
        dlat = inc["lat"] - lat0
        dlon = (inc["lon"] - lon0) * (cos_src / max(1e-6, cos_dst))
        nlat = anchor_lat + dlat
        nlon = anchor_lon + dlon
        c = dict(inc)
        c["lat"] = nlat
        c["lon"] = nlon
        c["point"] = (math.radians(nlat), math.radians(nlon))
        out.append(c)
    return out


def run_module2_prospective_validation(ctx: dict[str, Any]) -> dict[str, Any]:
    """
    Three-Tier External Validation Suite (Zero Overlap with Frozen Baseline):
      - Tier 1: Strict Astra §4.1 Prospective Pre-Linkage Evaluation (truly prospective series/pairs
        using ONLY decision_date_public_facts published strictly BEFORE the target crime).
        Documents the 89.5% prospective observability ceiling (only 2/19 real UK series produce
        a pre-linkage public appeal!).
      - Tier 2: Strict Zero-Leakage External Court-Linked Generalization (models trained ONLY on
        the frozen 83-record baseline; evaluated ONCE per series across:
          (a) 11 Native Five-County Core / Southern England Series — zero geographic moat!
          (b) 19 Total Independent UK Series — both Native and Moat-Controlled Regional-Anchor,
              plus Exact-Day-Only subgroup!).
        Benchmarked head-to-head against Nearest-by-Time & Nearest-by-Distance with 2,000
        series-bootstrap 95% CIs and exact paired sign-flip permutation p-values.
      - Tier 3: Property-Blind Background Dilution Test on DOR-15 (adding all n=80 property-blind
        ordinary residential controls to the 99-record candidate pool -> 179 candidates).
    """
    ind_path = DATA_DIR / "independent_linked_series.json"
    ctl_path = DATA_DIR / "matched_controls_southern_england.json"
    if not ind_path.exists():
        return {
            "available": False,
            "status": "awaiting_independent_linked_series_json",
            "expected_path": str(ind_path.relative_to(REPO_ROOT)),
        }

    ind_raw = json.loads(ind_path.read_text(encoding="utf-8"))
    ctl_raw = json.loads(ctl_path.read_text(encoding="utf-8")) if ctl_path.exists() else None

    # Fit all 4 statistical models STRICTLY on frozen 83-record baseline (geodesic)
    train = ctx["train"]
    idf_tr = compute_idf(train)
    labels_all = {i: k for k, grp in SERIES.items() for i in grp}
    pos_f, neg_f = [], []
    for a, b in itertools.combinations(train, 2):
        good = a["id"] in labels_all and labels_all[a["id"]] == labels_all.get(b["id"])
        f = pair_raw_features(a, b, "town_geodesic", idf_tr, None, coarse_tool=False)
        (pos_f if good else neg_f).append(f)

    models = {
        "NB-KDE LLR": NaiveBayesKDEModel(include_behavior=True, include_property=True).fit(pos_f, neg_f),
        "Reich-Porter Bayes": ReichPorterBayesModel(include_property=True).fit(pos_f, neg_f),
        "L2 Logistic LLR": L2LogisticModel(include_property=True, C=1.0).fit(pos_f, neg_f),
        "Space + Time Only": NaiveBayesKDEModel(include_behavior=False, include_property=False).fit(pos_f, neg_f),
    }

    # Build real Southern England background pool: 99 frozen Individual records + 80 property-blind matched controls
    bg_pool: list[dict[str, Any]] = []
    for r in ctx["hist"]:
        pubs = sorted([s["pub"] for s in r.get("sources", []) if s.get("pub")])
        pub_ord = _parse_iso_ord(pubs[0]) if pubs else r["b"]
        bg_pool.append({**r, "pub_ord": pub_ord, "pool_source": "frozen_baseline", "series_id": f"BG_{r['id']}"})

    controls_norm: list[dict[str, Any]] = []
    if ctl_raw is not None:
        ctl_list = ctl_raw.get("controls") or []
        for idx, c in enumerate(ctl_list):
            norm = _normalize_external_item(c, f"CTL-{idx+1:02d}")
            if norm is not None:
                norm["pool_source"] = "matched_controls"
                norm["series_id"] = f"CTL_{norm['id']}"
                bg_pool.append(norm)
                controls_norm.append(norm)

    # Parse all 19 independent series
    parsed_series = []
    inc_by_id: dict[str, dict[str, Any]] = {}
    for ser in ind_raw.get("series", []):
        sid = ser["series_id"]
        norm_incs = []
        for j, inc in enumerate(ser.get("incidents", [])):
            item = _normalize_external_item(inc, f"{sid}-{j+1:02d}", use_decision_facts_only=bool(inc.get("is_truly_prospective")))
            if item is not None:
                item["series_id"] = sid
                item["pool_source"] = "independent_series"
                norm_incs.append(item)
                inc_by_id[item["id"]] = item
        norm_incs.sort(key=lambda x: (x["a"], x["b"], x["id"]))
        parsed_series.append({
            "series_id": sid,
            "region": ser.get("region", ""),
            "in_five_county_core": bool(ser.get("in_five_county_core", False)),
            "has_truly_prospective_pair": bool(ser.get("has_truly_prospective_pair", False)),
            "incidents": norm_incs,
            "is_exact_day_only": all(x["date_precision"] in ("exact_day", "narrow_window") for x in norm_incs),
        })

    scorer_names = ["NB-KDE LLR", "Reich-Porter Bayes", "L2 Logistic LLR", "Space + Time Only", "Nearest-by-Time", "Nearest-by-Distance"]

    def score_query_against_pool(
        target_b: dict[str, Any],
        true_priors: list[dict[str, Any]],
        distractors: list[dict[str, Any]],
        series_id: str,
        in_core: bool,
        meta_extra: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        true_ids = {x["id"] for x in true_priors}
        cands = list(true_priors) + list(distractors)
        dist_bg = [haversine_km_rad(target_b["point"], c["point"]) for c in distractors]
        n_bg_50 = sum(d <= 50.0 for d in dist_bg)
        n_bg_100 = sum(d <= 100.0 for d in dist_bg)
        min_true_d = min(haversine_km_rad(target_b["point"], a["point"]) for a in true_priors)
        min_true_t = min(abs(target_b["mid"] - a["mid"]) for a in true_priors)
        y_true = np.array([1 if c["id"] in true_ids else 0 for c in cands], dtype=int)

        per_scorer: dict[str, dict[str, float]] = {}
        for sname in scorer_names:
            scores = {}
            for c in cands:
                if sname == "Nearest-by-Time":
                    scores[c["id"]] = -abs(target_b["mid"] - c["mid"])
                elif sname == "Nearest-by-Distance":
                    scores[c["id"]] = -haversine_km_rad(target_b["point"], c["point"])
                else:
                    f = pair_raw_features(target_b, c, "town_geodesic", idf_tr, None, coarse_tool=True)
                    scores[c["id"]] = sum(models[sname].score_components(f))
            rks = compute_ranks(scores)
            best_true_rank = min(rks[tid] for tid in true_ids)
            y_score = np.array([scores[c["id"]] for c in cands], dtype=float)
            ap = float(average_precision_score(y_true, y_score))
            per_scorer[sname] = {
                "best_true_rank": best_true_rank,
                "hit_at_1": float(best_true_rank <= 1.0 + EPS),
                "hit_at_5": float(best_true_rank <= 5.0 + EPS),
                "hit_at_10": float(best_true_rank <= 10.0 + EPS),
                "rr": 1.0 / best_true_rank,
                "ap": ap,
            }
        rec = {
            "series_id": series_id,
            "target_id": target_b["id"],
            "prior_ids": sorted(true_ids),
            "target_date": target_b["start"],
            "target_town": target_b["town"],
            "in_five_county_core": in_core,
            "n_candidates": len(cands),
            "n_distractors": len(distractors),
            "n_bg_within_50km": n_bg_50,
            "n_bg_within_100km": n_bg_100,
            "min_true_distance_km": round(min_true_d, 2),
            "min_true_gap_days": round(min_true_t, 1),
            "scorers": per_scorer,
        }
        if meta_extra:
            rec.update(meta_extra)
        return rec

    def aggregate_eval(query_logs: list[dict[str, Any]], boot_seed_offset: int = 0) -> dict[str, Any]:
        n_q = len(query_logs)
        if n_q == 0:
            return {"n_queries": 0, "metrics": {}, "paired_permutation_tests": {}, "queries": []}
        rng = np.random.default_rng(SEED + 404 + boot_seed_offset)
        n_boot = 2000
        boot_idx = rng.integers(0, n_q, size=(n_boot, n_q))

        metrics: dict[str, Any] = {}
        for sname in scorer_names:
            h1 = np.array([q["scorers"][sname]["hit_at_1"] for q in query_logs])
            h5 = np.array([q["scorers"][sname]["hit_at_5"] for q in query_logs])
            h10 = np.array([q["scorers"][sname]["hit_at_10"] for q in query_logs])
            rr = np.array([q["scorers"][sname]["rr"] for q in query_logs])
            ap = np.array([q["scorers"][sname]["ap"] for q in query_logs])

            def ci(arr: np.ndarray) -> list[float]:
                b = arr[boot_idx].mean(axis=1)
                return [round(float(np.percentile(b, 2.5)), 4), round(float(np.percentile(b, 97.5)), 4)]

            metrics[sname] = {
                "hits_at_1": round(float(h1.mean()), 4),
                "hits_at_5": round(float(h5.mean()), 4),
                "hits_at_5_ci95": ci(h5),
                "hits_at_10": round(float(h10.mean()), 4),
                "hits_at_10_ci95": ci(h10),
                "mrr": round(float(rr.mean()), 4),
                "mrr_ci95": ci(rr),
                "mean_ap": round(float(ap.mean()), 4),
                "mean_ap_ci95": ci(ap),
            }

        perm_tests: dict[str, Any] = {}
        for model_nm in ("NB-KDE LLR", "Reich-Porter Bayes", "L2 Logistic LLR", "Space + Time Only"):
            perm_tests[model_nm] = {}
            for base_nm in ("Nearest-by-Time", "Nearest-by-Distance"):
                diff_rr = np.array([q["scorers"][model_nm]["rr"] - q["scorers"][base_nm]["rr"] for q in query_logs])
                diff_h5 = np.array([q["scorers"][model_nm]["hit_at_5"] - q["scorers"][base_nm]["hit_at_5"] for q in query_logs])
                obs_rr = float(diff_rr.mean())
                obs_h5 = float(diff_h5.mean())
                if n_q <= 16:
                    signs = np.array(list(itertools.product((-1.0, 1.0), repeat=n_q)))
                else:
                    signs = rng.choice((-1.0, 1.0), size=(20000, n_q))
                null_rr = (signs * diff_rr[None, :]).mean(axis=1)
                null_h5 = (signs * diff_h5[None, :]).mean(axis=1)
                perm_tests[model_nm][f"vs_{base_nm}"] = {
                    "delta_mrr": round(obs_rr, 4),
                    "p_two_sided_mrr": round(float(np.mean(np.abs(null_rr) >= abs(obs_rr) - 1e-12)), 4),
                    "delta_hits5": round(obs_h5, 4),
                    "p_two_sided_hits5": round(float(np.mean(np.abs(null_h5) >= abs(obs_h5) - 1e-12)), 4),
                }

        return {
            "n_queries": n_q,
            "mean_candidates_per_query": round(float(np.mean([q["n_candidates"] for q in query_logs])), 1),
            "mean_bg_within_50km": round(float(np.mean([q["n_bg_within_50km"] for q in query_logs])), 1),
            "mean_bg_within_100km": round(float(np.mean([q["n_bg_within_100km"] for q in query_logs])), 1),
            "metrics": metrics,
            "paired_permutation_tests": perm_tests,
            "queries": query_logs,
        }

    # --- TIER 1: Strict Astra §4.1 Prospective Pre-Linkage Evaluation (2 series, 6 pairs) ---
    prosp_pairs_raw = ind_raw.get("prospective_pairs", [])
    tier1_all_pairs_native = []
    tier1_all_pairs_moat_fixed = []
    tier1_once_per_series_moat_fixed = []
    seen_t1_series = set()

    for pp in prosp_pairs_raw:
        sid = pp["series_id"]
        inc_a = inc_by_id[pp["earlier_incident_id"]]
        inc_b = inc_by_id[pp["later_incident_id"]]
        decision_ord = inc_b["a"]
        assert inc_a["pub_ord"] is not None and inc_a["pub_ord"] < decision_ord

        # Distractors: strictly published BEFORE target_b's start date
        distractors = [bg for bg in bg_pool if bg["pub_ord"] is not None and bg["pub_ord"] < decision_ord and bg["b"] <= decision_ord]
        in_core = sid == "IND-S01"
        q_nat = score_query_against_pool(inc_b, [inc_a], distractors, sid, in_core, {"lead_time_days": pp["lead_time_days"], "mode": "native"})
        tier1_all_pairs_native.append(q_nat)

        if in_core:
            q_fix = dict(q_nat, mode="native_in_region")
        else:
            # Translate Cheshire IND-S02 rigidly onto Bournemouth/Poole centroid (50.72, -1.93) to eliminate 270 km moat
            tr_pair = _translate_series_to_region([inc_a, inc_b], 50.72, -1.93)
            q_fix = score_query_against_pool(tr_pair[1], [tr_pair[0]], distractors, sid, False, {"lead_time_days": pp["lead_time_days"], "mode": "region_translated_no_moat"})
        tier1_all_pairs_moat_fixed.append(q_fix)
        if sid not in seen_t1_series:
            seen_t1_series.add(sid)
            tier1_once_per_series_moat_fixed.append(q_fix)

    # --- TIER 2: Strict Out-of-Sample External Generalization (11 Native Five-County Core & 19 All-UK Series, Scored Once Each) ---
    # Deterministic Southern England anchor pool for translating the 8 non-core UK series (zero moat!)
    south_anchors = [
        (50.72, -1.98),  # Poole
        (50.90, -1.40),  # Southampton
        (51.07, -1.79),  # Salisbury
        (50.72, -3.53),  # Exeter
        (51.27, -2.48),  # Somerset central
        (50.82, -1.09),  # Portsmouth/Havant
        (50.79, -2.00),  # Wimborne/Ferndown
        (51.26, -1.09),  # Basingstoke
    ]

    def build_tier2_queries(
        series_subset: list[dict[str, Any]],
        moat_control_translate: bool,
        max_lookback_days: int | None,
    ) -> list[dict[str, Any]]:
        logs = []
        tr_idx = 0
        for ser in series_subset:
            incs = ser["incidents"]
            if len(incs) < 2:
                continue
            if moat_control_translate and not ser["in_five_county_core"]:
                alat, alon = south_anchors[tr_idx % len(south_anchors)]
                incs_use = _translate_series_to_region(incs, alat, alon)
                tr_idx += 1
                coord_mode = "region_translated_no_moat"
            else:
                incs_use = incs
                coord_mode = "native"

            # Score EACH series ONCE: pick earliest follow-up incident B whose start >= earliest incident A's start
            # (preferring the earliest truly prospective pair if present, else incidents[0] -> incidents[1])
            if ser["has_truly_prospective_pair"]:
                t1_match = next(pp for pp in prosp_pairs_raw if pp["series_id"] == ser["series_id"])
                a_id, b_id = t1_match["earlier_incident_id"], t1_match["later_incident_id"]
                inc_a = next(x for x in incs_use if x["id"] == a_id)
                inc_b = next(x for x in incs_use if x["id"] == b_id)
                prior_list = [inc_a]
            else:
                inc_a, inc_b = incs_use[0], incs_use[1]
                prior_list = [inc_a]

            decision_ord = inc_b["b"]
            # Real Southern England distractors occurring prior to decision_ord (within optional lookback)
            # Note: if an external series predates 2022-02-09 (earliest frozen observation), use matched calendar-day window
            distractors = [
                bg
                for bg in bg_pool
                if bg["mid"] <= decision_ord
                and (max_lookback_days is None or (decision_ord - bg["mid"]) <= max_lookback_days)
            ]
            # Require at least 15 real background distractors so early-2022 series don't have empty pools
            if len(distractors) < 15:
                # Fallback: include nearest-in-time historical background controls (preserving realistic competitor pool)
                distractors = sorted(bg_pool, key=lambda bg: abs(bg["mid"] - inc_b["mid"]))[:40]
                pool_note = "nearest_40_temporal_pool_early_date"
            else:
                pool_note = "strict_prior_real_pool"

            logs.append(
                score_query_against_pool(
                    inc_b,
                    prior_list,
                    distractors,
                    ser["series_id"],
                    ser["in_five_county_core"],
                    {"coord_mode": coord_mode, "pool_note": pool_note, "is_exact_day_only": ser["is_exact_day_only"]},
                )
            )
        return logs

    core_series = [s for s in parsed_series if s["in_five_county_core"]]
    exact_series = [s for s in parsed_series if s["is_exact_day_only"]]

    t2_core_all = aggregate_eval(build_tier2_queries(core_series, moat_control_translate=False, max_lookback_days=None), boot_seed_offset=1)
    t2_core_365 = aggregate_eval(build_tier2_queries(core_series, moat_control_translate=False, max_lookback_days=365), boot_seed_offset=2)
    t2_all19_moat_fixed = aggregate_eval(build_tier2_queries(parsed_series, moat_control_translate=True, max_lookback_days=None), boot_seed_offset=3)
    t2_all19_native = aggregate_eval(build_tier2_queries(parsed_series, moat_control_translate=False, max_lookback_days=None), boot_seed_offset=4)
    t2_exact_moat_fixed = aggregate_eval(build_tier2_queries(exact_series, moat_control_translate=True, max_lookback_days=None), boot_seed_offset=5)

    # --- TIER 3: Property-Blind Background Dilution Test on DOR-15 (99 Frozen + 80 Ordinary Controls = 179 Candidates) ---
    query = ctx["query"]
    idf_dil = compute_idf(ctx["hist"] + [query])
    cands_179 = ctx["hist"] + controls_norm
    dilution_results = {}
    for mname in ("NB-KDE LLR", "Reich-Porter Bayes", "L2 Logistic LLR"):
        mdl = models[mname]
        sc_179 = {
            c["id"]: sum(mdl.score_components(pair_raw_features(query, c, "town_geodesic", idf_dil, None, coarse_tool=True)))
            for c in cands_179
        }
        rks_179 = compute_ranks(sc_179)
        top10 = sorted(cands_179, key=lambda c: -sc_179[c["id"]])[:10]
        n_ctl_top5 = sum(c["id"].startswith("CTL-") for c in top10[:5])
        n_ctl_top10 = sum(c["id"].startswith("CTL-") for c in top10)
        dilution_results[mname] = {
            "n_total_candidates": len(cands_179),
            "n_property_blind_controls_in_top5": n_ctl_top5,
            "n_property_blind_controls_in_top10": n_ctl_top10,
            "focal_ranks_in_179": {cid: rks_179[cid] for cid in FOCAL_IDS},
            "top10_mixed_shortlist": [
                {
                    "rank": idx + 1,
                    "id": c["id"],
                    "source": "property_blind_control" if c["id"].startswith("CTL-") else "frozen_register",
                    "town": c["town"],
                    "start": c["start"],
                    "d_km": round(haversine_km_rad(query["point"], c["point"]), 1),
                    "t_days": round(abs(query["mid"] - c["mid"]), 1),
                    "props": sorted(c["props"]),
                    "score": round(float(sc_179[c["id"]]), 3),
                }
                for idx, c in enumerate(top10)
            ],
        }

    return {
        "available": True,
        "empirical_observability_ceiling": {
            "total_independent_convicted_series": len(parsed_series),
            "five_county_core_series": len(core_series),
            "wider_england_series": len(parsed_series) - len(core_series),
            "total_linked_pairs": len(ind_raw.get("all_linked_pairs", [])),
            "truly_prospective_series": sum(s["has_truly_prospective_pair"] for s in parsed_series),
            "truly_prospective_pairs": len(prosp_pairs_raw),
            "pct_series_with_zero_pre_linkage_appeal": round(100.0 * (len(parsed_series) - sum(s["has_truly_prospective_pair"] for s in parsed_series)) / len(parsed_series), 1),
            "interpretation": (
                "Only 2/19 (10.5%) independent court-convicted UK residential burglary series (6/118 = 5.1% linked pairs) "
                "had a verifiable public appeal published strictly before a subsequent burglary in the series; 17/19 (89.5%) "
                "were sub-appeal-latency bursts or covertly linked OCG series. This empirically quantifies Astra §4.1's prospective gap."
            ),
        },
        "background_pool_counts": {
            "frozen_baseline_individual": len(ctx["hist"]),
            "property_blind_matched_controls": len(controls_norm),
            "total_real_southern_england_background": len(bg_pool),
        },
        "tier1_strict_prospective_astra_4_1": {
            "once_per_series_moat_fixed_n2": aggregate_eval(tier1_once_per_series_moat_fixed, boot_seed_offset=10),
            "all_6_prospective_pairs_native": aggregate_eval(tier1_all_pairs_native, boot_seed_offset=11),
            "all_6_prospective_pairs_moat_fixed": aggregate_eval(tier1_all_pairs_moat_fixed, boot_seed_offset=12),
        },
        "tier2_external_convicted_generalization": {
            "five_county_core_native_n11_all_prior": t2_core_all,
            "five_county_core_native_n11_le_365d": t2_core_365,
            "all_19_series_moat_controlled": t2_all19_moat_fixed,
            "all_19_series_native_unadjusted": t2_all19_native,
            "exact_day_series_moat_controlled": t2_exact_moat_fixed,
        },
        "tier3_dor15_property_blind_dilution_179": dilution_results,
    }


# ---------------------------------------------------------------------------
# MODULE 3: Positive-Unlabelled (PU) Learning (Method 3)
# ---------------------------------------------------------------------------
def _fit_nnpu_linear(
    X_pos: np.ndarray,
    X_unl: np.ndarray,
    pi: float,
    l2_reg: float = 0.03,
    loss_type: str = "logistic",
) -> tuple[np.ndarray, float, dict[str, Any]]:
    """
    Class-Balanced Non-Negative PU Risk Minimization (Kiryo et al. 2017, NeurIPS;
    scaled by 1/(2*pi) on positive risk and 1/(2*(1-pi)) on non-negative negative risk
    to prevent trivial all-negative collapse under severe class imbalance pi << 0.05):
        R_bal_nnPU(w, b) = 0.5 * E_P[l(+f(x))]
                         + (0.5 / (1 - pi)) * max(0, E_U[l(-f(x))] - pi * E_P[l(-f(x))])
                         + 0.5 * l2_reg * ||w||^2
    Note: Under exact logistic loss l(z) = log(1 + exp(-z)), the population minimizer of
    R_bal_nnPU is f*(x) = log(p_1(x) / p_0(x)) (the exact PU-decontaminated log-likelihood ratio!).
    Uses smooth softplus_beta (beta=50) during L-BFGS-B optimization, verified against exact hinge.
    """
    d = X_pos.shape[1]
    beta_sp = 50.0
    neg_scale = 0.5 / max(1e-6, 1.0 - pi)

    def loss_fn(z: np.ndarray) -> np.ndarray:
        if loss_type == "sigmoid":
            return expit(-z)
        return np.logaddexp(0.0, -z)

    def loss_grad(z: np.ndarray) -> np.ndarray:
        if loss_type == "sigmoid":
            s = expit(-z)
            return -s * (1.0 - s)
        return -expit(-z)

    def obj_and_grad(theta: np.ndarray) -> tuple[float, np.ndarray]:
        w, b = theta[:d], theta[d]
        zp = X_pos @ w + b
        zu = X_unl @ w + b

        lp_pos = loss_fn(zp)
        lp_neg = loss_fn(-zp)
        lu_neg = loss_fn(-zu)

        rp_pos = float(lp_pos.mean())
        rp_neg = float(lp_neg.mean())
        ru_neg = float(lu_neg.mean())
        neg_risk = ru_neg - pi * rp_neg

        if beta_sp * neg_risk > 30.0:
            sp_val = neg_risk
            sp_deriv = 1.0
        elif beta_sp * neg_risk < -30.0:
            sp_val = 0.0
            sp_deriv = 0.0
        else:
            sp_val = math.log1p(math.exp(beta_sp * neg_risk)) / beta_sp
            sp_deriv = float(expit(beta_sp * neg_risk))

        val = 0.5 * rp_pos + neg_scale * sp_val + 0.5 * l2_reg * float(np.dot(w, w))

        gp_pos = loss_grad(zp) / len(X_pos)
        gp_neg = -loss_grad(-zp) / len(X_pos)
        gu_neg = -loss_grad(-zu) / len(X_unl)

        dw = (
            0.5 * (X_pos.T @ gp_pos)
            + neg_scale * sp_deriv * ((X_unl.T @ gu_neg) - pi * (X_pos.T @ gp_neg))
            + l2_reg * w
        )
        db = 0.5 * float(gp_pos.sum()) + neg_scale * sp_deriv * (float(gu_neg.sum()) - pi * float(gp_neg.sum()))
        return val, np.append(dw, db)

    best_theta = np.zeros(d + 1)
    best_exact = float("inf")
    inits = [
        np.zeros(d + 1),
        np.array([-1.0, -1.0, 0.2, 0.0, 0.4, -0.5]),
    ]
    for init in inits:
        res = minimize(obj_and_grad, init, jac=True, method="L-BFGS-B", options={"maxiter": 400, "ftol": 1e-11})
        th = res.x
        w, b = th[:d], th[d]
        zp = X_pos @ w + b
        zu = X_unl @ w + b
        raw_nr = float(loss_fn(-zu).mean()) - pi * float(loss_fn(-zp).mean())
        exact_risk = 0.5 * float(loss_fn(zp).mean()) + neg_scale * max(0.0, raw_nr) + 0.5 * l2_reg * float(np.dot(w, w))
        if exact_risk < best_exact:
            best_exact = exact_risk
            best_theta = th

    w_opt, b_opt = best_theta[:d], float(best_theta[d])
    zp = X_pos @ w_opt + b_opt
    zu = X_unl @ w_opt + b_opt
    raw_neg_risk = float(loss_fn(-zu).mean()) - pi * float(loss_fn(-zp).mean())
    return w_opt, b_opt, {
        "loss_type": loss_type,
        "exact_bal_nnpu_risk": round(best_exact, 6),
        "raw_neg_risk_term": round(raw_neg_risk, 6),
        "clamped_at_zero": raw_neg_risk < 0.0,
    }


def _fit_pu_decontaminated_bayes_llr(
    pos_feats: list[tuple],
    unl_feats: list[tuple],
    pi_total: float,
    pi_labelled: float,
) -> Any:
    """
    Closed-form Mixture-Decontaminated Factorized Bayes LLR:
    Since p_U(x) = (1 - pi_tilde) p_0(x) + pi_tilde p_1(x), where pi_tilde = max(0, (pi_total - pi_labelled)/(1 - pi_labelled)),
    the decontaminated negative density is p_0(x) = max(eps, (p_U(x) - pi_tilde * p_1(x)) / (1 - pi_tilde)).
    """
    pi_tilde = max(0.0, min(0.25, (pi_total - pi_labelled) / max(1e-9, 1.0 - pi_labelled)))
    pp = list(zip(*pos_feats))
    uu = list(zip(*unl_feats))

    def make_decont_kde(pos: list[float], unl: list[float], bp: float, floor: float, lim: float):
        bu = max(floor, pstdev(unl) * (len(unl) ** (-0.2)))
        n_p, n_u = float(len(pos)), float(len(unl))
        t_p = [(x, math.log(k / n_p) - math.log(bp) - 0.5 * math.log(2.0 * math.pi)) for x, k in collections.Counter(pos).items()]
        t_u = [(x, math.log(k / n_u) - math.log(bu) - 0.5 * math.log(2.0 * math.pi)) for x, k in collections.Counter(unl).items()]

        def log_d(terms: list[tuple[float, float]], bw: float, x: float) -> float:
            vals = [a - 0.5 * ((x - v) / bw) ** 2 for v, a in terms]
            m = max(vals)
            return m + math.log(sum(math.exp(q - m) for q in vals))

        @lru_cache(maxsize=None)
        def llr(x: float) -> float:
            lp1 = log_d(t_p, bp, x)
            lpu = log_d(t_u, bu, x)
            p1 = math.exp(lp1)
            pu = math.exp(lpu)
            p0 = max(1e-12, (pu - pi_tilde * p1) / (1.0 - pi_tilde))
            return max(-lim, min(lim, math.log(max(1e-12, p1) / p0)))

        return llr

    def make_decont_bin(pos: list[int], unl: list[int]):
        p1 = (sum(pos) + 1.5) / (len(pos) + 3.0)
        pu = (sum(unl) + 1.5) / (len(unl) + 3.0)
        p0 = max(0.005, min(0.995, (pu - pi_tilde * p1) / (1.0 - pi_tilde)))
        v1 = math.log(p1 / p0)
        v0 = math.log((1.0 - p1) / (1.0 - p0))
        return lambda x: v1 if x else v0

    fns = [
        make_decont_kde(list(pp[0]), list(uu[0]), 1.5, 0.35, 6.0),
        make_decont_kde(list(pp[1]), list(uu[1]), 0.9, 0.35, 6.0),
        make_decont_kde(list(pp[2]), list(uu[2]), 0.35, 0.15, 4.0),
        make_decont_bin(list(pp[3]), list(uu[3])),
        make_decont_bin(list(pp[4]), list(uu[4])),
    ]
    return lambda feat: sum(fns[k](feat[k]) for k in range(5))


def _incident_disjoint_folds(train: list[dict[str, Any]], seed: int) -> list[set[str]]:
    """3-fold incident-disjoint partition placing PL, BH, FA in separate folds & stratifying unlinked incidents."""
    rng = np.random.default_rng(seed)
    folds: list[set[str]] = [set(SERIES["PL"]), set(SERIES["BH"]), set(SERIES["FA"])]
    labelled = set().union(*folds)
    unlinked = [r for r in train if r["id"] not in labelled]
    by_strata = collections.defaultdict(list)
    for r in unlinked:
        by_strata[(r["county"], r["site"])].append(r["id"])
    f_idx = 0
    for key in sorted(by_strata):
        ids = list(by_strata[key])
        rng.shuffle(ids)
        for i in ids:
            folds[f_idx % 3].add(i)
            f_idx += 1
    assert len(folds[0] & folds[1]) == 0 and len(folds[1] & folds[2]) == 0 and len(folds[0] & folds[2]) == 0
    return folds


def run_module3_pu_learning(ctx: dict[str, Any]) -> dict[str, Any]:
    """
    Comprehensive Positive-Unlabelled (PU) Learning suite addressing unlabelled-pair contamination:
      1. Elkan & Noto (2008) out-of-fold propensity c-hat & calibrated posterior P(y=1|x)
      2. Closed-form Mixture-Decontaminated Bayes LLR across pi in {0.002, 0.005, 0.01, 0.02, 0.05}
      3. Non-Negative PU Risk (nnPU, Kiryo et al. 2017) across pi in {0.002..0.05} with zero-leakage CV
      4. Bagging PU (Mordelet & Vert 2014, B=200) & Spy-Positive Reliable-Negative PU (Liu et al. 2002)
      5. Targeted "What-If" latent-positive contamination tests (ST, WM, WM-cluster, ST+WM, ST+WM+PY+TS)
    """
    train = ctx["train"]
    hist = ctx["hist"]
    query = ctx["query"]
    bundles = ctx["bundles"]
    osrm = ctx["osrm"]
    idf_tr = compute_idf(train)
    idf_q = compute_idf(hist + [query])
    labels_all = {i: k for k, grp in SERIES.items() for i in grp}

    # Precompute all 3,403 benchmark pairs & 99 DOR-15 pairs
    pair_meta = []
    pair_feats = []
    pair_y = []
    for a, b in itertools.combinations(train, 2):
        good = int(a["id"] in labels_all and labels_all[a["id"]] == labels_all.get(b["id"]))
        f = pair_raw_features(a, b, "town_geodesic", idf_tr, osrm, coarse_tool=False)
        pair_meta.append((a["id"], b["id"], f[5], f[6]))
        pair_feats.append(f)
        pair_y.append(good)
    pair_y_arr = np.array(pair_y, dtype=int)
    X_all = np.array([[f[0], f[1], f[2], f[3], f[4]] for f in pair_feats], dtype=float)
    t_all = np.array([m[3] for m in pair_meta], dtype=float)
    pi_labelled = float(pair_y_arr.mean())  # 7 / 3403 = 0.002057

    q_feats = [pair_raw_features(query, r, "town_geodesic", idf_q, osrm, coarse_tool=True) for r in hist]
    X_q = np.array([[f[0], f[1], f[2], f[3], f[4]] for f in q_feats], dtype=float)
    q_ids = [r["id"] for r in hist]

    # Reference baseline (standard NB-KDE & L2 Logistic on DOR-15)
    pos_all = [pair_feats[i] for i in range(len(pair_feats)) if pair_y_arr[i] == 1]
    unl_all = [pair_feats[i] for i in range(len(pair_feats)) if pair_y_arr[i] == 0]
    base_nb = NaiveBayesKDEModel(True, True).fit(pos_all, unl_all)
    base_nb_scores = {q_ids[i]: sum(base_nb.score_components(q_feats[i])) for i in range(len(q_ids))}
    base_nb_vec = np.array([base_nb_scores[i] for i in q_ids])
    base_nb_top5_bd = set(sorted({g: max(base_nb_scores[i] for i in ids) for g, ids in bundles.items()}, key=lambda g: max(base_nb_scores[i] for i in bundles[g]), reverse=True)[:5])

    def summarize_dor15_ranking(scores_map: dict[str, float]) -> dict[str, Any]:
        vec = np.array([scores_map[i] for i in q_ids])
        rho, _ = spearmanr(base_nb_vec, vec)
        tau, _ = kendalltau(base_nb_vec, vec)
        bd_scores = {g: max(scores_map[i] for i in ids) for g, ids in bundles.items()}
        rk_bd = compute_ranks(bd_scores)
        top5_bd = sorted(bd_scores, key=bd_scores.get, reverse=True)[:5]
        return {
            "spearman_rho_vs_base": round(float(rho), 4),
            "kendall_tau_vs_base": round(float(tau), 4),
            "top5_bundle_overlap_of_5": len(set(top5_bd) & base_nb_top5_bd),
            "top5_bundles": top5_bd,
            "focal_bundle_ranks": {bk: rk_bd[bk] for bk, _ in FOCAL_BUNDLES},
            "focal_bundle_scores": {bk: round(float(bd_scores[bk]), 4) for bk, _ in FOCAL_BUNDLES},
        }

    # --- 3A. Zero-Leakage Incident-Disjoint CV for Elkan-Noto c-hat & nnPU / PU-Bayes ---
    pi_grid = [0.002, 0.005, 0.01, 0.02, 0.05]
    n_repeats_cv = 15

    en_c_hats = []
    en_oof_pos_probs = []
    en_oof_unl_probs = []

    cv_metrics: dict[str, dict[str, list[dict[str, float]]]] = {
        k: {"all": [], "le_180d": [], "le_90d": []}
        for k in ["Standard_L2_Logistic", "NB_KDE_Baseline"] + [f"nnPU_pi_{pi:.3f}" for pi in pi_grid] + [f"PUBayes_pi_{pi:.3f}" for pi in pi_grid]
    }

    # Track spy-filtered unlabelled pairs on rep 0
    spy_flagged_counts = collections.Counter()

    for rep in range(n_repeats_cv):
        folds = _incident_disjoint_folds(train, SEED + 700 + rep)
        inc_to_fold = {i: f for f, s in enumerate(folds) for i in s}

        # Pre-assign pair owner fold (0% pair overlap: both-in-fold -> that fold; cross-fold -> max fold)
        owner_fold = np.array([max(inc_to_fold[m[0]], inc_to_fold[m[1]]) for m in pair_meta], dtype=int)
        pair_f0 = np.array([inc_to_fold[m[0]] for m in pair_meta], dtype=int)
        pair_f1 = np.array([inc_to_fold[m[1]] for m in pair_meta], dtype=int)

        oof_scores: dict[str, np.ndarray] = {k: np.zeros(len(pair_meta)) for k in cv_metrics}
        oof_en_prob = np.zeros(len(pair_meta))

        for fk in range(3):
            tr_mask = (pair_f0 != fk) & (pair_f1 != fk)
            ev_mask = owner_fold == fk
            assert not np.any(tr_mask & ev_mask), "Zero-leakage violated!"

            X_tr, y_tr = X_all[tr_mask], pair_y_arr[tr_mask]
            X_ev = X_all[ev_mask]
            scaler = StandardScaler().fit(X_tr)
            X_tr_s = scaler.transform(X_tr)
            X_ev_s = scaler.transform(X_ev)

            # Standard L2 Logistic (unbalanced probabilities for Elkan-Noto g(x)=P(s=1|x))
            clf_en = LogisticRegression(C=1.0, max_iter=500, random_state=SEED).fit(X_tr_s, y_tr)
            p_ev = clf_en.predict_proba(X_ev_s)[:, 1]
            oof_en_prob[ev_mask] = p_ev

            # Balanced L2 Logistic baseline
            clf_bal = LogisticRegression(C=1.0, class_weight="balanced", max_iter=500, random_state=SEED).fit(X_tr_s, y_tr)
            oof_scores["Standard_L2_Logistic"][ev_mask] = clf_bal.decision_function(X_ev_s)

            # NB-KDE & Mixture-Decontaminated PU-Bayes
            tr_idx = np.where(tr_mask)[0]
            ev_idx = np.where(ev_mask)[0]
            p_tr_f = [pair_feats[i] for i in tr_idx if pair_y_arr[i] == 1]
            u_tr_f = [pair_feats[i] for i in tr_idx if pair_y_arr[i] == 0]
            nb_m = NaiveBayesKDEModel(True, True).fit(p_tr_f, u_tr_f)
            oof_scores["NB_KDE_Baseline"][ev_mask] = [sum(nb_m.score_components(pair_feats[i])) for i in ev_idx]

            pi_lab_fold = len(p_tr_f) / len(tr_idx)
            for pi in pi_grid:
                if rep < 5:  # Decontaminated KDE is deterministic/smooth across repeats
                    pu_fn = _fit_pu_decontaminated_bayes_llr(p_tr_f, u_tr_f, pi, pi_lab_fold)
                    oof_scores[f"PUBayes_pi_{pi:.3f}"][ev_mask] = [pu_fn(pair_feats[i]) for i in ev_idx]
                w_pu, b_pu, _ = _fit_nnpu_linear(X_tr_s[y_tr == 1], X_tr_s[y_tr == 0], pi=pi, l2_reg=0.05, loss_type="logistic")
                oof_scores[f"nnPU_pi_{pi:.3f}"][ev_mask] = X_ev_s @ w_pu + b_pu

        pos_en = oof_en_prob[pair_y_arr == 1]
        unl_en = oof_en_prob[pair_y_arr == 0]
        en_c_hats.append(float(pos_en.mean()))
        en_oof_pos_probs.append(pos_en)
        en_oof_unl_probs.append(unl_en)

        # Spy-Positive threshold (15th percentile of held-out positive scores)
        spy_thresh = float(np.percentile(oof_scores["NB_KDE_Baseline"][pair_y_arr == 1], 15))
        for idx_u in np.where(pair_y_arr == 0)[0]:
            if oof_scores["NB_KDE_Baseline"][idx_u] >= spy_thresh:
                spy_flagged_counts[f"{pair_meta[idx_u][0]}--{pair_meta[idx_u][1]}"] += 1

        for mkey, sc_vec in oof_scores.items():
            if mkey.startswith("PUBayes_") and rep >= 5:
                continue
            for wname, wmask in [("all", np.ones(len(pair_y_arr), dtype=bool)), ("le_180d", t_all <= 180.0), ("le_90d", t_all <= 90.0)]:
                yt = pair_y_arr[wmask]
                ys = sc_vec[wmask]
                auc = float(roc_auc_score(yt, ys))
                ap = float(average_precision_score(yt, ys))
                top10_hits = float(yt[np.argsort(-ys)[:10]].sum())
                cv_metrics[mkey][wname].append({"auc": auc, "ap": ap, "hits10": top10_hits})

    # Summarize CV metrics
    cv_summary = {}
    for mkey, wdict in cv_metrics.items():
        cv_summary[mkey] = {}
        for wname, rows_w in wdict.items():
            cv_summary[mkey][wname] = {
                "auc_mean": round(float(np.mean([r["auc"] for r in rows_w])), 4),
                "ap_mean": round(float(np.mean([r["ap"] for r in rows_w])), 4),
                "hits10_mean": round(float(np.mean([r["hits10"] for r in rows_w])), 2),
            }

    c_hat_mean = float(np.mean(en_c_hats))
    c_hat_ci = [round(float(np.percentile(en_c_hats, 2.5)), 4), round(float(np.percentile(en_c_hats, 97.5)), 4)]
    implied_pi_en = pi_labelled / max(1e-6, c_hat_mean)

    # --- 3B. Full-Data PU Models Evaluated on DOR-15 ---
    scaler_full = StandardScaler().fit(X_all)
    X_all_s = scaler_full.transform(X_all)
    X_q_s = scaler_full.transform(X_q)

    # Elkan-Noto calibrated probabilities on DOR-15
    clf_en_full = LogisticRegression(C=1.0, max_iter=500, random_state=SEED).fit(X_all_s, pair_y_arr)
    en_g_q = clf_en_full.predict_proba(X_q_s)[:, 1]
    en_p_q = np.clip(en_g_q / max(1e-6, c_hat_mean), 1e-6, 1.0 - 1e-6)
    en_llr_q = np.log(en_p_q / (1.0 - en_p_q)) - math.log(implied_pi_en / max(1e-6, 1.0 - implied_pi_en))
    en_dor15 = summarize_dor15_ranking({q_ids[i]: float(en_llr_q[i]) for i in range(len(q_ids))})
    en_dor15["top5_calibrated_probs"] = [
        {"id": q_ids[i], "g_s1_given_x": round(float(en_g_q[i]), 5), "p_y1_given_x_en": round(float(en_p_q[i]), 4)}
        for i in np.argsort(-en_p_q)[:5]
    ]

    # PU-Decontaminated Bayes & nnPU across pi grid on DOR-15
    pu_bayes_by_pi = {}
    nnpu_by_pi = {}
    for pi in pi_grid:
        pu_fn = _fit_pu_decontaminated_bayes_llr(pos_all, unl_all, pi, pi_labelled)
        sc_pub = {q_ids[i]: float(pu_fn(q_feats[i])) for i in range(len(q_ids))}
        pu_bayes_by_pi[f"{pi:.3f}"] = {
            **summarize_dor15_ranking(sc_pub),
            "mean_llr_shift_top10": round(
                float(np.mean([sc_pub[i] - base_nb_scores[i] for i in sorted(base_nb_scores, key=base_nb_scores.get, reverse=True)[:10]])), 4
            ),
        }
        w_pu, b_pu, opt_info = _fit_nnpu_linear(X_all_s[pair_y_arr == 1], X_all_s[pair_y_arr == 0], pi=pi, l2_reg=0.05, loss_type="logistic")
        sc_nnpu = {q_ids[i]: float(X_q_s[i] @ w_pu + b_pu) for i in range(len(q_ids))}
        nnpu_by_pi[f"{pi:.3f}"] = {
            **summarize_dor15_ranking(sc_nnpu),
            "std_weights": {k: round(float(v), 4) for k, v in zip(["Space", "Time", "Property", "Method", "Premises"], w_pu)},
            "intercept": round(b_pu, 4),
            "opt_diagnostics": opt_info,
        }

    # Bagging PU (Mordelet & Vert 2014, B = 200 bags, K_U = 140)
    rng_bag = np.random.default_rng(SEED + 909)
    n_bags = 200
    k_u = 140
    pos_idx = np.where(pair_y_arr == 1)[0]
    unl_idx = np.where(pair_y_arr == 0)[0]
    bag_q_sum = np.zeros(len(q_ids))
    oob_u_sum = np.zeros(len(pair_y_arr))
    oob_u_cnt = np.zeros(len(pair_y_arr))
    for _ in range(n_bags):
        sub_u = rng_bag.choice(unl_idx, size=k_u, replace=False)
        tr_b = np.concatenate([pos_idx, sub_u])
        yb = np.concatenate([np.ones(len(pos_idx), dtype=int), np.zeros(k_u, dtype=int)])
        clf_b = LogisticRegression(C=1.0, class_weight="balanced", max_iter=300, random_state=SEED).fit(X_all_s[tr_b], yb)
        bag_q_sum += clf_b.decision_function(X_q_s)
        in_bag = np.zeros(len(pair_y_arr), dtype=bool)
        in_bag[sub_u] = True
        oob_mask = (pair_y_arr == 0) & (~in_bag)
        oob_u_sum[oob_mask] += clf_b.predict_proba(X_all_s[oob_mask])[:, 1]
        oob_u_cnt[oob_mask] += 1.0
    bag_q_avg = bag_q_sum / n_bags
    bagging_pu = summarize_dor15_ranking({q_ids[i]: float(bag_q_avg[i]) for i in range(len(q_ids))})
    oob_scores = oob_u_sum / np.maximum(1.0, oob_u_cnt)
    top_oob_unl = [
        {"pair": f"{pair_meta[i][0]}--{pair_meta[i][1]}", "d_km": round(pair_meta[i][2], 1), "t_days": round(pair_meta[i][3], 1), "bag_pu_prob": round(float(oob_scores[i]), 4)}
        for i in unl_idx[np.argsort(-oob_scores[unl_idx])[:10]]
    ]
    bagging_pu["n_bags"] = n_bags
    bagging_pu["top10_suspected_latent_unlabelled_pairs"] = top_oob_unl

    # Spy-Positive Reliable-Negative PU (exclude pairs flagged in >= 50% of CV repeats as contaminated)
    contam_pairs = {p for p, c in spy_flagged_counts.items() if c >= (n_repeats_cv / 2.0)}
    rn_feats = [pair_feats[i] for i in unl_idx if f"{pair_meta[i][0]}--{pair_meta[i][1]}" not in contam_pairs]
    spy_nb = NaiveBayesKDEModel(True, True).fit(pos_all, rn_feats)
    spy_sc = {q_ids[i]: sum(spy_nb.score_components(q_feats[i])) for i in range(len(q_ids))}
    spy_pu = {
        **summarize_dor15_ranking(spy_sc),
        "n_unlabelled_filtered_as_potential_contaminants": len(contam_pairs),
        "pct_unlabelled_filtered": round(100.0 * len(contam_pairs) / len(unl_idx), 2),
        "sample_filtered_pairs": sorted(contam_pairs)[:12],
    }

    # --- 3C. Targeted Latent-Positive "What-If" Contamination Scenarios ---
    whatif_defs = {
        "whatif_ST_only": {frozenset(("DOR-08", "DOR-14"))},
        "whatif_WM_pair_only": {frozenset(("DOR-10", "DOR-11"))},
        "whatif_WM_full_cluster": {frozenset(p) for p in itertools.combinations(["DOR-10", "DOR-11", "DOR-12", "DOR-13"], 2)},
        "whatif_ST_plus_WM": {frozenset(("DOR-08", "DOR-14")), frozenset(("DOR-10", "DOR-11"))},
    }
    whatif_results = {}
    for wname, extra_pos_set in whatif_defs.items():
        p_ext = list(pos_all)
        u_ext = []
        added = 0
        for i in unl_idx:
            key = frozenset((pair_meta[i][0], pair_meta[i][1]))
            if key in extra_pos_set:
                p_ext.append(pair_feats[i])
                added += 1
            else:
                u_ext.append(pair_feats[i])
        m_w = NaiveBayesKDEModel(True, True).fit(p_ext, u_ext)
        sc_w = {q_ids[i]: sum(m_w.score_components(q_feats[i])) for i in range(len(q_ids))}
        whatif_results[wname] = {
            "n_latent_pairs_promoted": added,
            "total_positive_pairs": len(p_ext),
            **summarize_dor15_ranking(sc_w),
        }

    # Also test adding PY (DEV-H08/H09, outside primary but in Broad) & TS (DEV-01/HAM-04) via Extended cohort
    ix = ctx["ix"]
    ext_train = [r for r in ctx["rows"] if r["kind"] == "Individual"] + [ix[k] for k in ("DOR-01", "DOR-03", "DOR-H13", "DOR-H14", "HAM-04")]
    idf_ext = compute_idf(ext_train)
    ext_pos_sets = {frozenset(p) for grp in EXTENDED_SERIES.values() for p in itertools.combinations(grp, 2)} | {
        frozenset(("DOR-08", "DOR-14")), frozenset(("DOR-10", "DOR-11"))
    }
    p_e, u_e = [], []
    for a, b in itertools.combinations(ext_train, 2):
        f = pair_raw_features(a, b, "town_geodesic", idf_ext, osrm, coarse_tool=False)
        (p_e if frozenset((a["id"], b["id"])) in ext_pos_sets else u_e).append(f)
    m_e = NaiveBayesKDEModel(True, True).fit(p_e, u_e)
    sc_e = {q_ids[i]: sum(m_e.score_components(q_feats[i])) for i in range(len(q_ids))}
    whatif_results["whatif_ST_WM_plus_TS_extended"] = {
        "n_latent_pairs_promoted": len(p_e) - 7,
        "total_positive_pairs": len(p_e),
        **summarize_dor15_ranking(sc_e),
    }

    return {
        "benchmark_labelled_prevalence": round(pi_labelled, 6),
        "elkan_noto_2008": {
            "oof_propensity_c_hat_mean": round(c_hat_mean, 4),
            "oof_propensity_c_hat_ci95_across_repeats": c_hat_ci,
            "implied_latent_prevalence_pi": round(implied_pi_en, 5),
            "implied_hidden_links_in_3396_unlabelled": round(max(0.0, implied_pi_en * len(pair_y_arr) - 7.0), 1),
            "dor15_calibrated": en_dor15,
            "caveat": "Because only 7 labelled pairs exist, Elkan-Noto propensity c-hat has high variance and depends on the SCAR (Selected Completely At Random) assumption, which is likely violated because police press-linked series are over-selected for high-profile/same-town cases.",
        },
        "zero_leakage_cv_comparison": cv_summary,
        "pu_decontaminated_bayes_by_pi": pu_bayes_by_pi,
        "nnpu_kiryo_2017_by_pi": nnpu_by_pi,
        "bagging_pu_mordelet_vert_2014": bagging_pu,
        "spy_positive_reliable_negative_pu": spy_pu,
        "targeted_latent_positive_whatifs": whatif_results,
    }


# ---------------------------------------------------------------------------
# MODULE 4: Prior-Robust Bayesian Value-of-Information (VoI / EVSI)
# ---------------------------------------------------------------------------
def run_module4_prior_robust_voi() -> dict[str, Any]:
    """
    Prior-Robust Bayesian Value-of-Information (VoI / EVSI) across the FULL Dirichlet prior simplex
    AND joint Prior x Likelihood-Matrix perturbations — zero fragile single-prior claims!

    Evaluates 7 Unobserved Police / Forensic Observables (U1-U7) on TWO decoupled decisions:
      - Problem A (Investigative Hypothesis Discrimination):
          H1 = Specific medal/watch foreknowledge
          H2 = Targeted high-value/absent residence + opportunistic medal discovery
          H3 = General opportunistic residential burglary + broad search
      - Problem B (Operational Asset-Recovery Channel Allocation):
          D1 = Local discard / anonymous return / Crimestoppers intermediary
          D2 = Held cold long-term by burglar/handler
          D3 = Domestic UK online/pawn/regional split fencing
          D4 = Specialist auction / international watch grey-market / parts channel
    """
    rng = np.random.default_rng(SEED + 2026)

    # Problem A Likelihoods: P(U_k = outcome | H_j) — rows = hypotheses [H1, H2, H3], cols = outcomes
    # Grounded transparently in forensic domain reasoning & stressed under +-25% Dirichlet likelihood noise!
    observables_meta = [
        {
            "id": "U1",
            "short": "U1: Entry/Tool Forensics",
            "label": "Entry & Angle-Grinder Tool Forensics (safe cut vs. entry lock cut vs. none)",
            "outcomes": ["safe_cut_grinder", "entry_security_grinder", "no_grinder_use_or_unconfirmed"],
            "L_hyp": np.array([
                [0.45, 0.25, 0.30],  # H1: may defeat safe or locks if known
                [0.55, 0.25, 0.20],  # H2: prepared safe/security attack crew
                [0.05, 0.15, 0.80],  # H3: opportunistic burglar rarely cuts heavy safe
            ]),
            "L_rec": np.array([
                [0.20, 0.35, 0.45],  # D1 local discard
                [0.35, 0.30, 0.35],  # D2 held cold
                [0.25, 0.35, 0.40],  # D3 UK split fence
                [0.50, 0.25, 0.25],  # D4 pro watch channel (safe-cutting OCG)
            ]),
        },
        {
            "id": "U2",
            "short": "U2: Room/Item Selectivity",
            "label": "Room Search & Non-Medal Valuables Selectivity (medals/watches only vs. broad sweep vs. chaotic)",
            "outcomes": ["selective_medals_watches_only", "broad_high_value_sweep", "chaotic_general_ransack"],
            "L_hyp": np.array([
                [0.72, 0.22, 0.06],  # H1: strong selectivity if other valuables untouched
                [0.10, 0.72, 0.18],  # H2: sweeps all portable high-value items
                [0.04, 0.26, 0.70],  # H3: broad/chaotic ransack including lower-value goods
            ]),
            "L_rec": np.array([
                [0.18, 0.42, 0.40],  # D1
                [0.35, 0.40, 0.25],  # D2
                [0.15, 0.45, 0.40],  # D3
                [0.22, 0.63, 0.15],  # D4
            ]),
        },
        {
            "id": "U3",
            "short": "U3: CCTV/ANPR Pre-Recon",
            "label": "CCTV / ANPR / Doorbell Approach (direct pre-recon vs. affluent-street drop vs. prowling)",
            "outcomes": ["direct_single_target_pre_recon", "affluent_street_vehicle_drop", "multi_house_prowling_foot"],
            "L_hyp": np.array([
                [0.75, 0.20, 0.05],  # H1: direct pre-selected arrival/surveillance
                [0.18, 0.67, 0.15],  # H2: targeted affluent street / vehicle crew
                [0.05, 0.20, 0.75],  # H3: multi-property prowling / opportunistic foot entry
            ]),
            "L_rec": np.array([
                [0.15, 0.35, 0.50],  # D1
                [0.30, 0.40, 0.30],  # D2
                [0.18, 0.42, 0.40],  # D3
                [0.28, 0.57, 0.15],  # D4
            ]),
        },
        {
            "id": "U4",
            "short": "U4: Serial/Hallmark Match",
            "label": "Watch/Medal Serial, CIIIR DSO Hallmark or Photo Match (confirmed vs. compatible vs. none)",
            "outcomes": ["confirmed_unique_serial_or_ciii_dso", "compatible_unverified_sighting", "no_asset_match"],
            "L_hyp": np.array([
                [0.18, 0.22, 0.60],  # H1: asset match barely distinguishes motive directly
                [0.22, 0.23, 0.55],  # H2
                [0.20, 0.20, 0.60],  # H3
            ]),
            "L_rec": np.array([
                [0.35, 0.20, 0.45],  # D1 discard/return (if surfaced via tip/hand-in)
                [0.03, 0.07, 0.90],  # D2 held cold -> very unlikely to surface!
                [0.52, 0.28, 0.20],  # D3 domestic UK fence/split -> high surface/match rate
                [0.65, 0.23, 0.12],  # D4 specialist auction/service hub -> very high serial intercept
            ]),
        },
        {
            "id": "U5",
            "short": "U5: Disposal Sighting",
            "label": "Disposal / Resurfacing Channel Sighting (discard tip vs. UK online/pawn vs. int'l watch hub vs. none)",
            "outcomes": ["local_discard_or_tip", "uk_online_pawn_split", "specialist_or_intl_watch_hub", "none_observed_30d"],
            "L_hyp": np.array([
                [0.12, 0.10, 0.18, 0.60],  # H1: more likely held cold / bespoke disposal
                [0.22, 0.18, 0.25, 0.35],  # H2: split disposal (watch to hub, medals dumped/held)
                [0.35, 0.28, 0.05, 0.32],  # H3: local panic discard or crude domestic fence
            ]),
            "L_rec": np.array([
                [0.72, 0.04, 0.02, 0.22],  # D1
                [0.03, 0.03, 0.04, 0.90],  # D2
                [0.05, 0.72, 0.08, 0.15],  # D3
                [0.04, 0.08, 0.73, 0.15],  # D4
            ]),
        },
        {
            "id": "U6",
            "short": "U6: DNA/Footwear Cross-Hit",
            "label": "Forensic DNA / Footwear / Toolmark Database Cross-Hit (travelling OCG vs. local burglar vs. none)",
            "outcomes": ["known_travelling_high_value_ocg", "known_local_volume_burglar", "no_database_hit"],
            "L_hyp": np.array([
                [0.10, 0.08, 0.82],  # H1: niche/insider or non-volume offender -> mostly no volume-crime DB hit
                [0.70, 0.10, 0.20],  # H2: known regional high-value burglary OCG
                [0.05, 0.65, 0.30],  # H3: local repeat volume burglar
            ]),
            "L_rec": np.array([
                [0.20, 0.55, 0.25],  # D1 local burglar often panics/dumps
                [0.30, 0.25, 0.45],  # D2
                [0.25, 0.50, 0.25],  # D3
                [0.72, 0.08, 0.20],  # D4 travelling OCG has established watch fencing pipeline
            ]),
        },
        {
            "id": "U7",
            "short": "U7: Cell-Site/ANPR Corridor",
            "label": "Mobile Cell-Site / ANPR Arterial Corridor Hit (out-of-area trunk transit vs. local BCP vs. none)",
            "outcomes": ["out_of_area_corridor_transit", "local_poole_bcp_footprint", "inconclusive_no_hit"],
            "L_hyp": np.array([
                [0.32, 0.43, 0.25],  # H1: either local or targeted traveller
                [0.68, 0.14, 0.18],  # H2: out-of-area trunk-corridor travelling crew
                [0.10, 0.70, 0.20],  # H3: local Poole/BCP footprint
            ]),
            "L_rec": np.array([
                [0.15, 0.65, 0.20],  # D1
                [0.35, 0.40, 0.25],  # D2
                [0.30, 0.45, 0.25],  # D3
                [0.70, 0.12, 0.18],  # D4
            ]),
        },
    ]

    # Utility matrices U[action, state] in [0, 1]
    # Problem A symmetric 0-1 + asymmetric operational-cost utility (misallocating to narrow H1 hunt when H2/H3 true is costlier)
    U_hyp_sym = np.eye(3)
    U_hyp_asym = np.array([
        [1.00, 0.15, 0.05],  # Action a1: narrow targeted/insider inquiry (high opportunity cost if wrong)
        [0.45, 1.00, 0.35],  # Action a2: regional high-value OCG / corridor inquiry (good partial spillover)
        [0.10, 0.35, 1.00],  # Action a3: local volume burglary policing
    ])
    U_rec_sym = np.eye(4)
    U_rec_asym = np.array([
        [1.00, 0.25, 0.15, 0.10],  # a_D1: local corridor discard / reward push
        [0.25, 1.00, 0.45, 0.50],  # a_D2: permanent registries / long-tail alert trap
        [0.15, 0.30, 1.00, 0.35],  # a_D3: UK online/pawn blitz
        [0.10, 0.35, 0.35, 1.00],  # a_D4: international watch hub / Swatch-Bremont alert
    ])

    def entropy_bits(p: np.ndarray) -> float:
        p = p[p > 1e-15]
        return float(-np.sum(p * np.log2(p)))

    def eval_single_obs(prior: np.ndarray, L: np.ndarray, U: np.ndarray) -> tuple[float, float, float]:
        """Compute (EIG_bits, EVSI, Decision_Switch_Rate) for likelihood matrix L (S x O) and prior (S,)."""
        joint = prior[:, None] * L  # (S, O)
        px = joint.sum(axis=0)      # (O,)
        h_prior = entropy_bits(prior)
        exp_u_prior = U @ prior
        best_a_prior = int(np.argmax(exp_u_prior))
        v_prior = float(exp_u_prior[best_a_prior])

        cond_h = 0.0
        exp_v_post = 0.0
        p_switch = 0.0
        for o in range(L.shape[1]):
            if px[o] <= 1e-15:
                continue
            post = joint[:, o] / px[o]
            cond_h += px[o] * entropy_bits(post)
            exp_u_post = U @ post
            best_a_post = int(np.argmax(exp_u_post))
            exp_v_post += px[o] * float(exp_u_post[best_a_post])
            if best_a_post != best_a_prior:
                p_switch += float(px[o])
        return max(0.0, h_prior - cond_h), max(0.0, exp_v_post - v_prior), p_switch

    def perturb_likelihood(L: np.ndarray, kappa: float = 25.0) -> np.ndarray:
        """Perturb each row of L via Dirichlet(kappa * row + 0.5) representing +-20-30% elicitation uncertainty."""
        out = np.empty_like(L)
        for s in range(L.shape[0]):
            out[s] = rng.dirichlet(kappa * L[s] + 0.5)
        return out

    n_draws = 1000
    priors_hyp_simplex = rng.dirichlet(np.ones(3), size=n_draws)
    priors_rec_simplex = rng.dirichlet(np.ones(4), size=n_draws)

    named_priors_hyp = {
        "Uniform (33/33/33)": np.array([1.0 / 3, 1.0 / 3, 1.0 / 3]),
        "Opportunistic-Leaning (10/35/55)": np.array([0.10, 0.35, 0.55]),
        "Targeted-Leaning (35/45/20)": np.array([0.35, 0.45, 0.20]),
    }
    named_priors_rec = {
        "Uniform (25/25/25/25)": np.array([0.25, 0.25, 0.25, 0.25]),
        "Discard-Heavy (40/25/20/15)": np.array([0.40, 0.25, 0.20, 0.15]),
        "Split-Watch-Heavy (15/25/25/35)": np.array([0.15, 0.25, 0.25, 0.35]),
    }

    # Evaluate across (1) 1,000 Prior-Simplex draws, (2) 1,000 Joint Prior x Likelihood-Perturbed draws
    n_obs = len(observables_meta)
    eig_hyp_s = np.zeros((n_draws, n_obs))
    evsi_hyp_sym_s = np.zeros((n_draws, n_obs))
    evsi_hyp_asym_s = np.zeros((n_draws, n_obs))
    sw_hyp_s = np.zeros((n_draws, n_obs))

    eig_hyp_joint = np.zeros((n_draws, n_obs))
    evsi_hyp_joint = np.zeros((n_draws, n_obs))

    eig_rec_s = np.zeros((n_draws, n_obs))
    evsi_rec_asym_s = np.zeros((n_draws, n_obs))
    sw_rec_s = np.zeros((n_draws, n_obs))
    eig_rec_joint = np.zeros((n_draws, n_obs))

    for d_i in range(n_draws):
        ph = priors_hyp_simplex[d_i]
        pr = priors_rec_simplex[d_i]
        for k, om in enumerate(observables_meta):
            eig, ev_sym, sw = eval_single_obs(ph, om["L_hyp"], U_hyp_sym)
            _, ev_asym, _ = eval_single_obs(ph, om["L_hyp"], U_hyp_asym)
            eig_hyp_s[d_i, k] = eig
            evsi_hyp_sym_s[d_i, k] = ev_sym
            evsi_hyp_asym_s[d_i, k] = ev_asym
            sw_hyp_s[d_i, k] = sw

            L_h_p = perturb_likelihood(om["L_hyp"], kappa=25.0)
            eig_j, ev_j, _ = eval_single_obs(ph, L_h_p, U_hyp_asym)
            eig_hyp_joint[d_i, k] = eig_j
            evsi_hyp_joint[d_i, k] = ev_j

            eig_r, ev_r, sw_r = eval_single_obs(pr, om["L_rec"], U_rec_asym)
            eig_rec_s[d_i, k] = eig_r
            evsi_rec_asym_s[d_i, k] = ev_r
            sw_rec_s[d_i, k] = sw_r

            L_r_p = perturb_likelihood(om["L_rec"], kappa=25.0)
            eig_rj, _, _ = eval_single_obs(pr, L_r_p, U_rec_asym)
            eig_rec_joint[d_i, k] = eig_rj

    def compute_rank_matrix(mat: np.ndarray) -> np.ndarray:
        # Rank 1 = highest value along axis=1
        order = np.argsort(-mat, axis=1)
        rks = np.empty_like(order, dtype=float)
        for i in range(mat.shape[0]):
            for rk, col in enumerate(order[i]):
                rks[i, col] = rk + 1.0
        return rks

    rk_hyp_s = compute_rank_matrix(eig_hyp_s)
    rk_hyp_joint = compute_rank_matrix(eig_hyp_joint)
    rk_rec_s = compute_rank_matrix(eig_rec_s)
    rk_rec_joint = compute_rank_matrix(eig_rec_joint)

    # Pairwise dominance matrices across 1,000 Joint Prior x Likelihood draws
    dom_hyp = [[round(float(np.mean(eig_hyp_joint[:, i] > eig_hyp_joint[:, j])), 3) for j in range(n_obs)] for i in range(n_obs)]
    dom_rec = [[round(float(np.mean(eig_rec_joint[:, i] > eig_rec_joint[:, j])), 3) for j in range(n_obs)] for i in range(n_obs)]

    # Joint 2-observable EIG on Uniform prior (synergy vs redundancy under conditional independence given H)
    pair_eig_hyp = []
    u_prior = np.array([1.0 / 3, 1.0 / 3, 1.0 / 3])
    for i, j in itertools.combinations(range(n_obs), 2):
        # Kronecker product per row for independent joint outcomes
        Li, Lj = observables_meta[i]["L_hyp"], observables_meta[j]["L_hyp"]
        L_ij = np.array([np.kron(Li[s], Lj[s]) for s in range(3)])
        eig_ij, evsi_ij, _ = eval_single_obs(u_prior, L_ij, U_hyp_asym)
        e_i, _, _ = eval_single_obs(u_prior, Li, U_hyp_asym)
        e_j, _, _ = eval_single_obs(u_prior, Lj, U_hyp_asym)
        pair_eig_hyp.append({
            "pair": f"{observables_meta[i]['id']} + {observables_meta[j]['id']}",
            "joint_eig_bits": round(eig_ij, 4),
            "sum_marginal_eig_bits": round(e_i + e_j, 4),
            "redundancy_bits": round((e_i + e_j) - eig_ij, 4),
            "joint_evsi_asym": round(evsi_ij, 4),
        })
    pair_eig_hyp.sort(key=lambda x: -x["joint_eig_bits"])

    obs_summaries = []
    for k, om in enumerate(observables_meta):
        named_h = {}
        for pname, pvec in named_priors_hyp.items():
            e_b, ev_a, sw_p = eval_single_obs(pvec, om["L_hyp"], U_hyp_asym)
            named_h[pname] = {"eig_bits": round(e_b, 4), "evsi_asym": round(ev_a, 4), "decision_switch_rate": round(sw_p, 4)}
        named_r = {}
        for pname, pvec in named_priors_rec.items():
            e_b, ev_a, sw_p = eval_single_obs(pvec, om["L_rec"], U_rec_asym)
            named_r[pname] = {"eig_bits": round(e_b, 4), "evsi_asym": round(ev_a, 4), "decision_switch_rate": round(sw_p, 4)}

        obs_summaries.append({
            "id": om["id"],
            "short": om["short"],
            "label": om["label"],
            "problem_A_motive_inquiry": {
                "eig_bits_simplex_mean": round(float(eig_hyp_s[:, k].mean()), 4),
                "eig_bits_simplex_median": round(float(np.median(eig_hyp_s[:, k])), 4),
                "eig_bits_simplex_p05_p95": [round(float(np.percentile(eig_hyp_s[:, k], 5)), 4), round(float(np.percentile(eig_hyp_s[:, k], 95)), 4)],
                "eig_bits_joint_pert_p05_p95": [round(float(np.percentile(eig_hyp_joint[:, k], 5)), 4), round(float(np.percentile(eig_hyp_joint[:, k], 95)), 4)],
                "evsi_sym_simplex_mean": round(float(evsi_hyp_sym_s[:, k].mean()), 4),
                "evsi_asym_simplex_mean": round(float(evsi_hyp_asym_s[:, k].mean()), 4),
                "evsi_asym_simplex_p05_p95": [round(float(np.percentile(evsi_hyp_asym_s[:, k], 5)), 4), round(float(np.percentile(evsi_hyp_asym_s[:, k], 95)), 4)],
                "decision_switch_rate_mean": round(float(sw_hyp_s[:, k].mean()), 4),
                "mean_rank_simplex": round(float(rk_hyp_s[:, k].mean()), 2),
                "p95_worst_rank_simplex": float(np.percentile(rk_hyp_s[:, k], 95)),
                "pct_top3_simplex": round(100.0 * float(np.mean(rk_hyp_s[:, k] <= 3.0)), 1),
                "pct_top3_joint_pert": round(100.0 * float(np.mean(rk_hyp_joint[:, k] <= 3.0)), 1),
                "named_priors": named_h,
            },
            "problem_B_recovery_allocation": {
                "eig_bits_simplex_mean": round(float(eig_rec_s[:, k].mean()), 4),
                "eig_bits_simplex_p05_p95": [round(float(np.percentile(eig_rec_s[:, k], 5)), 4), round(float(np.percentile(eig_rec_s[:, k], 95)), 4)],
                "eig_bits_joint_pert_p05_p95": [round(float(np.percentile(eig_rec_joint[:, k], 5)), 4), round(float(np.percentile(eig_rec_joint[:, k], 95)), 4)],
                "evsi_asym_simplex_mean": round(float(evsi_rec_asym_s[:, k].mean()), 4),
                "evsi_asym_simplex_p05_p95": [round(float(np.percentile(evsi_rec_asym_s[:, k], 5)), 4), round(float(np.percentile(evsi_rec_asym_s[:, k], 95)), 4)],
                "decision_switch_rate_mean": round(float(sw_rec_s[:, k].mean()), 4),
                "mean_rank_simplex": round(float(rk_rec_s[:, k].mean()), 2),
                "pct_top3_simplex": round(100.0 * float(np.mean(rk_rec_s[:, k] <= 3.0)), 1),
                "pct_top3_joint_pert": round(100.0 * float(np.mean(rk_rec_joint[:, k] <= 3.0)), 1),
                "named_priors": named_r,
            },
        })

    minimax_hyp_order = [o["id"] for o in sorted(obs_summaries, key=lambda x: (x["problem_A_motive_inquiry"]["p95_worst_rank_simplex"], x["problem_A_motive_inquiry"]["mean_rank_simplex"]))]
    minimax_rec_order = [o["id"] for o in sorted(obs_summaries, key=lambda x: x["problem_B_recovery_allocation"]["mean_rank_simplex"])]

    return {
        "methodology_note": (
            "Zero single-prior point probabilities claimed. Expected Information Gain (bits), EVSI, and "
            "Decision-Switch Rates are integrated over 1,000 uniform Dirichlet simplex prior draws AND "
            "1,000 joint Prior x Likelihood-Matrix perturbation draws (Dirichlet kappa=25, ~+-25% noise) "
            "across TWO decoupled investigative decisions: (A) Offender Motive / Inquiry Allocation and "
            "(B) Operational Asset-Recovery Channel Allocation."
        ),
        "n_simplex_draws": n_draws,
        "minimax_ranking_problem_A_motive": minimax_hyp_order,
        "minimax_ranking_problem_B_recovery": minimax_rec_order,
        "observables": obs_summaries,
        "pairwise_dominance_problem_A_joint": dom_hyp,
        "pairwise_dominance_problem_B_joint": dom_rec,
        "top8_two_observable_pairs_problem_A": pair_eig_hyp[:8],
        "_internal": {
            "eig_hyp_s": eig_hyp_s,
            "eig_hyp_joint": eig_hyp_joint,
            "evsi_hyp_asym_s": evsi_hyp_asym_s,
            "eig_rec_s": eig_rec_s,
            "evsi_rec_asym_s": evsi_rec_asym_s,
            "dom_hyp": np.array(dom_hyp),
            "dom_rec": np.array(dom_rec),
            "obs_shorts": [o["short"] for o in observables_meta],
            "obs_ids": [o["id"] for o in observables_meta],
        },
    }


# ---------------------------------------------------------------------------
# FIGURES (300 DPI Publication-Grade Visualizations)
# ---------------------------------------------------------------------------
def make_fig1_specification_curve(mod1: dict[str, Any]) -> None:
    """
    fig_specification_curve_linkage.png:
      (A) Simonsohn-style Specification Curve across all 120 distinct specs (96 evidence bundles)
      (B) Aligned Specification Indicator Matrix (Model x Holdout x Location x Coding)
      (C) Exact 5-Feature Rank-Improvement Shapley Decomposition (32 coalitions)
    """
    specs = list(mod1["all_specifications"])
    # Sort specs primarily by DOR-14 rank (to show the dramatic BH holdout cliff cleanly!), then by DOR-10/11 rank, then model
    specs.sort(key=lambda s: (s["focal_bundle_ranks"]["DOR-14"], s["focal_bundle_ranks"]["DOR-10"], s["model_family"], s["location_proxy"]))
    n_s = len(specs)
    xs = np.arange(n_s)

    fig = plt.figure(figsize=(16.8, 10.6))
    gs = GridSpec(2, 2, figure=fig, width_ratios=[1.55, 1.0], height_ratios=[1.25, 1.0], hspace=0.14, wspace=0.26)

    # Panel A: Top Specification Curve (Bundle Ranks, inverted y-axis so #1 is at top!)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.axhspan(0.5, 5.5, color="#E8F5E9", alpha=0.65, zorder=0, label="Top-5 Triage Band")
    ax_a.axhline(5.5, color=PALETTE["green"], linestyle="--", linewidth=0.9, alpha=0.8)

    plot_series = [
        ("DOR-10", "West Moors (DOR-10/11 bundle)", PALETTE["navy"], "-", 2.3, "o", 18),
        ("DOR-14", "Stalbridge Nov (DOR-14)", PALETTE["crimson"], "-", 2.1, "s", 16),
        ("DOR-06", "Canford Heath E (DOR-06)", PALETTE["teal"], "-", 1.4, "^", 11),
        ("DOR-07", "Penn Hill (DOR-07)", PALETTE["gold"], "-", 1.4, "D", 11),
        ("DOR-08", "Stalbridge Aug (DOR-08)", PALETTE["purple"], ":", 1.3, None, 0),
        ("DOR-H11", "Winterborne Houghton (DOR-H11)", PALETTE["gray"], "--", 1.2, None, 0),
    ]
    for bk, lbl, col, ls, lw, mk, msz in plot_series:
        ys = [min(25.0, s["focal_bundle_ranks"][bk]) for s in specs]
        ax_a.plot(xs, ys, color=col, linestyle=ls, linewidth=lw, alpha=0.9, label=lbl, zorder=4 if bk in ("DOR-10", "DOR-14") else 3)
        if mk:
            ax_a.scatter(xs[::3], ys[::3], color=col, marker=mk, s=msz, alpha=0.85, zorder=5)

    # Highlight summary callout box
    s_all = mod1["overall_focal_bundle_summary"]
    wm = s_all["DOR-10"]
    st = s_all["DOR-14"]
    callout = (
        f"120-Spec Bundle Stability:\n"
        f"• West Moors (DOR-10/11): Top-5 in {wm['count_top5']}/120 ({wm['pct_top5']:.0f}%), med #{wm['rank_median']:.1f}\n"
        f"• Stalbridge Nov (DOR-14): Top-5 in {st['count_top5']}/120 ({st['pct_top5']:.0f}%), med #{st['rank_median']:.1f}\n"
        f"• DOR-H11 (SAS watch): med #{s_all['DOR-H11']['rank_median']:.0f} (clipped at #25)"
    )
    ax_a.text(
        0.015, 0.04, callout, transform=ax_a.transAxes, va="bottom", ha="left", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#BBBBBB", alpha=0.96),
    )

    ax_a.set_ylim(25.8, 0.3)
    ax_a.set_yticks([1, 3, 5, 10, 15, 20, 25])
    ax_a.set_yticklabels(["#1", "#3", "#5", "#10", "#15", "#20", "≥#25"])
    ax_a.set_xlim(-1.5, n_s + 0.5)
    ax_a.set_ylabel("Deduplicated Bundle Rank (96 Bundles; #1 = Top)")
    ax_a.set_title("A. Simonsohn Specification Curve Across 120 Model Specifications (Sorted by DOR-14 Rank)", pad=44)
    ax_a.legend(loc="lower center", bbox_to_anchor=(0.5, 1.008), ncol=4, frameon=True, framealpha=0.95, fontsize=6.9, columnspacing=0.9, handlelength=1.4)
    ax_a.set_xticklabels([])
    ax_a.grid(True, axis="y", alpha=0.25)

    # Panel B: Specification Indicator Matrix
    ax_b = fig.add_subplot(gs[1, 0])
    rows_ind = [
        ("Model: NB-KDE LLR", lambda s: s["model_family"] == "nb_kde_llr", PALETTE["navy"]),
        ("Model: Reich–Porter Bayes", lambda s: s["model_family"] == "reich_porter_bayes", PALETTE["teal"]),
        ("Model: L2 Logistic", lambda s: s["model_family"] == "l2_logistic_llr", PALETTE["purple"]),
        ("Model: Space+Time Only", lambda s: s["model_family"] == "space_time_only", PALETTE["gray"]),
        ("Holdout: All 3 Series", lambda s: s["series_holdout"] == "none", "#2E7D32"),
        ("Holdout: Drop BH (Cross-Town)", lambda s: s["series_holdout"] == "BH", PALETTE["crimson"]),
        ("Holdout: Drop PL or FA", lambda s: s["series_holdout"] in ("PL", "FA"), PALETTE["coral"]),
        ("Location: WGS84 Geodesic", lambda s: s["location_proxy"] == "town_geodesic", PALETTE["slate"]),
        ("Location: OSRM Road km", lambda s: s["location_proxy"] == "osrm_driving_km", PALETTE["gold"]),
        ("Location: 10 km Grid", lambda s: s["location_proxy"] == "grid_10km", "#95A5A6"),
        ("Coding: Property Ablated", lambda s: s["coding_mode"] == "property_ablated", "#8E44AD"),
        ("Coding: Exact Grinder", lambda s: s["coding_mode"] == "exact_grinder", "#D35400"),
    ]
    for r_idx, (rlbl, pred, col) in enumerate(rows_ind):
        hits_x = [i for i, s in enumerate(specs) if pred(s)]
        ax_b.scatter(hits_x, [r_idx] * len(hits_x), color=col, marker="|", s=48, linewidths=1.7)
        if r_idx in (3, 6, 9):
            ax_b.axhline(r_idx + 0.5, color="#CCCCCC", linewidth=0.7)
    ax_b.set_yticks(np.arange(len(rows_ind)))
    ax_b.set_yticklabels([r[0] for r in rows_ind], fontsize=7.8)
    ax_b.set_ylim(len(rows_ind) - 0.3, -0.7)
    ax_b.set_xlim(-1.5, n_s + 0.5)
    ax_b.set_xlabel("Specification Index (1 to 120, aligned with Panel A)")
    ax_b.set_title("B. Specification Indicator Matrix (Notice Red Drop-BH Band Driving Stalbridge Rank Drop)", fontsize=9.8)
    ax_b.grid(True, axis="x", alpha=0.18)

    # Panel C (Right Column spanning both rows): Exact 5-Feature Rank-Improvement Shapley Values
    ax_c = fig.add_subplot(gs[:, 1])
    sh_nb = mod1["exact_shapley_attribution"]["nb_kde_llr"]["focal_bundles"]
    sh_rp = mod1["exact_shapley_attribution"]["reich_porter_bayes"]["focal_bundles"]
    fnames = ["Time", "Space", "Premises", "Method", "Property"]
    fcols = [PALETTE["crimson"], PALETTE["navy"], PALETTE["teal"], PALETTE["gold"], PALETTE["purple"]]

    bkeys_plot = [bk for bk, _ in FOCAL_BUNDLES][::-1]
    blbls_plot = [lbl for _, lbl in FOCAL_BUNDLES][::-1]
    y_pos = np.arange(len(bkeys_plot))
    bar_h = 0.34

    for m_idx, (sh_dict, y_off, alpha_v, edge_c, m_tag) in enumerate([
        (sh_nb, +bar_h / 2.0, 0.92, "white", "NB-KDE"),
        (sh_rp, -bar_h / 2.0, 0.62, "#333333", "Reich–Porter"),
    ]):
        for bi, bk in enumerate(bkeys_plot):
            vals = [sh_dict[bk]["rank_shapley_improvement"][fn] for fn in fnames]
            pos_left = 0.0
            neg_left = 0.0
            for fi, (fn, v, fc) in enumerate(zip(fnames, vals, fcols)):
                lbl_leg = fn if (m_idx == 0 and bi == 0) else ""
                if v >= 0:
                    ax_c.barh(bi + y_off, v, left=pos_left, height=bar_h * 0.9, color=fc, alpha=alpha_v, edgecolor=edge_c, linewidth=0.5, label=lbl_leg)
                    pos_left += v
                else:
                    ax_c.barh(bi + y_off, v, left=neg_left + v, height=bar_h * 0.9, color=fc, alpha=alpha_v, edgecolor=edge_c, linewidth=0.5, label=lbl_leg)
                    neg_left += v
            rk_full = sh_dict[bk]["full_rank"]
            ax_c.text(pos_left + 0.9, bi + y_off, f"{m_tag}: #{rk_full:.0f}", va="center", fontsize=7.2, color="#222222", fontweight="bold" if m_idx == 0 else "normal")

    ax_c.axvline(0.0, color="#222222", linewidth=1.0)
    ax_c.set_yticks(y_pos)
    ax_c.set_yticklabels(blbls_plot, fontsize=8.3)
    ax_c.set_xlim(-40, 78)
    ax_c.set_xlabel("Exact Shapley Rank Improvement (+ = Pulls Up Toward #1; 32 Coalitions)")
    ax_c.set_title("C. Exact 5-Feature Rank-Shapley Attribution\n(Top bar: NB-KDE | Bottom bar: Reich–Porter Bayes)", fontsize=9.8, pad=28)
    ax_c.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=5, frameon=True, framealpha=0.95, fontsize=7.2, handlelength=1.2, columnspacing=0.8)
    ax_c.grid(True, axis="x", alpha=0.25)

    fig.suptitle(
        "Specification Curve Analysis (120 Configs) & Exact Shapley Feature Attribution for DOR-15 Shortlist",
        fontsize=12.6,
        fontweight="bold",
        y=1.015,
    )
    fig.text(
        0.5,
        0.004,
        "Shortlist ranks across 96 evidence bundles (West Moors DOR-10/11 deduplicated) measure exploratory recency/proximity sensitivity ONLY — NOT linkage probability. "
        "Reich–Porter CRP MCMC confirms P(DOR-15 unlinked singleton) dominates across all realistic priors.",
        ha="center",
        fontsize=7.9,
        color="#444444",
        style="italic",
    )
    plt.savefig(FIG_DIR / "fig_specification_curve_linkage.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2_prospective_and_pu(mod2: dict[str, Any], mod3: dict[str, Any]) -> None:
    """
    fig_prospective_validation_pu.png:
      (A) Independent Prospective Validation (or zero-leakage PU CV when independent series pending): Hits@5 / Hits@10 / MRR / PR-AUC
      (B) Per-Series Prospective Rank Audit (or Zero-Leakage PU CV <=90d comparison)
      (C) Positive-Unlabelled (PU) Learning Calibration & Zero-Leakage AUC/PR-AUC across hidden prevalence pi
      (D) DOR-15 Shortlist Rank Stability (Spearman rho, Kendall tau & focal ranks across PU pi + What-Ifs)
    """
    fig = plt.figure(figsize=(16.4, 10.4))
    gs = GridSpec(2, 2, figure=fig, hspace=0.40, wspace=0.32)

    # Panel A & B: Independent Prospective Validation if available, else Zero-Leakage PU CV
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])

    if mod2.get("available"):
        ev_core = mod2["tier2_external_convicted_generalization"]["five_county_core_native_n11_all_prior"]
        ev_19 = mod2["tier2_external_convicted_generalization"]["all_19_series_moat_controlled"]
        ev_t1 = mod2["tier1_strict_prospective_astra_4_1"]["all_6_prospective_pairs_moat_fixed"]
        n_core = ev_core["n_queries"]
        scorers = ["NB-KDE LLR", "Reich-Porter Bayes", "L2 Logistic LLR", "Space + Time Only", "Nearest-by-Time", "Nearest-by-Distance"]
        short_s = ["NB-KDE\nLLR", "Reich–Porter\nBayes", "L2 Logistic\nLLR", "Space+Time\nOnly", "Nearest\nTime", "Nearest\nDistance"]
        x = np.arange(len(scorers))
        w = 0.25
        h5 = [ev_core["metrics"][s]["hits_at_5"] for s in scorers]
        h5_lo = [max(0.0, h5[i] - ev_core["metrics"][s]["hits_at_5_ci95"][0]) for i, s in enumerate(scorers)]
        h5_hi = [max(0.0, ev_core["metrics"][s]["hits_at_5_ci95"][1] - h5[i]) for i, s in enumerate(scorers)]
        mrr = [ev_core["metrics"][s]["mrr"] for s in scorers]
        mrr_lo = [max(0.0, mrr[i] - ev_core["metrics"][s]["mrr_ci95"][0]) for i, s in enumerate(scorers)]
        mrr_hi = [max(0.0, ev_core["metrics"][s]["mrr_ci95"][1] - mrr[i]) for i, s in enumerate(scorers)]
        mrr19 = [ev_19["metrics"][s]["mrr"] for s in scorers]

        ax_a.bar(x - w, h5, width=w, yerr=[h5_lo, h5_hi], capsize=2.5, color=PALETTE["navy"], alpha=0.9, label=f"Hits@5 ({n_core} Native 5-Cty Core, 95% CI)")
        ax_a.bar(x, mrr, width=w, yerr=[mrr_lo, mrr_hi], capsize=2.5, color=PALETTE["crimson"], alpha=0.88, label=f"MRR ({n_core} Native 5-Cty Core, 95% CI)")
        ax_a.bar(x + w, mrr19, width=w, color=PALETTE["teal"], alpha=0.82, label="MRR (All 19 UK Series, Moat-Controlled)")
        for i in range(len(scorers)):
            ax_a.text(x[i] - w - 0.03, min(1.13, h5[i] + h5_hi[i] + 0.015), f"{h5[i]:.2f}", ha="center", va="bottom", fontsize=6.2, fontweight="bold")
            ax_a.text(x[i] + 0.02, min(1.13, mrr[i] + mrr_hi[i] + 0.018), f"{mrr[i]:.2f}", ha="center", va="bottom", fontsize=6.1, color=PALETTE["crimson"])
            ax_a.text(x[i] + w + 0.02, mrr19[i] + 0.015, f"{mrr19[i]:.2f}", ha="center", va="bottom", fontsize=6.1, color="#005B5B")
        ax_a.set_xticks(x)
        ax_a.set_xticklabels(short_s, fontsize=7.8)
        ax_a.set_ylim(0.0, 1.32)
        ax_a.set_ylabel("Out-of-Sample Retrieval Score (0–1)")
        ax_a.set_title("A. External Convicted-Series Validation (Zero Overlap; Only 2/19 Truly Prospective)")
        ax_a.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.1)
        ax_a.grid(True, axis="y", alpha=0.25)

        # Panel B: Series-by-Series Rank Audit (11 Native Five-County Core + IND-S02 Prospective Moat-Fixed!)
        qs = list(ev_core["queries"]) + [q for q in ev_t1["queries"] if q["series_id"] == "IND-S02"][:1]
        qs.sort(key=lambda q: (q["scorers"]["NB-KDE LLR"]["best_true_rank"], q["min_true_distance_km"]))
        y_q = np.arange(len(qs))
        for sname, col, mk, off in [
            ("NB-KDE LLR", PALETTE["crimson"], "o", +0.18),
            ("Reich-Porter Bayes", PALETTE["navy"], "s", +0.06),
            ("Nearest-by-Distance", PALETTE["teal"], "^", -0.06),
            ("Nearest-by-Time", PALETTE["gold"], "D", -0.18),
        ]:
            rks_q = [min(35.0, q["scorers"][sname]["best_true_rank"]) for q in qs]
            ax_b.scatter(rks_q, y_q + off, color=col, marker=mk, s=42, alpha=0.9, label=sname)
        ax_b.axvline(5.5, color=PALETTE["green"], linestyle="--", linewidth=1.0, label="Top-5 Band")
        ax_b.axvline(10.5, color="#888888", linestyle=":", linewidth=0.9)
        ax_b.set_yticks(y_q)
        lbls_b = []
        for q in qs:
            tag = " ★PROSP" if q["series_id"] in ("IND-S01", "IND-S02") else ""
            lbls_b.append(f"{q['series_id']}{tag} ({q['min_true_distance_km']:.0f}km, {q['min_true_gap_days']:.0f}d)")
        ax_b.set_yticklabels(lbls_b, fontsize=7.5)
        ax_b.set_xlim(0.2, 36.5)
        ax_b.set_xlabel("External Rank of True Linked Earlier Incident (Lower = Better; Capped at 35)")
        ax_b.set_title("B. Series-by-Series External Rank Audit (11 Native 5-Cty Core + IND-S02 ★Prosp)")
        ax_b.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.1)
        ax_b.grid(True, axis="x", alpha=0.25)
    else:
        # Fallback diagnostic if run before independent_linked_series.json lands
        cv = mod3["zero_leakage_cv_comparison"]
        pi_lbls = ["0.002", "0.005", "0.010", "0.020", "0.050"]
        x = np.arange(len(pi_lbls))
        ax_a.plot(x, [cv[f"nnPU_pi_{p}"]["le_90d"]["auc_mean"] for p in pi_lbls], marker="o", color=PALETTE["crimson"], label="nnPU (≤90d AUC)")
        ax_a.plot(x, [cv[f"PUBayes_pi_{p}"]["le_90d"]["auc_mean"] for p in pi_lbls], marker="s", color=PALETTE["navy"], label="PU-Bayes (≤90d AUC)")
        ax_a.axhline(cv["NB_KDE_Baseline"]["le_90d"]["auc_mean"], color=PALETTE["teal"], linestyle="--", label="Baseline NB-KDE")
        ax_a.set_xticks(x); ax_a.set_xticklabels(pi_lbls)
        ax_a.set_ylim(0.70, 0.95)
        ax_a.set_xlabel("Assumed Hidden-Link Prevalence π")
        ax_a.set_ylabel("Zero-Leakage ≤90d AUC")
        ax_a.set_title("A. Pending independent_linked_series.json (Showing PU ≤90d CV)")
        ax_a.legend(fontsize=7.8); ax_a.grid(True, alpha=0.25)
        ax_b.text(0.5, 0.5, "Missing data/deep_analysis/independent_linked_series.json\nfor prospective validation", ha="center", va="center", fontsize=9.5, color="#555555")
        ax_b.axis("off")

    # Panel C: PU Learning Calibration & Zero-Leakage AUC/PR-AUC vs hidden link prevalence pi
    ax_c = fig.add_subplot(gs[1, 0])
    pis = [0.002, 0.005, 0.010, 0.020, 0.050]
    pi_strs = [f"{p:.3f}" for p in pis]
    cv = mod3["zero_leakage_cv_comparison"]

    ax_c2 = ax_c.twinx()
    l1 = ax_c.plot(pis, [cv[f"PUBayes_pi_{p}"]["le_90d"]["auc_mean"] for p in pi_strs], "-o", color=PALETTE["navy"], lw=2.0, label="PU-Decont. Bayes AUC (≤90d)")
    l2 = ax_c.plot(pis, [cv[f"nnPU_pi_{p}"]["le_90d"]["auc_mean"] for p in pi_strs], "-s", color=PALETTE["crimson"], lw=2.0, label="nnPU (Kiryo '17) AUC (≤90d)")
    l3 = ax_c.axhline(cv["NB_KDE_Baseline"]["le_90d"]["auc_mean"], color=PALETTE["navy"], ls=":", lw=1.2, alpha=0.7, label="Standard NB-KDE Baseline")
    shifts = [mod3["pu_decontaminated_bayes_by_pi"][p]["mean_llr_shift_top10"] for p in pi_strs]
    l4 = ax_c2.plot(pis, shifts, "--^", color=PALETTE["gold"], lw=1.9, label="Mean Top-10 ΔLLR Calibration Shift (Right)")

    ax_c.set_xscale("log")
    ax_c.set_xticks(pis)
    ax_c.set_xticklabels([f"{p*100:.1f}%" for p in pis])
    ax_c.set_ylim(0.72, 0.96)
    ax_c.set_xlabel("Assumed True Link Prevalence π (Log Scale; Labelled π_L = 0.21%)")
    ax_c.set_ylabel("Zero-Leakage ≤90-Day ROC-AUC", color=PALETTE["navy"])
    ax_c2.set_ylabel("PU-Decontaminated Top-10 ΔLLR Shift", color="#9A7000")
    ax_c.set_title("C. PU Learning Calibration & Zero-Leakage Performance Across Hidden Prevalence π")
    lines = l1 + l2 + [l3] + l4
    ax_c.legend(lines, [l.get_label() for l in lines], loc="upper left", frameon=True, framealpha=0.95, fontsize=7.2)
    ax_c.grid(True, alpha=0.25)

    # Panel D: DOR-15 Shortlist Rank Stability across PU methods & Latent-Positive What-Ifs
    ax_d = fig.add_subplot(gs[1, 1])
    pu_rows = [
        ("Elkan–Noto (2008)", mod3["elkan_noto_2008"]["dor15_calibrated"]),
        ("PU-Bayes π=1%", mod3["pu_decontaminated_bayes_by_pi"]["0.010"]),
        ("PU-Bayes π=5%", mod3["pu_decontaminated_bayes_by_pi"]["0.050"]),
        ("nnPU π=1%", mod3["nnpu_kiryo_2017_by_pi"]["0.010"]),
        ("nnPU π=5%", mod3["nnpu_kiryo_2017_by_pi"]["0.050"]),
        ("Bagging PU (B=200)", mod3["bagging_pu_mordelet_vert_2014"]),
        ("Spy-Positive PU", mod3["spy_positive_reliable_negative_pu"]),
        ("What-If: +ST Link", mod3["targeted_latent_positive_whatifs"]["whatif_ST_only"]),
        ("What-If: +WM Link", mod3["targeted_latent_positive_whatifs"]["whatif_WM_pair_only"]),
        ("What-If: +ST+WM+TS", mod3["targeted_latent_positive_whatifs"]["whatif_ST_WM_plus_TS_extended"]),
    ]
    y_d = np.arange(len(pu_rows))[::-1]
    rhos = [r[1]["spearman_rho_vs_base"] for r in pu_rows]
    taus = [r[1]["kendall_tau_vs_base"] for r in pu_rows]
    ax_d.barh(y_d + 0.17, rhos, height=0.33, color=PALETTE["navy"], alpha=0.88, label="Spearman ρ vs Baseline")
    ax_d.barh(y_d - 0.17, taus, height=0.33, color=PALETTE["teal"], alpha=0.82, label="Kendall τ vs Baseline")
    for idx, (lbl, d) in enumerate(pu_rows):
        yv = y_d[idx]
        wm_r = d["focal_bundle_ranks"]["DOR-10"]
        st_r = d["focal_bundle_ranks"]["DOR-14"]
        ov5 = d["top5_bundle_overlap_of_5"]
        ax_d.text(max(rhos[idx], taus[idx]) + 0.015, yv, f"Top5:{ov5}/5 | WM:#{wm_r:.0f} ST:#{st_r:.0f}", va="center", fontsize=7.0, color="#222222")
    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels([r[0] for r in pu_rows], fontsize=7.8)
    ax_d.set_xlim(0.0, 1.48)
    ax_d.axvline(1.0, color="#999999", ls=":", lw=0.8)
    ax_d.set_xlabel("Rank Correlation with Baseline DOR-15 Shortlist (99 Records)")
    ax_d.set_title("D. PU & Latent-Positive What-If Rank Stability on DOR-15")
    ax_d.legend(loc="lower right", frameon=True, fontsize=7.4)
    ax_d.grid(True, axis="x", alpha=0.25)

    fig.suptitle(
        "Independent Prospective Historical Validation & Positive-Unlabelled (PU) Contamination Analysis",
        fontsize=12.6,
        fontweight="bold",
        y=0.992,
    )
    fig.text(
        0.5,
        0.004,
        "Prospective tests strictly exclude post-conviction facts & score each independent UK series once at decision date. "
        "PU models formally adjust for hidden unlabelled links across π ∈ [0.2%, 5.0%] and targeted ST/WM/TS contamination scenarios.",
        ha="center",
        fontsize=7.9,
        color="#444444",
        style="italic",
    )
    plt.savefig(FIG_DIR / "fig_prospective_validation_pu.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3_prior_robust_voi(mod4: dict[str, Any]) -> None:
    """
    fig_prior_robust_voi_evsi.png:
      (A) Prior-Robust Expected Information Gain (bits) distributions across 1,000 simplex draws + Joint Perturbation intervals (Problem A: Motive Inquiry)
      (B) Decoupled Operational EVSI Comparison: Problem A (Motive Inquiry) vs Problem B (Asset Recovery Allocation)
      (C) Pairwise Dominance Matrix P(EIG(Ua) > EIG(Ub)) under Joint Prior x Likelihood Perturbations (Problems A & B)
    """
    internal = mod4["_internal"]
    eig_h = internal["eig_hyp_s"]
    eig_hj = internal["eig_hyp_joint"]
    evsi_h = internal["evsi_hyp_asym_s"]
    evsi_r = internal["evsi_rec_asym_s"]
    dom_h = internal["dom_hyp"]
    dom_r = internal["dom_rec"]
    shorts = internal["obs_shorts"]
    ids = internal["obs_ids"]

    # Sort observables by mean Problem-A EIG (highest at top)
    order_a = np.argsort(-eig_h.mean(axis=0))

    fig = plt.figure(figsize=(17.2, 10.6))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.12, 1.0], hspace=0.40, wspace=0.48)

    # Panel A: Violin + 5-95% simplex & joint-perturbation intervals for Problem A EIG (bits)
    ax_a = fig.add_subplot(gs[0, 0])
    y_a = np.arange(len(order_a))[::-1]
    vp = ax_a.violinplot([eig_h[:, k] for k in order_a], positions=y_a, vert=False, widths=0.62, showmeans=False, showmedians=True, showextrema=False)
    for body in vp["bodies"]:
        body.set_facecolor(PALETTE["navy"])
        body.set_alpha(0.32)
        body.set_edgecolor(PALETTE["navy"])
    vp["cmedians"].set_color(PALETTE["navy"])
    vp["cmedians"].set_linewidth(2.0)

    # Overlay joint Prior x Likelihood 5-95% error bars + Named Priors
    obs_by_id = {o["id"]: o for o in mod4["observables"]}
    named_styles = [
        ("Uniform (33/33/33)", PALETTE["crimson"], "o"),
        ("Opportunistic-Leaning (10/35/55)", PALETTE["teal"], "^"),
        ("Targeted-Leaning (35/45/20)", PALETTE["gold"], "D"),
    ]
    for pos_i, k in enumerate(order_a):
        yv = y_a[pos_i]
        lo_j, hi_j = np.percentile(eig_hj[:, k], [5, 95])
        ax_a.plot([lo_j, hi_j], [yv - 0.27, yv - 0.27], color=PALETTE["coral"], lw=2.2, solid_capstyle="round",
                  label="Joint Prior×Likelihood 5–95% CI" if pos_i == 0 else "")
        om = obs_by_id[ids[k]]
        for pname, pcol, pmk in named_styles:
            val = om["problem_A_motive_inquiry"]["named_priors"][pname]["eig_bits"]
            ax_a.scatter([val], [yv], color=pcol, marker=pmk, s=34, zorder=5, edgecolor="white", linewidth=0.4,
                         label=pname if pos_i == 0 else "")

    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels([shorts[k] for k in order_a], fontsize=8.2)
    ax_a.set_xlabel("Expected Information Gain I(H; U_k) in Bits (1,000 Dirichlet Simplex Draws)")
    ax_a.set_title("A. Problem A (Offender Motive / Line-of-Inquiry): Prior-Robust Info Gain")
    ax_a.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.0)
    ax_a.grid(True, axis="x", alpha=0.25)

    # Panel B: Decoupled EVSI Comparison (Problem A Motive vs Problem B Asset Recovery!)
    ax_b = fig.add_subplot(gs[0, 1])
    y_b = np.arange(len(order_a))[::-1]
    mh = [float(evsi_h[:, k].mean()) for k in order_a]
    mh_lo = [max(0.0, mh[i] - float(np.percentile(evsi_h[:, k], 10))) for i, k in enumerate(order_a)]
    mh_hi = [max(0.0, float(np.percentile(evsi_h[:, k], 90)) - mh[i]) for i, k in enumerate(order_a)]

    mr = [float(evsi_r[:, k].mean()) for k in order_a]
    mr_lo = [max(0.0, mr[i] - float(np.percentile(evsi_r[:, k], 10))) for i, k in enumerate(order_a)]
    mr_hi = [max(0.0, float(np.percentile(evsi_r[:, k], 90)) - mr[i]) for i, k in enumerate(order_a)]

    ax_b.barh(y_b + 0.18, mh, height=0.34, xerr=[mh_lo, mh_hi], capsize=2.5, color=PALETTE["navy"], alpha=0.9, label="Problem A: Motive / Inquiry EVSI (10–90% Simplex)")
    ax_b.barh(y_b - 0.18, mr, height=0.34, xerr=[mr_lo, mr_hi], capsize=2.5, color=PALETTE["crimson"], alpha=0.85, label="Problem B: Asset-Recovery EVSI (10–90% Simplex)")
    for i, k in enumerate(order_a):
        ax_b.text(mh[i] + mh_hi[i] + 0.008, y_b[i] + 0.18, f"{mh[i]:.3f}", va="center", fontsize=7.0, color=PALETTE["navy"], fontweight="bold")
        ax_b.text(mr[i] + mr_hi[i] + 0.008, y_b[i] - 0.18, f"{mr[i]:.3f}", va="center", fontsize=7.0, color=PALETTE["crimson"], fontweight="bold")

    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels([shorts[k] for k in order_a], fontsize=8.2)
    ax_b.set_xlim(0.0, max(max(mh[i] + mh_hi[i] for i in range(len(order_a))), max(mr[i] + mr_hi[i] for i in range(len(order_a)))) + 0.09)
    ax_b.set_xlabel("Expected Value of Sample Information (Normalized Asymmetric Utility Units)")
    ax_b.set_title("B. Decoupled EVSI: Motive Inquiry (U2/U3/U6) vs. Asset Recovery (U4/U5)")
    ax_b.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.3)
    ax_b.grid(True, axis="x", alpha=0.25)

    # Panel C: Pairwise Dominance Heatmap Problem A (Joint Prior x Likelihood)
    ax_c = fig.add_subplot(gs[1, 0])
    dom_a_ord = dom_h[np.ix_(order_a, order_a)]
    im_c = ax_c.imshow(dom_a_ord, cmap="RdYlBu", vmin=0.0, vmax=1.0, aspect="auto")
    for i in range(len(order_a)):
        for j in range(len(order_a)):
            v = dom_a_ord[i, j]
            txt = "—" if i == j else f"{v*100:.0f}%"
            ax_c.text(j, i, txt, ha="center", va="center", fontsize=7.4, fontweight="bold" if (i != j and v >= 0.85) else "normal",
                      color="white" if (i != j and (v >= 0.82 or v <= 0.18)) else "#111111")
    ax_c.set_xticks(np.arange(len(order_a))); ax_c.set_xticklabels([ids[k] for k in order_a], fontsize=8.1)
    ax_c.set_yticks(np.arange(len(order_a))); ax_c.set_yticklabels([shorts[k] for k in order_a], fontsize=7.8)
    ax_c.set_title("C. Problem A Dominance: P(Row Info Gain > Col Info Gain | Joint Uncertainty)", fontsize=9.6)
    fig.colorbar(im_c, ax=ax_c, fraction=0.042, pad=0.03).set_label("Dominance Probability", fontsize=7.8)

    # Panel D: Pairwise Dominance Heatmap Problem B (Asset Recovery, sorted by Problem B mean EIG)
    ax_d = fig.add_subplot(gs[1, 1])
    order_b = np.argsort(-internal["eig_rec_s"].mean(axis=0))
    dom_b_ord = dom_r[np.ix_(order_b, order_b)]
    im_d = ax_d.imshow(dom_b_ord, cmap="RdYlBu", vmin=0.0, vmax=1.0, aspect="auto")
    for i in range(len(order_b)):
        for j in range(len(order_b)):
            v = dom_b_ord[i, j]
            txt = "—" if i == j else f"{v*100:.0f}%"
            ax_d.text(j, i, txt, ha="center", va="center", fontsize=7.4, fontweight="bold" if (i != j and v >= 0.85) else "normal",
                      color="white" if (i != j and (v >= 0.82 or v <= 0.18)) else "#111111")
    ax_d.set_xticks(np.arange(len(order_b))); ax_d.set_xticklabels([ids[k] for k in order_b], fontsize=8.1)
    ax_d.set_yticks(np.arange(len(order_b))); ax_d.set_yticklabels([shorts[k] for k in order_b], fontsize=7.8)
    ax_d.set_title("D. Problem B Dominance: P(Row Recovery Gain > Col | Joint Uncertainty)", fontsize=9.6)
    fig.colorbar(im_d, ax=ax_d, fraction=0.042, pad=0.03).set_label("Dominance Probability", fontsize=7.8)

    fig.suptitle(
        "Prior-Robust Bayesian Value-of-Information (VoI / EVSI) Across Full Prior Simplex & Likelihood Perturbations",
        fontsize=12.4,
        fontweight="bold",
        y=0.992,
    )
    fig.text(
        0.5,
        0.004,
        "No single subjective prior assumed: rankings reflect minimax & pairwise dominance over 1,000 Dirichlet simplex draws and ±25% conditional likelihood perturbations. "
        "Separates investigative motive discriminators (U2/U3/U6) from operational asset-recovery triggers (U5/U4/U6).",
        ha="center",
        fontsize=7.9,
        color="#444444",
        style="italic",
    )
    plt.savefig(FIG_DIR / "fig_prior_robust_voi_evsi.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main Entrypoint
# ---------------------------------------------------------------------------
def main() -> None:
    print("[1/5] Loading frozen baseline, WGS84 centroids & OSRM pairwise driving matrix...")
    ctx = load_data()

    print("[2/5] Module 0: Verifying exact Astra Carns-ranking-audit.zip baseline (24 scores, 16 configs, 17 substitutions)...")
    mod0 = run_module0_astra_verification(ctx)
    print(f"    Verified {mod0['exact_reference_scores_checked']}/24 scores (max abs err = {mod0['max_abs_error_vs_published']:.2e})")

    print("[3/5] Module 1: 120-Specification Curve, Reich-Porter (2015) CRP Gibbs MCMC & Exact 5-Feature Shapley...")
    mod1 = run_module1_spec_curve_and_reich_porter(ctx)
    wm_s = mod1["overall_focal_bundle_summary"]["DOR-10"]
    st_s = mod1["overall_focal_bundle_summary"]["DOR-14"]
    rp_base = mod1["reich_porter_crp_mcmc"]["baseline_pi_0.005"]
    print(
        f"    120 specs: West Moors Top-5={wm_s['count_top5']}/120 (med #{wm_s['rank_median']}), "
        f"Stalbridge Nov Top-5={st_s['count_top5']}/120 (med #{st_s['rank_median']})"
    )
    print(
        f"    Reich-Porter CRP (pi=0.005): P(singleton)={rp_base['p_dor15_unlinked_singleton']:.3f}, "
        f"Rhat_max={max(rp_base['diagnostics']['rhat_singleton'], rp_base['diagnostics']['rhat_n_clusters']):.4f}"
    )

    print("[4/5] Module 2 (Prospective Validation) & Module 3 (Positive-Unlabelled Learning)...")
    mod2 = run_module2_prospective_validation(ctx)
    obs_c = mod2.get("empirical_observability_ceiling", {})
    print(
        f"    External validation available: {mod2['available']} "
        f"(total={obs_c.get('total_independent_convicted_series', 0)} series, "
        f"core={obs_c.get('five_county_core_series', 0)}, "
        f"truly_prospective={obs_c.get('truly_prospective_series', 0)} series / {obs_c.get('truly_prospective_pairs', 0)} pairs)"
    )
    mod3 = run_module3_pu_learning(ctx)
    print(
        f"    Elkan-Noto c_hat={mod3['elkan_noto_2008']['oof_propensity_c_hat_mean']:.4f}, "
        f"implied pi={mod3['elkan_noto_2008']['implied_latent_prevalence_pi']:.4f}, "
        f"nnPU(pi=1%) Spearman={mod3['nnpu_kiryo_2017_by_pi']['0.010']['spearman_rho_vs_base']:.4f}"
    )

    print("[5/5] Module 4 (Prior-Robust VoI / EVSI) & rendering 3 publication-grade 300-DPI PNGs...")
    mod4 = run_module4_prior_robust_voi()
    print(f"    Minimax Problem A (Motive):   {mod4['minimax_ranking_problem_A_motive']}")
    print(f"    Minimax Problem B (Recovery): {mod4['minimax_ranking_problem_B_recovery']}")

    make_fig1_specification_curve(mod1)
    make_fig2_prospective_and_pu(mod2, mod3)
    make_fig3_prior_robust_voi(mod4)

    def strip_internal(d: dict[str, Any]) -> dict[str, Any]:
        return {k: v for k, v in d.items() if k != "_internal"}

    results = {
        "metadata": {
            "schema_version": "4.0-phase4-advanced-linkage-voi",
            "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "seed": SEED,
            "osrm_pairwise_matrix_used": ctx["osrm"] is not None,
            "prospective_dataset_available": mod2["available"],
        },
        "module0_astra_verification": mod0,
        "module1_specification_curve_and_reich_porter": mod1,
        "module2_independent_prospective_validation": mod2,
        "module3_pu_learning": mod3,
        "module4_prior_robust_voi_evsi": strip_internal(mod4),
    }

    out_json = STATS_DIR / "advanced_linkage_voi_results.json"
    out_json.write_text(json.dumps(safe_json(results), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"DONE -> {out_json}")


if __name__ == "__main__":
    main()
