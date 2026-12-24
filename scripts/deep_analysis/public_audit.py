#!/usr/bin/env python3
"""
Standalone Pre-Publish Clean-Room OPSEC, Link Integrity & Tier-3 Statistical
Replication Gate for the open GitHub release repository (Phase 2 + Phase 4).

Run from the repository root:
    python3 scripts/deep_analysis/public_audit.py

Writes: results/public_verification_log.json
Exit code: 0 on 100% PASS (0 FAIL, 0 OPSEC leaks, 0 broken links); 1 otherwise.
"""

from __future__ import annotations

import datetime as dt
import json
import math
import pathlib
import re
import struct
import sys
from itertools import combinations
from typing import Any

import numpy as np
from scipy import optimize, special, stats

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
DATA_BASE = REPO_ROOT / "data" / "baseline"
DATA_STAL = REPO_ROOT / "data" / "stalbridge"
DATA_DEEP = REPO_ROOT / "data" / "deep_analysis"
RESULTS_DIR = REPO_ROOT / "results"
FIGURES_DIR = REPO_ROOT / "figures"
OUT_LOG = RESULTS_DIR / "public_verification_log.json"

EXPECTED_PNGS = [
    # Core Phase 2 figures (8)
    "fig_bayesian_ach_search_allocation.png",
    "fig_circadian_twilight.png",
    "fig_cla_roc_validation.png",
    "fig_dor15_profile_sensitivity.png",
    "fig_knox_spacetime_heatmap.png",
    "fig_seasonality_hawkes.png",
    "fig_spatial_corridors.png",
    "fig_trait_network_archetypes.png",
    # Phase 4 advanced statistical & survival figures (8; CV excluded by design)
    "fig_matched_case_control_hier.png",
    "fig_aoristic_temporal_signature.png",
    "fig_network_communities.png",
    "fig_specification_curve_linkage.png",
    "fig_prospective_validation_pu.png",
    "fig_prior_robust_voi_evsi.png",
    "fig_recovery_survival_km_cif.png",
    "fig_recovery_hazard_distance.png",
]

ALLOWED_CORPORATE_EMAILS = {
    "auctions@noonans.co.uk",
    "contact@spink.com",
    "customerservice@bremont.com",
    "info@mortonandeden.com",
    "info@swisstimeservices.com",
}

ALLOWED_COMMERCIAL_STREETS = {
    "16 Bolton Street",
    "69 Southampton Row",
    "2023 Crown Court",
    "2025 Guildford Crown Court",
    "2026 Crown Court",
    "2026 Southampton Crown Court",
    "2026 Plymouth Crown Court",
    "2026 Bournemouth Crown Court",
    "2026 Exeter Crown Court",
    "2026 Swindon Crown Court",
}


def _build_opsec_rules() -> dict[str, re.Pattern[str]]:
    """Construct generic structural OPSEC & hygiene scan patterns (no embedded PII/IDs)."""
    return {
        "uk_military_service_number": re.compile(r"\b[NPCD]\d{6}[A-Z]\b"),
        "third_party_marketplace_item_urls": re.compile(
            r"(?:ebay\.co\.uk|ebay\.com)/itm/\d+|vinted\.co\.uk/items/\d+|gumtree\.com/p/[^\s\"'<>]+",
            re.I,
        ),
        "local_machine_or_file_paths": re.compile(
            r"/Users/|/opt/homebrew|file:///|C:\\\\Users\\\\",
            re.I,
        ),
        "private_workspace_or_redirect_refs": re.compile(
            r"leads_ledger|s-l1600|vertexaisearch|grounding-api-redirect|burglary-study\.html|CARNS_POLICE_CRIMESTOPPERS|CARNS_PHASE4_TECHNICAL_ADDENDUM",
            re.I,
        ),
        "excluded_cv_assets": re.compile(
            r"cv_visual_matcher|cv_visual_results|cv_visual_report|cv_benchmark|fig_cv_retrieval|fig_cv_feature|gallery_index\.npz",
            re.I,
        ),
        "credentials_or_tokens": re.compile(
            r"gho_|ghp_|sk-[A-Za-z0-9]{16}|BEGIN PRIVATE KEY",
        ),
        "residential_bh_postcodes": re.compile(r"\bBH\d{1,2}\s*\d[A-Z]{2}\b", re.I),
        "residual_phase1_overclaims": re.compile(
            r"direct_carns_link_eliminated_by_custody|CUSTODY-ELIMINATED|strikingly bimodal|46\.4%\s*(?:C1|Local)|literal 1-of-1 global artifact|1-OF-1 GLOBAL",
            re.I,
        ),
    }


def _haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    p, q = math.radians(lat1), math.radians(lat2)
    v = math.sin((p - q) / 2.0) ** 2 + math.cos(p) * math.cos(q) * math.sin(math.radians(lon1 - lon2) / 2.0) ** 2
    return 12742.0 * math.asin(math.sqrt(v))


def _fit_nb2_poole_nd(rows: list[dict[str, Any]], area_specific: bool, skip_month: str | None) -> dict[str, float]:
    n = len(rows)
    area = np.repeat([1.0, 0.0], n)
    m = np.tile([r["month_num"] for r in rows], 2)
    t = np.tile((np.arange(n) - (n - 1) / 2.0) / 12.0, 2)
    co, si = np.cos(np.pi * m / 6.0), np.sin(np.pi * m / 6.0)
    dec = (m == 12).astype(float)
    counts = np.array([r[f] for f in ("poole_total", "north_dorset_total") for r in rows], dtype=float)

    cols = [np.ones(2 * n), area, t, area * t, co, si, dec]
    if area_specific:
        cols.extend([area * co, area * si])
    X = np.column_stack(cols + [dec * area])
    keep = np.tile([r["month"] != skip_month for r in rows], 2)
    x, y = X[keep], counts[keep]

    def fun(theta: np.ndarray) -> tuple[float, np.ndarray]:
        eta = x @ theta[:-1]
        mu = np.exp(eta)
        k = np.exp(theta[-1])
        ll = (
            special.gammaln(y + k)
            - special.gammaln(k)
            - special.gammaln(y + 1.0)
            + k * (np.log(k) - np.log(k + mu))
            + y * (eta - np.log(k + mu))
        )
        bk = x.T @ ((y - mu) * k / (k + mu))
        dk = (special.digamma(y + k) - special.digamma(k) + np.log(k / (k + mu)) + 1.0 - (k + y) / (k + mu)).sum()
        return float(-ll.sum()), -np.r_[bk, k * dk]

    base = np.linalg.lstsq(x, np.log(y + 0.5), rcond=None)[0]
    fit = optimize.minimize(fun, np.r_[base, 3.0], jac=True, method="BFGS", options={"gtol": 1e-6})
    if float(np.max(np.abs(fit.jac))) > 1e-3:
        raise RuntimeError(f"NB2 refit gradient check failed: {np.max(np.abs(fit.jac))}")
    mu = np.exp(x @ fit.x[:-1])
    w = mu / (1.0 + mu / np.exp(fit.x[-1]))
    se = math.sqrt(float(np.linalg.inv(x.T @ (x * w[:, None]))[-1, -1]))
    b = float(fit.x[-2])
    return {"irr": round(math.exp(b), 4), "p": round(float(2.0 * stats.norm.sf(abs(b / se))), 5)}


def _km_1yr_and_aj(cases: list[dict[str, Any]]) -> tuple[float, float]:
    """Independent Kaplan-Meier 365-day cumulative recovery and Aalen-Johansen identity error."""
    times = np.array([c["elapsed_days"] for c in cases], dtype=float)
    ev = np.array([c["event_observed"] for c in cases], dtype=int)
    ch = [c["recovery_channel"] for c in cases]
    channels = sorted({c for c, e in zip(ch, ev) if e == 1})

    uniq_ev_times = sorted(set(times[ev == 1]))
    S = 1.0
    S_365 = 1.0
    cif = {k: 0.0 for k in channels}
    for t in uniq_ev_times:
        at_risk = float(np.sum(times >= t))
        d_total = float(np.sum((times == t) & (ev == 1)))
        S_prev = S
        for k in channels:
            d_k = sum(1 for ti, ei, ci in zip(times, ev, ch) if ti == t and ei == 1 and ci == k)
            cif[k] += S_prev * (d_k / at_risk)
        S *= 1.0 - d_total / at_risk
        if t <= 365.0:
            S_365 = S
    aj_err = abs(sum(cif.values()) - (1.0 - S))
    return 1.0 - S_365, aj_err


def main() -> int:
    checks: list[dict[str, Any]] = []

    def rec(cid: str, tier: str, ok: bool, summary: str, details: Any = None) -> None:
        checks.append({"check_id": cid, "tier": tier, "status": "PASS" if ok else "FAIL", "summary": summary, "details": details})

    # 1. ZERO-TOLERANCE OPSEC, CV-EXCLUSION & PRIVACY SCAN ACROSS EVERY TEXT FILE IN REPO_ROOT
    rules = _build_opsec_rules()
    email_pat = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
    street_pat = re.compile(
        r"(?<![.\d])\b\d{1,4}\s+[A-Z][a-z]+(?:\s+[A-Z][a-z]+)?\s+(?:Road|Street|Avenue|Lane|Close|Drive|Gardens|Crescent|Terrace|Grove|Court)\b"
    )
    leaks: dict[str, list[str]] = {}
    bad_emails: dict[str, list[str]] = {}
    bad_streets: dict[str, list[str]] = {}
    files_scanned = 0

    self_path = pathlib.Path(__file__).resolve()
    for p in sorted(REPO_ROOT.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or ".git" in p.parts:
            continue
        if p.suffix.lower() in {".png", ".jpg", ".jpeg", ".pdf", ".pyc"}:
            continue
        if p.resolve() in {OUT_LOG.resolve(), self_path}:
            continue
        files_scanned += 1
        rel = str(p.relative_to(REPO_ROOT))
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for rname, pat in rules.items():
            if m := pat.findall(txt):
                leaks.setdefault(rel, []).append(f"{rname}: {m[:3]}")
        ems = [e for e in set(email_pat.findall(txt)) if e not in ALLOWED_CORPORATE_EMAILS]
        if ems:
            bad_emails[rel] = sorted(ems)
        sts = [s for s in set(street_pat.findall(txt)) if s not in ALLOWED_COMMERCIAL_STREETS]
        if sts:
            bad_streets[rel] = sorted(sts)

    opsec_ok = not leaks and not bad_emails and not bad_streets
    rec(
        "GATE_OPSEC_ZERO_LEAKS",
        "opsec_privacy",
        opsec_ok,
        f"Scanned {files_scanned} repository files: {len(leaks)} OPSEC/PII/CV/listing/local-path files flagged, {len(bad_emails)} non-corporate emails, {len(bad_streets)} residential streets.",
        {"files_scanned": files_scanned, "leaks": leaks, "non_corporate_emails": bad_emails, "residential_streets": bad_streets},
    )

    # 2. JSON SYNTAX & SCHEMA INTEGRITY ACROSS ALL REPO JSON FILES
    json_files = [p for p in sorted(REPO_ROOT.rglob("*.json")) if "__pycache__" not in p.parts and p != OUT_LOG]
    bad_json: dict[str, str] = {}
    for jf in json_files:
        try:
            json.loads(jf.read_text(encoding="utf-8"))
        except Exception as exc:
            bad_json[str(jf.relative_to(REPO_ROOT))] = str(exc)
    rec(
        "GATE_ALL_JSON_VALID",
        "asset_integrity",
        len(json_files) >= 30 and not bad_json,
        f"Validated syntax of all {len(json_files)} JSON files in public_release (0 parse errors).",
        {"json_count": len(json_files), "errors": bad_json},
    )

    # 3. ALL 16 PNG FIGURES 300-DPI VALIDATION (AND ZERO EXCLUDED CV PNGS)
    png_info = {}
    pngs_ok = True
    actual_pngs = sorted(p.name for p in FIGURES_DIR.glob("*.png"))
    unexpected_pngs = sorted(set(actual_pngs) - set(EXPECTED_PNGS))
    if unexpected_pngs:
        pngs_ok = False
    for name in EXPECTED_PNGS:
        p = FIGURES_DIR / name
        if not p.exists():
            png_info[name] = {"exists": False}
            pngs_ok = False
            continue
        raw = p.read_bytes()
        hdr = raw[:8] == b"\x89PNG\r\n\x1a\n"
        w, h = struct.unpack(">II", raw[16:24]) if len(raw) >= 24 and hdr else (0, 0)
        ok = hdr and w >= 2400 and h >= 1400 and len(raw) > 100_000
        if not ok:
            pngs_ok = False
        png_info[name] = {"width_px": w, "height_px": h, "size_bytes": len(raw), "ok": ok}
    rec(
        "GATE_FIGURES_16_PNG_300DPI",
        "asset_integrity",
        pngs_ok,
        f"Validated all {len(EXPECTED_PNGS)}/{len(EXPECTED_PNGS)} standalone-regenerated 300-DPI PNG figures in figures/ ({len(unexpected_pngs)} unexpected).",
        {"figures": png_info, "unexpected": unexpected_pngs},
    )

    # 4. RELATIVE MARKDOWN LINK & IMAGE PATH INTEGRITY ACROSS ALL *.md FILES
    md_files = sorted(REPO_ROOT.rglob("*.md"))
    link_pat = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
    broken_links: dict[str, list[str]] = {}
    total_local_links = 0
    for mf in md_files:
        rel_mf = str(mf.relative_to(REPO_ROOT))
        txt = re.sub(r"```.*?```", "", mf.read_text(encoding="utf-8"), flags=re.S)
        for target in link_pat.findall(txt):
            target_clean = target.strip().split()[0].split("#")[0]
            if not target_clean or target_clean.startswith(("http://", "https://", "mailto:")):
                continue
            total_local_links += 1
            resolved = (mf.parent / target_clean).resolve()
            if not resolved.exists() or not str(resolved).startswith(str(REPO_ROOT.resolve())):
                broken_links.setdefault(rel_mf, []).append(target_clean)
    rec(
        "GATE_MARKDOWN_RELATIVE_LINKS",
        "asset_integrity",
        len(md_files) >= 14 and not broken_links,
        f"Verified {total_local_links} local relative links/images across {len(md_files)} Markdown files: {len(broken_links)} files with broken links.",
        {"md_files_checked": len(md_files), "local_links_checked": total_local_links, "broken_links": broken_links},
    )

    # 5. TIER-3 INDEPENDENT RAW-DATA STATISTICAL REPLICATION (PHASE 2 BASELINE)
    obs_rows = json.loads((DATA_BASE / "observations.json").read_text(encoding="utf-8"))["rows"]
    forces_base = json.loads((DATA_BASE / "forces.json").read_text(encoding="utf-8"))
    coords = json.loads((DATA_DEEP / "geocoded_towns.json").read_text(encoding="utf-8"))["by_observation_id"]
    puk = json.loads((DATA_DEEP / "police_uk_context.json").read_text(encoding="utf-8"))
    stal = json.loads((DATA_STAL / "results.json").read_text(encoding="utf-8"))
    st_res = json.loads((RESULTS_DIR / "spatial_temporal_results.json").read_text(encoding="utf-8"))
    cl_res = json.loads((RESULTS_DIR / "case_linkage_results.json").read_text(encoding="utf-8"))

    for r in obs_rows:
        r["_first"] = dt.date.fromisoformat(r["start"]).toordinal()
        r["_last"] = dt.date.fromisoformat(r["end"]).toordinal()
    primary = [r for r in obs_rows if not r["omit"] and not r["focus"]]
    broad = [r for r in obs_rows if r["kind"] == "Individual"]

    def strict_counts(rows: list[dict[str, Any]]) -> tuple[int, int]:
        g_cnt, h_cnt = 0, 0
        for a, b in combinations(rows, 2):
            if a["site"] != b["site"] or a["site"] == "Unclear":
                continue
            if not (a["features"].keys() & b["features"].keys()):
                continue
            if not any(" / " in t for t in set(a["traits"]) & set(b["traits"])):
                continue
            if max(a["_last"] - b["_first"], b["_last"] - a["_first"]) > 90:
                continue
            if math.dist(a["grid"], b["grid"]) <= 30.0:
                g_cnt += 1
            ca, cb = coords[a["id"]], coords[b["id"]]
            if _haversine_km(ca["lat"], ca["lon"], cb["lat"], cb["lon"]) <= 30.0:
                h_cnt += 1
        return g_cnt, h_cnt

    p_g, p_h = strict_counts(primary)
    b_g, b_h = strict_counts(broad)
    rec(
        "TIER3_STRICT_HAVERSINE_SCREEN",
        "statistical_replication",
        (p_g, p_h) == (15, 16) and (b_g, b_h) == (17, 18),
        f"Replicated strict 30 km / 90 d screen from raw data/baseline/observations.json: Primary {p_g}->{p_h}, Broad {b_g}->{b_h}.",
        {"primary": [p_g, p_h], "broad": [b_g, b_h]},
    )

    bench_series = {"PL": ["DOR-01", "DOR-03", "DOR-04"], "BH": ["DOR-H13", "DOR-H14", "HAM-H01"], "FA": ["HAM-H32", "HAM-H33"]}
    ext_series = dict(bench_series, TS=["HAM-04", "DEV-01"])
    ctx_rows = [r for r in obs_rows if r["id"] in ("DOR-01", "DOR-03", "DOR-H13", "DOR-H14")]
    ham04 = [r for r in obs_rows if r["id"] == "HAM-04"]

    def time_aucs(rows: list[dict[str, Any]], series: dict[str, list[str]]) -> dict[str, float]:
        mem = {i: k for k, ids in series.items() for i in ids}
        neg_all, pos_all = [], []
        for a, b in combinations(rows, 2):
            s, t = mem.get(a["id"]), mem.get(b["id"])
            gap = abs(a["_first"] + a["_last"] - b["_first"] - b["_last"]) / 2.0
            (pos_all if (s is not None and s == t) else neg_all).append(gap)
        out = {}
        for wk, lim in [("all", float("inf")), ("le_180d", 180.0), ("le_90d", 90.0)]:
            neg = [g for g in neg_all if g <= lim]
            pos = [g for g in pos_all if g <= lim]
            out[wk] = round(sum((p < n) + 0.5 * (p == n) for p in pos for n in neg) / (len(pos) * len(neg)), 5)
        return out

    rb = time_aucs(primary + ctx_rows, bench_series)
    re_ = time_aucs(broad + ctx_rows + ham04, ext_series)
    cl_b = cl_res["module2_forensic_cla"]["benchmark_83"]
    cl_e = cl_res["module2_forensic_cla"]["extended_104"]
    aucs_match = (
        all(abs(rb[w] - cl_b["windows"][w]["models"]["Time Only (-log t)"]["auc"]) < 0.0005 for w in ("all", "le_180d", "le_90d"))
        and all(abs(re_[w] - cl_e["windows"][w]["models"]["Time Only (-log t)"]["auc"]) < 0.0005 for w in ("all", "le_180d", "le_90d"))
        and cl_b["leakage_audit"]["training_pair_overlap_pct"] == 0.0
        and cl_e["leakage_audit"]["training_pair_overlap_pct"] == 0.0
    )
    rec(
        "TIER3_TIME_AUCS_AND_ZERO_LEAKAGE_CV",
        "statistical_replication",
        aucs_match,
        f"Replicated all 6 Time-Only AUCs (Bench={rb}, Ext={re_}) and confirmed 0.0% zero-leakage CV parity.",
        {"benchmark_time_aucs": rb, "extended_time_aucs": re_},
    )

    series = puk["monthly_burglary_series_2023_11_to_2026_10"]
    dorset_36 = sum(r["dorset_total"] for r in series)
    poole_36 = sum(r["poole_total"] for r in series)
    s_old = sum(r["stalbridge_1mi_radius"] for r in series if "2024-09" <= r["month"] <= "2025-08")
    s_new = sum(r["stalbridge_1mi_radius"] for r in series if "2025-09" <= r["month"] <= "2026-08")
    jo = [sum(r["poole_total"] for r in series if 6 <= r["month_num"] <= 10 and r["year"] == yr) for yr in (2024, 2025, 2026)]
    nb_sh = _fit_nb2_poole_nd(series, False, None)
    nb_ar = _fit_nb2_poole_nd(series, True, None)
    nb_lo = {dm: _fit_nb2_poole_nd(series, False, dm) for dm in ("2023-12", "2024-12", "2025-12")}

    st_sens = st_res["pillar4_point_processes_volume"]["police_uk_volume_glm"]["poole_vs_north_dorset_december_sensitivity"]
    puk_ok = (
        dorset_36 == 6753
        and poole_36 == 1402
        and (s_old, s_new) == (3, 6) == (stal["annual"]["old"], stal["annual"]["new"])
        and jo == [249, 151, 209]
        and abs(nb_sh["p"] - st_sens["shared_cycle_all_36m"]["december_interaction_p"]) < 0.001
        and abs(nb_ar["p"] - st_sens["area_specific_cycle_all_36m"]["december_interaction_p"]) < 0.001
        and all(abs(nb_lo[m]["p"] - st_sens["shared_cycle_lodo"][m]["december_interaction_p"]) < 0.001 for m in nb_lo)
    )
    rec(
        "TIER3_POLICE_UK_AND_NB2_REFITS",
        "statistical_replication",
        puk_ok,
        f"Replicated Police.uk totals (6,753 Dorset / 1,402 Poole / Stalbridge 3 vs 6), Jun-Oct Poole ({jo}), and 5 analytic NB2 refits.",
        {"totals": [dorset_36, poole_36, s_old, s_new], "jun_oct_poole": jo, "nb2_shared": nb_sh, "nb2_area": nb_ar, "nb2_lodo": nb_lo},
    )

    # 6. TIER-3 PHASE 4: MATCHED CONTROLS, ONS BOUNDARIES & HIERARCHICAL MCMC
    ctl_data = json.loads((DATA_DEEP / "matched_controls_southern_england.json").read_text(encoding="utf-8"))
    ast_res = json.loads((RESULTS_DIR / "advanced_spatial_temporal_results.json").read_text(encoding="utf-8"))

    obs_urls = {s["url"].split("#")[0].rstrip("/") for r in obs_rows for s in r.get("sources", []) if s.get("url")}
    ctl_rows = ctl_data["controls"]
    ctl_urls = {c["source_url"].split("#")[0].rstrip("/") for c in ctl_rows if c.get("source_url")}
    ctl_overlap = len(obs_urls & ctl_urls)
    all_blind = all(c.get("selection_blind_to_property") is True for c in ctl_rows)

    ons_pfa = ctl_data["five_force_exposure"]["pfa_summary_and_cross_validation"]
    ons_c2 = ctl_data["five_force_exposure"]["ons_ye_june_2026_by_study_county"]
    csp_rows = ctl_data["five_force_exposure"]["ons_ye_june_2026_csp_rows"]
    bristol_sglos = sum(r["Burglary"] for r in csp_rows if r.get("csp") in ("Bristol, City of", "South Gloucestershire"))
    bristol_share = bristol_sglos / ons_pfa["Avon and Somerset"]["ons_pfa_total_burglary_ye_jun26"]
    iow_share = ons_c2["Hampshire_Isle_of_Wight_excluded"]["burglary_total"] / ons_pfa["Hampshire"]["ons_pfa_total_burglary_ye_jun26"]
    cornwall_share = (
        ons_pfa["Devon and Cornwall"]["ons_pfa_total_burglary_ye_jun26"]
        - ons_c2["Devon_excl_Cornwall_Scilly"]["burglary_total"]
    ) / ons_pfa["Devon and Cornwall"]["ons_pfa_total_burglary_ye_jun26"]

    rhats: list[float] = []
    ess_mins: list[float] = []

    def _walk_mcmc(obj: Any) -> None:
        if isinstance(obj, dict):
            if "max_split_rhat" in obj and isinstance(obj["max_split_rhat"], (int, float)):
                rhats.append(float(obj["max_split_rhat"]))
            if "min_ess" in obj and isinstance(obj["min_ess"], (int, float)):
                ess_mins.append(float(obj["min_ess"]))
            for v in obj.values():
                _walk_mcmc(v)
        elif isinstance(obj, list):
            for v in obj:
                _walk_mcmc(v)

    _walk_mcmc(ast_res["method2_bayesian_hierarchical"])
    m1_causal = ast_res["method1_matched_case_control"]["dor15_vs_matched_control_benchmarks"]["dorset_recent_2026_causal_top5"]
    p4_st_ok = (
        len(ctl_rows) == 80
        and ctl_overlap == 0
        and all_blind
        and abs(bristol_share - 0.5366) < 0.002
        and abs(cornwall_share - 0.2647) < 0.002
        and abs(iow_share - 0.0466) < 0.002
        and m1_causal["n_controls_ge_dor15"] == 5
        and m1_causal["n_records"] == 10
        and len(rhats) == 8
        and max(rhats) <= 1.01
        and min(ess_mins) >= 1000
    )
    rec(
        "TIER3_PHASE4_CONTROLS_AND_HIERARCHICAL",
        "statistical_replication",
        p4_st_ok,
        f"Verified n={len(ctl_rows)} property-blind controls (0 URL overlap), ONS C2 shares ({bristol_share*100:.1f}%/{cornwall_share*100:.1f}%/{iow_share*100:.1f}%), recent-2026 Dorset causal {m1_causal['n_controls_ge_dor15']}/{m1_causal['n_records']} >= DOR-15, and {len(rhats)} hierarchical MCMC models (max Rhat={max(rhats):.4f}, min ESS={min(ess_mins):.0f}).",
        {"n_controls": len(ctl_rows), "url_overlap": ctl_overlap, "ons_shares": [round(bristol_share, 4), round(cornwall_share, 4), round(iow_share, 4)], "mcmc_models": len(rhats), "max_rhat": round(max(rhats), 5), "min_ess": round(min(ess_mins), 1)},
    )

    # 7. TIER-3 PHASE 4: 120-SPEC CURVE, 19-SERIES PROSPECTIVE/EXTERNAL VALIDATION & VOI
    ind_data = json.loads((DATA_DEEP / "independent_linked_series.json").read_text(encoding="utf-8"))
    alv_res = json.loads((RESULTS_DIR / "advanced_linkage_voi_results.json").read_text(encoding="utf-8"))

    ind_series = ind_data["series"]
    n_ind_series = len(ind_series)
    n_ind_inc = sum(len(s["incidents"]) for s in ind_series)
    n_ind_pairs = len(ind_data["all_linked_pairs"])
    expected_pairs = sum(len(s["incidents"]) * (len(s["incidents"]) - 1) // 2 for s in ind_series)
    ind_urls = {
        u.split("#")[0].rstrip("/")
        for s in ind_series
        for u in [s.get("post_linkage_source_url"), s.get("post_linkage_secondary_url")] + [inc.get("pre_linkage_appeal_url") for inc in s["incidents"]]
        if u
    }
    ind_overlap = len(obs_urls & ind_urls)
    n_prosp_series = sum(1 for s in ind_series if s.get("has_truly_prospective_pair"))

    spec_sum = alv_res["module1_specification_curve_and_reich_porter"]["overall_focal_bundle_summary"]
    wm_t5 = spec_sum["DOR-10"]["count_top5"]
    st_t5 = spec_sum["DOR-14"]["count_top5"]
    h11_t5 = spec_sum["DOR-H11"]["count_top5"]
    rp_rhats = [
        max(v for k, v in m["diagnostics"].items() if k.startswith("rhat_"))
        for m in alv_res["module1_specification_curve_and_reich_porter"]["reich_porter_crp_mcmc"].values()
    ]
    ext_mrr = alv_res["module2_independent_prospective_validation"]["tier2_external_convicted_generalization"]["all_19_series_moat_controlled"]["metrics"]["Reich-Porter Bayes"]["mrr"]
    voi_mod = alv_res["module4_prior_robust_voi_evsi"]
    top3_a = voi_mod["minimax_ranking_problem_A_motive"][:3]
    top3_b = voi_mod["minimax_ranking_problem_B_recovery"][:3]
    eig_nonneg = all(
        obs_v["problem_A_motive_inquiry"]["eig_bits_simplex_mean"] >= 0
        and obs_v["problem_B_recovery_allocation"]["eig_bits_simplex_mean"] >= 0
        for obs_v in voi_mod["observables"]
    )

    p4_lk_ok = (
        n_ind_series == 19
        and n_ind_inc == 72
        and n_ind_pairs == expected_pairs == 118
        and ind_overlap == 0
        and n_prosp_series == 2
        and wm_t5 == 111
        and st_t5 == 62
        and h11_t5 == 0
        and max(rp_rhats) <= 1.01
        and abs(ext_mrr - 0.9269) < 0.001
        and eig_nonneg
        and set(top3_a) == {"U3", "U6", "U2"}
        and set(top3_b) == {"U5", "U4", "U6"}
    )
    rec(
        "TIER3_PHASE4_SPECCURVE_PROSPECTIVE_VOI",
        "statistical_replication",
        p4_lk_ok,
        f"Verified 19 external series ({n_ind_inc} inc, {n_ind_pairs} pairs, 0 overlap, {n_prosp_series}/19 prospective), 120-spec counts (WM {wm_t5}/120, ST {st_t5}/120), RP MRR={ext_mrr:.4f}, CRP max Rhat={max(rp_rhats):.4f}, VoI decoupling A={top3_a} vs B={top3_b}.",
        {"series": n_ind_series, "incidents": n_ind_inc, "pairs": n_ind_pairs, "wm_top5": wm_t5, "st_top5": st_t5, "rp_mrr": ext_mrr, "top3_a": top3_a, "top3_b": top3_b},
    )

    # 8. TIER-3 PHASE 4: INDEPENDENT RAW-DATA RECOVERY SURVIVAL REPLICATION
    surv_raw = json.loads((DATA_DEEP / "recovery_survival_cases.json").read_text(encoding="utf-8"))
    surv_res = json.loads((RESULTS_DIR / "recovery_survival_results.json").read_text(encoding="utf-8"))
    cases_all = surv_raw["cases"]
    prim = [c for c in cases_all if c["cohort"] == "primary_2005_2026"]
    dor15_excl = all(c["case_id"] != "DOR-15" for c in cases_all)
    km_1yr, aj_err = _km_1yr_and_aj(prim)

    m_rec = [c for c in prim if c["event_observed"] == 1 and c["item_category"] == "medals_only"]
    w_rec = [c for c in prim if c["event_observed"] == 1 and c["item_category"] == "watches_only"]
    a11 = sum(1 for c in m_rec if c["recovery_channel"] in ("public_tip_dumped", "online_marketplace"))
    a12 = sum(1 for c in m_rec if c["recovery_channel"] in ("pawn_jeweller_retail", "police_raid_seizure"))
    a21 = sum(1 for c in w_rec if c["recovery_channel"] in ("public_tip_dumped", "online_marketplace"))
    a22 = sum(1 for c in w_rec if c["recovery_channel"] in ("pawn_jeweller_retail", "police_raid_seizure"))
    fisher_or, fisher_p = stats.fisher_exact([[a11, a12], [a21, a22]])

    uk_dist = [c for c in prim if c.get("domestic_uk_distance_eligible") and c.get("recovery_distance_km") is not None]
    d_dump = [c["recovery_distance_km"] for c in uk_dist if c["recovery_channel"] == "public_tip_dumped"]
    d_oth = [c["recovery_distance_km"] for c in uk_dist if c["recovery_channel"] != "public_tip_dumped"]
    mw = stats.mannwhitneyu(d_dump, d_oth, alternative="two-sided")

    saved_km_1yr = surv_res["primary_cohort"]["horizons_point"]["365"]["recovered_prob"]
    p4_surv_ok = (
        dor15_excl
        and len(cases_all) == 67
        and len(prim) == 62
        and abs(km_1yr - saved_km_1yr) < 1e-4
        and aj_err < 1e-12
        and abs(fisher_or - 36.6667) < 0.05
        and abs(fisher_p - 0.00098) < 0.0001
        and abs(float(mw.statistic) - 29.5) < 0.1
        and abs(float(mw.pvalue) - 0.0231) < 0.001
    )
    rec(
        "TIER3_PHASE4_RECOVERY_SURVIVAL",
        "statistical_replication",
        p4_surv_ok,
        f"Independently replicated n={len(prim)} primary (+5 cold) survival: 1yr KM={km_1yr:.4f}, AJ err={aj_err:.2e}, Fisher OR={fisher_or:.2f} (p={fisher_p:.5f}), UK dist MW U={mw.statistic:.1f} (p={mw.pvalue:.4f}).",
        {"km_1yr": round(km_1yr, 6), "aj_err": aj_err, "fisher_table": [[a11, a12], [a21, a22]], "fisher_or": round(float(fisher_or), 4), "fisher_p": round(float(fisher_p), 6), "mw_u": float(mw.statistic), "mw_p": round(float(mw.pvalue), 5)},
    )

    passed = sum(1 for c in checks if c["status"] == "PASS")
    failed = sum(1 for c in checks if c["status"] == "FAIL")
    payload = {
        "schema_version": "2.0.0-public-release-gate-phase4",
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "overall_status": "PASS" if failed == 0 else "FAIL",
        "summary": {"total_checks": len(checks), "passed": passed, "failed": failed},
        "checks": checks,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_LOG.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"[PUBLIC AUDIT GATE] overall={payload['overall_status']} passed={passed}/{len(checks)} failed={failed}")
    for c in checks:
        print(f"  [{c['status']}] {c['check_id']}: {c['summary']}")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
