# Reproducible Analysis Scripts

All scripts in this repository run completely offline against the staged public data directories (`data/baseline/`, `data/stalbridge/`, and `data/deep_analysis/`). No network calls, API keys, or private files are required.

## Environment Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## 1. Phase 4 Advanced Forensic Statistics, Controls & Survival Pipelines (`scripts/deep_analysis/`)

Run directly from the repository root (deterministic seed `20261224`):

```bash
# Matched Case-Control (n=80 ordinary controls), Bayesian Hierarchical Ascertainment &
# ONS Table C2 Boundary Correction (8 4-chain MCMC models), Ratcliffe Aoristic 24x7,
# and Multilayer Consensus Community Detection
python3 scripts/deep_analysis/advanced_spatial_temporal.py

# Independent Sensitivity Audit Reproduction, 120-Specification Curve + 32-Coalition Shapley,
# Reich-Porter (2015) CRP Bayesian Linkage MCMC, 19-Series Prospective/External Validation,
# Positive-Unlabelled (PU) Learning, and Prior-Robust Bayesian VoI / EVSI
python3 scripts/deep_analysis/advanced_linkage_voi.py

# Right-Censored Recovery Survival Analysis (n=62 primary 2005-2026 + 5 cold cases),
# Aalen-Johansen Competing-Risks CIFs, Parametric Hazard MLE, UK Recovery Distances,
# and Unobserved-Theft Reporting-Bias Sensitivity (1x to 10x)
python3 scripts/deep_analysis/recovery_survival.py
```

**Outputs written:**
- `results/advanced_spatial_temporal_results.json`, `results/advanced_linkage_voi_results.json`, and `results/recovery_survival_results.json`
- 8 publication-grade 300-DPI PNG figures under `figures/`

## 2. Core Deep Statistical & Geospatial Pipelines (`scripts/deep_analysis/`)

Run directly from the repository root:

```bash
# Forensic Case Linkage (Zero-Leakage Incident-Disjoint CV), Methodological Audit,
# Multivariate Structure (LCA/MCA/Network), and Non-Probabilistic ACH / Search Priorities
python3 scripts/deep_analysis/case_linkage.py

# Spatiotemporal Forensics (Road-Network Corridor Distances, Multi-Scale Knox/Scan Tests,
# Clock-Window Alignment, Police.uk Denominator Normalization & Temporal Changepoints)
python3 scripts/deep_analysis/spatial_temporal.py

# Standalone Pre-Publish OPSEC, Link Integrity, 16-Figure & Tier-3 Raw-Data Replication Gate
python3 scripts/deep_analysis/public_audit.py
```

**Outputs written:**
- `results/case_linkage_results.json`, `results/spatial_temporal_results.json`, and `results/public_verification_log.json`
- 8 baseline deep-analysis 300-DPI PNG figures under `figures/` (16 total with Phase 4)

## 3. Baseline Five-County Register Scripts (`scripts/baseline/`)

- `verify.py` — Runs directly from the repository root to verify `data/baseline/observations.json` (115 rows: 79 Primary, 99 Broad Individual, 1 Reference `DOR-15`), `forces.json`, `supplements.json`, and `towns.txt`:
  ```bash
  python3 scripts/baseline/verify.py
  ```
- `analysis.py` and `database.py` — Original frozen five-county register pipeline scripts. Run from inside `data/baseline/` if you wish to regenerate the baseline `model.json` and SQLite snapshot locally:
  ```bash
  (cd data/baseline && python3 ../../scripts/baseline/analysis.py)
  ```
- `prepare.py` — Preserved verbatim as the historical provenance record showing how `observations.json` was assembled from the county source registers and `towns.txt` (including lines 73–75 audited in `docs/CASE_LINKAGE_AND_ACH_AUDIT.md`). Note that `prepare.py` expects the original raw HTML archive snapshot (`upload/incident-register.html`), which is omitted from the public repository; `data/baseline/observations.json` is the frozen compiled register.

## 4. Stalbridge & Poole Sensitivity Scripts (`scripts/stalbridge/`)

Run directly from the repository root (all three scripts automatically resolve `data/stalbridge/`):

```bash
# Verify exact rational inclusion-exclusion outputs, timing audit & 83-record benchmark checks
python3 scripts/stalbridge/verify.py

# Re-run exact Stalbridge pair-coincidence & control similarity calculations
python3 scripts/stalbridge/analysis.py

# Re-run Poole clock-window & 83-record court-series benchmark screening
python3 scripts/stalbridge/poole.py
```
