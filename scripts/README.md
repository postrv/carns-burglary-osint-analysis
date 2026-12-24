# Reproducible Analysis Scripts

All scripts in this repository run completely offline against the staged public data directories (`data/baseline/`, `data/stalbridge/`, and `data/deep_analysis/`). No network calls, API keys, or private files are required.

## Environment Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## 1. Deep Statistical & Geospatial Pipelines (`scripts/deep_analysis/`)

Run directly from the repository root:

```bash
# Forensic Case Linkage (Zero-Leakage Incident-Disjoint CV), Methodological Audit,
# Multivariate Structure (LCA/MCA/Network), and Non-Probabilistic ACH / Search Priorities
python3 scripts/deep_analysis/case_linkage.py

# Spatiotemporal Forensics (Road-Network Corridor Distances, Multi-Scale Knox/Scan Tests,
# Clock-Window Alignment, Police.uk Denominator Normalization & Temporal Changepoints)
python3 scripts/deep_analysis/spatial_temporal.py
```

**Outputs written:**
- `results/case_linkage_results.json` and `results/spatial_temporal_results.json`
- 8 publication-grade 300-DPI PNG figures under `figures/`

## 2. Baseline Five-County Register Scripts (`scripts/baseline/`)

- `verify.py` — Runs directly from the repository root to verify `data/baseline/observations.json` (115 rows: 79 Primary, 99 Broad Individual, 1 Reference `DOR-15`), `forces.json`, `supplements.json`, and `towns.txt`:
  ```bash
  python3 scripts/baseline/verify.py
  ```
- `analysis.py` and `database.py` — Original frozen five-county register pipeline scripts. Run from inside `data/baseline/` if you wish to regenerate the baseline `model.json` and SQLite snapshot locally:
  ```bash
  (cd data/baseline && python3 ../../scripts/baseline/analysis.py)
  ```
- `prepare.py` — Preserved verbatim as the historical provenance record showing how `observations.json` was assembled from the county source registers and `towns.txt` (including lines 73–75 audited in `docs/CASE_LINKAGE_AND_ACH_AUDIT.md`). Note that `prepare.py` expects the original raw HTML archive snapshot (`upload/incident-register.html`), which is omitted from the public repository; `data/baseline/observations.json` is the frozen compiled register.

## 3. Stalbridge & Poole Sensitivity Scripts (`scripts/stalbridge/`)

Run directly from the repository root (all three scripts automatically resolve `data/stalbridge/`):

```bash
# Verify exact rational inclusion-exclusion outputs, timing audit & 83-record benchmark checks
python3 scripts/stalbridge/verify.py

# Re-run exact Stalbridge pair-coincidence & control similarity calculations
python3 scripts/stalbridge/analysis.py

# Re-run Poole clock-window & 83-record court-series benchmark screening
python3 scripts/stalbridge/poole.py
```
