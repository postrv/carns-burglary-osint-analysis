# Forensic Case Linkage, Methodological Audit, Multivariate Structure & Structured Investigative Decision Analysis

**Reference Incident:** Al Carns burglary (`DOR-15`, Poole area, Dorset, 22–23 December 2026, Dorset Police ref `DOR-20261223-0165`)  
**Frozen Baseline Corpus:** Five-County Burglary Register ([observations.json](../data/baseline/observations.json); 115 total records: 79 Primary, 99 Broad Individual, 83 Benchmark, 8 Series, 7 Context, 1 Reference; 25 Dec 2021–24 Dec 2026)  
**Reproducible Code & Machine-Readable Outputs:** [case_linkage.py](../scripts/deep_analysis/case_linkage.py) | [case_linkage_results.json](../results/case_linkage_results.json) (`schema_version: 2.0-public-release`)  
**Cross-Module Documentation & Public Data:** Exact WGS84 town-centre/suburb-centroid coordinates ([geocoded_towns.json](../data/deep_analysis/geocoded_towns.json)), quarantined expanded corpus & anonymized sentencing audit ([corpus_expansion_public.json](../data/deep_analysis/corpus_expansion_public.json), [REGIONAL_BURGLARY_OSINT.md](REGIONAL_BURGLARY_OSINT.md)), calibrated forensic identification ([artifact_signatures_public.json](../data/deep_analysis/artifact_signatures_public.json), [ARTIFACT_IDENTIFICATION_GUIDE.md](ARTIFACT_IDENTIFICATION_GUIDE.md)), recovery & monitoring typology ([RECOVERY_TYPOLOGY_AND_MONITORING_SPEC.md](RECOVERY_TYPOLOGY_AND_MONITORING_SPEC.md)), and ethical redactions ([PRIVACY_AND_ETHICS.md](PRIVACY_AND_ETHICS.md)).

> **Forensic Statistical & Evidential Discipline Notice (Peer-Reviewed Open-Release Standard):**  
> 1. Pairwise case-linkage scores, log-likelihood ratios (LLRs), latent-class memberships, and network communities quantify *comparative similarity* among public appeals. They **never** establish common authorship, offender identity, or investigative proof.  
> 2. Only **7 labelled links across 3 court series** (Benchmark) and **8 labelled links across 4 series** (Extended) exist in the dataset; all remaining pairs have unknown linkage status. Linkage scores support **exploratory investigative triage ranking only**, NOT calibrated linkage probabilities.  
> 3. **Zero-Leakage Validation:** All linkage validation metrics below are computed under strict **Zero-Leakage Incident-Disjoint Cross-Validation** (`0.0%` training/calibration pair overlap across the full pair matrix; `0.0%` training/calibration incident overlap in both-endpoints-disjoint evaluation; 50 repeated stratified splits), with incident- and series-level cluster-bootstrap 95% CIs.  
> 4. **No Speculative Motive Probabilities or Synthetic Budget Shares:** Public press summaries cannot support defensible numerical probabilities for offender motive or synthetic search-budget percentages. Section 5 provides a **Non-Probabilistic Structured ACH Diagnostic Matrix**, a formal **Assumption-Sensitivity Audit** proving why numerical motive percentages fail audit, and a **Qualitative Time-Phased Lawful Search Priority Matrix**.  
> 5. **Strict Frozen Separation, Privacy & Escalation:** All frozen baseline outputs (`115 / 79 Primary / 99 Broad / 83 Benchmark`) are strictly quarantined from the expanded-corpus sensitivity pass. Personal service numbers, third-party marketplace listings/seller handles, and individual defendant names are withheld from this open repository per [PRIVACY_AND_ETHICS.md](PRIVACY_AND_ETHICS.md). All operational leads escalate solely to **Dorset Police (`101`, ref `DOR-20261223-0165`)** or **Crimestoppers (`0800 555 111`)**.

---

## Executive Summary

1. **Methodological Audit of Existing Scripts:** All published baseline permutation outputs from [analysis.py](../scripts/baseline/analysis.py) (reproducible locally against [observations.json](../data/baseline/observations.json)) and all saved outputs in [stalbridge/results.json](../data/stalbridge/results.json) and [stalbridge/poole-results.json](../data/stalbridge/poole-results.json) reproduce **100% identically**. Four structural findings govern interpretation of the baseline register:
   - **Ascertainment / Denominator Imbalance:** Relative to five-year official police-force burglary volumes ([forces.json](../data/baseline/forces.json)), Primary capture rates span a **14.1-fold** range across the five police force areas ($\chi^2 = 37.08, \text{df}=4, p = 1.73 \times 10^{-7}$; **7.05-fold** after boundary adjustment excluding estimated Bristol/Cornwall/IoW shares, $p = 0.0026$) and **26.3-fold in 2026 alone** (Dorset `3.43` vs. Avon & Somerset `0.13` per 1,000 recorded burglaries; $p = 2.30 \times 10^{-5}$). Unweighted regional density maps reflect police appeal-publication and capture rates as much as underlying burglary volume.
   - **Stalbridge Multi-Question Sensitivity Scan:** Different probability questions yield sharply different tail probabilities for `DOR-08`/`DOR-14` (`safe / taken` + `jewellery`): pre-specified fixed pair in All Dorset ($p = 0.0143$) or Primary ($0.0214$), single-bundle `safe + jewellery` same-town $\le 90$-day scan within county ($0.0887$) or county×year (`3/14 = 0.2143`), any non-ubiquitous trait pair ($M = 17$, count $\le 15$) same-town $\le 90$ d ($p = 0.4551$), any trait pair ($M = 18$, count $\ge 2$) same-town $\le 90$ d ($p = 0.9390$), and any non-ubiquitous trait pair within $20\text{–}30\text{ km}$ and $\le 90$ d ($p = 0.9713\text{–}0.9972$). Because each calculation answers a **distinct statistical question**, p-values are presented side by side without dividing them; collectively they confirm the Stalbridge overlap is unremarkable once multi-trait regional scanning is acknowledged.
   - **Coding Regex Defect vs. Ambiguity (`prepare.py` lines 73–75):** The shared negative filter (`no report of|nothing taken|no .*?jewellery|\bjewellery box\b`) is evaluated across all five text-mined traits simultaneously. This creates a **clear coding defect** on **`DOR-07`** (suppressing reported `forced entry` due to `"No report of"`) and on **`DEV-05` / `DOR-H01`** (suppressing explicit jewellery items due to `"jewellery box"`), distinct from **`HAM-H30`** (*"A watch and a jewellery box were reported missing"*), where a jewellery box alone does **not** establish jewellery theft. Applying the 7-row `stalbridge/analysis.py` jewellery patch alters **13.5% (415 / 3,081)** of Primary pair Jaccard scores (mean shift `+0.160`) and shifts `watch × jewellery` from Fisher $p = 0.174$ (OR `1.94`) to $p = 0.0091$ (OR `3.73`).
   - **Town-Proxy Quantization:** Replacing [analysis.py](../scripts/baseline/analysis.py)'s 10 km rounded grid with exact WGS84 town-centre/suburb-centroid Haversine distances adds `+1` observed pair in all five cohorts (Primary `15 → 16`, $p = 0.6283 \to 0.4301$; Broad `17 → 18`, $p = 0.5812 \to 0.4109$), confirming `analysis.py`'s null conclusion is robust to grid quantization (while noting town centroids remain geographic proxies, not street addresses).

2. **Zero-Leakage Incident-Disjoint Case Linkage Validation & Operational Window Compression:**
   - Holding out both complete labelled series and stratified background incidents (`0.0%` training/calibration pair overlap across all `3,403` Benchmark / `5,356` Extended pairs; `0.0%` incident overlap in both-disjoint splits; 50 repeats) reproduces exact independent Time-only benchmarks (`All / ≤180 d / ≤90 d`: **`0.973 / 0.845 / 0.699`** Benchmark; **`0.974 / 0.860 / 0.732`** Extended) and exposes how sharply discrimination compresses inside plausible triage windows:
     * **All Pairs (5-year span):** `Combined Bayes Factor LLR` achieves 50-repeat zero-leakage **`AUC = 0.9866`** (`Both-Disjoint 0.9871`), **`PR-AUC = 0.1851`**, **`Hits@10 = 1.89 / 7` (`P@10 = 18.9%`)**, **`Hits@25 = 3.59 / 7`** on Benchmark — and **`AUC = 0.9890`** (`Both-Disjoint 0.9899`), **`PR-AUC = 0.1533`**, **`Hits@10 = 1.43 / 8`** on Extended.
     * **Plausible `≤ 90-Day` Operational Triage Window (`315` Benchmark / `526` Extended pairs):** `Time Only` drops to **`AUC = 0.6990`** (`Hits@10 = 0.0 / 7`) on Benchmark and **`0.7319`** (`0.0 / 8`) on Extended; `Combined Bayes Factor LLR` drops to **`AUC = 0.8785`** (`Both-Disjoint 0.8796`, **`PR-AUC = 0.1972`**, **`Hits@10 = 2.03 / 7`**, **`Hits@25 = 3.75 / 7`**) on Benchmark and **`0.8977`** (`Both-Disjoint 0.9040`, **`Hits@10 = 1.43 / 8`**) on Extended. Notably, inside `≤ 90 days` on local Benchmark series, **simple `Space Only` ranking (`AUC = 0.8697`, `PR-AUC = 0.2966`, `Hits@10 = 4.00 / 7`, `Hits@25 = 5.00 / 7`) outperforms fitted multivariate models on Top-10 hit rate**, whereas the combined model retains superior ranking when the 158 km travelling `TS` series is included (`0.898` vs. `0.786`).
     * **Behavioral Domains:** `MO Only` carries **zero positive linkage signal** (`AUC = 0.476–0.482`, `Hits@10 = 0`; 0/8 confirmed linked pairs share press-reported MO); `Property Only` is weak (`AUC = 0.621–0.634`); `Same Premises Type Only` (`Home–Home`, etc.) achieves `AUC = 0.745–0.783` with negligible Top-10 precision (`P@10 ≤ 4.4%`).

3. **`DOR-15` Hybrid Archetype Status & Documented Sentencing Context:**
   - Primary co-occurrence proves `watch / taken` and `safe / taken` are strongly negatively associated (`OR = 0.04, BH-FDR q < 0.0001`), and `0 / 48` Primary watch thefts report `window damage` (`OR = 0.06, p = 0.021, q = 0.144`) or an `angle grinder` (`0 / 54` Primary Homes). Under EM Latent Class Analysis (`K=2` BIC `762.9`, `K=3` AIC `697.5`, entropy `0.962`) and MCA (`96.4%` Benzécri Dim 1–2), `DOR-15` sits as a **structural boundary hybrid** whose class membership flips sharply across missing-detail scenarios (`90.5%` Class 1 under `S0`, flipping to `91.9%` Class 3 under `S1b` +safe attack or `72.4%` Class 2 under `S1c` +safe removal, with wide bootstrap CIs `~[0.01, 0.99]`).
   - Under `S4` fine-grained watch/medal specificity, top frozen individual comparisons are **`DOR-H11`** (Winterborne Houghton, Aug 2023 — *Breitling SAS 138 Seawolf*, `#1`, open), `DEV-H08` (`#2`), `DOR-H17` (`#3`), `HAM-H28` (`#4`), and `DOR-H15` (`#5`), while `DOR-H18` (non-military harp medals + Omega) drops to `#11`. Public court reporting documents custodial sentences imposed prior to December 2026 in `HAM-01`, `DEV-H08/DEV-H09` (`PY`), `PL` (`DOR-01/03/04`), and `TS` (`DEV-01/HAM-04`) — **noting explicitly that public sentencing reports do not independently verify later individual whereabouts (which remain strictly for Dorset Police PNC verification) or exclude associates**. Open comparisons (`DOR-H11`, `DOR-H18`, `DOR-08/14`, `DOR-10/11`, plus quarantined expansion parallels `EXP-OXF-01` and `EXP-DOR-01`) remain unlinked descriptive parallels only.

4. **Non-Probabilistic Structured ACH, Assumption-Sensitivity Audit & Qualitative Lawful Search Priorities:**
   - **Assumption-Sensitivity Audit (reproducing independent peer-review sensitivity checks exactly):** Removing a single unestimable term (`E4` angle-grinder ratio `0.38 / 0.035`, impossible to estimate from `0 / 54` mentions) from an illustrative `10/35/55` hand-weighted calculation drops `H2` from **`93.7%` to `72.4%` (`−21.3 pp`)**; halving overlapping log-weights drops `H2` to **`75.4%` (`−18.3 pp`)**; doing both drops it to **`54.5%` (`−39.2 pp`)**. Because public press facts alone cannot separate `H1` / `H2` / `H3` numerically, Section 5.1 specifies the **5 police-only scene discriminators (`U1–U5`)** required for genuine investigative discrimination.
   - **Qualitative Search Priorities (Zero Invented Budget Percentages):** Grounded strictly in verified forensic asset differences (only publicly gazetted `CIIIR` DSO `20 24`, inverted GSM 1962 clasps, standard-spec silver estimates with zero physical assays, conditional Crimestoppers offer *up to £50,000*, Omega `2539.80` swappable caseback vs. bespoke Bremont `S500`, and Watch Register 2025 conditional location horizons `35% 0–6m / 15% 6–12m / 50% >12m`), Section 5.3 sets out a clean **P0–P3 Qualitative Time-Phased Priority Matrix** retaining continuous official registry alerts (`P0`), immediate local discard/reward vigilance (`P0 → P1`), 3-hourly UK marketplace/auction monitoring (`P1`), and sustained international watch/caseback-swap tracking (`P1 → P0`).

---

## 1. Methodological Audit of Existing Statistical Pipeline

### 1.1 Exact Reproducibility Verification & Town-Proxy Quantization Sensitivity
We independently verified the core statistical computations of [analysis.py](../scripts/baseline/analysis.py), [stalbridge/analysis.py](../scripts/stalbridge/analysis.py), and [stalbridge/poole.py](../scripts/stalbridge/poole.py) in read-only memory against the frozen baseline datasets:

| Existing Script & Saved Output | Verification Scope | Exact Match? | Grid-10 km vs. Exact Town-Centre Haversine (`null(rows)`) |
|---|---|---|---|
| [analysis.py](../scripts/baseline/analysis.py) (reproducible from [observations.json](../data/baseline/observations.json)) | All 5 cohorts (`Primary=79`, `Police=48`, `OneSrc=77`, `Homes=54`, `Broad=99`), exact `obs`, `mean`, 95% band, `upper` $p$ (`seed=241226`, $N=9,999$) | **100% Exact** | Exact WGS84 town-centre Haversine adds **`+1` observed pair** in every cohort: Primary `15→16` ($p=0.6283\to 0.4301$), Police `14→15` ($p=0.1757\to 0.1035$), One-per-source `14→15` ($p=0.4297\to 0.2614$), Homes `15→16` ($p=0.3451\to 0.2002$), Broad `17→18` ($p=0.5812\to 0.4109$). |
| [stalbridge/analysis.py](../scripts/stalbridge/analysis.py) → [results.json](../data/stalbridge/results.json) | Exact rational inclusion-exclusion (`3/14` county×year & Dorset 2026; `34327239/287848271` pooled), fixed-pair tests, Clopper-Pearson annual ratio | **100% Exact** | Uses exact town-name equality rather than spatial distance. |
| [stalbridge/poole.py](../scripts/stalbridge/poole.py) → [poole-results.json](../data/stalbridge/poole-results.json) | 83-record benchmark (`3,403` pairs), 7 confirmed court pairs, Two-route screen (`7/7` retrieved in `80` candidates) | **100% Exact** | Town-equality rules unaffected; note all coordinates are town/suburb proxies, not street addresses. |

### 1.2 Stalbridge Pair Test: Multi-Question Sensitivity Scan
In [stalbridge/analysis.py](../scripts/stalbridge/analysis.py), `DOR-08` (20–24 Aug 2026) and `DOR-14` (3 Nov 2026) in Stalbridge share `safe / taken` + `jewellery` (`SJ`) within 71–75 days. The table below juxtaposes exact conditional probabilities and 30,000-permutation multi-trait scan probabilities across **distinct statistical questions** (note: p-values across distinct hypotheses are intentionally **not** divided into a scalar ratio):

| Distinct Statistical Question (Primary $N=79$, Patched Traits) | Conditioning Stratum | Eligible Edges | Tail Probability $p$ |
|---|---|---:|---:|
| Pre-specified fixed pair (`DOR-08` & `DOR-14`) both `SJ` | All Dorset ($N=21$) | 1 | `0.0143` (`1/70`) |
| Pre-specified fixed pair (`DOR-08` & `DOR-14`) both `SJ` | All Primary ($N=79$) | 1 | `0.0214` (`22/1027`) |
| Single bundle (`SJ`) hit among any same-town $\le 90$ d pair | Within County | 6 | `0.0887` |
| Single bundle (`SJ`) hit among any same-town $\le 90$ d pair (`stalbridge/analysis.py`) | Within County × Year | 6 | **`0.2143`** (`3/14`) |
| Any rare trait pair ($\le 12$ / $\le 15$ occurrences) hit, same-town $\le 90$ d | Within County | 6 | `0.2881` / `0.2914` |
| **Any non-ubiquitous trait pair ($M=17$, count $\le 15$) hit, same-town $\le 90$ d** | **Within County × Year** | **6** | **`0.4551`** |
| `stalbridge/analysis.py` 3-bundle check (`{safe, watch, medal} + jewellery`), same-town $\le 90$ d | Within County × Year | 6 | `0.9345` (`157/168`) |
| **Any trait pair ($M=18$, count $\ge 2$) hit, same-town $\le 90$ d** | **Within County × Year** | **6** | **`0.9390`** |
| Any non-ubiquitous trait pair ($M=17$) hit, $\le 20\text{ km}$ & $\le 90$ d | Within County × Year | 29 | **`0.9713`** (`SJ` alone `0.5661`) |
| Any non-ubiquitous trait pair ($M=17$) hit, $\le 30\text{ km}$ & $\le 90$ d | Within County × Year | 43 | **`0.9972`** (`SJ` alone `0.8057`) |

**Interpretation:** Once the question shifts from *"what is the chance this pre-named pair matches?"* (`0.0143`) to *"what is the chance at least one same-town $\le 90$-day pair in the five-county register shares some non-ubiquitous pair of traits?"* (`0.4551`–`0.9390`), the observed Stalbridge co-occurrence is fully consistent with chance.

### 1.3 Denominator & Ascertainment Imbalance (`forces.json`)
Comparing sample counts against official recorded burglary totals in [forces.json](../data/baseline/forces.json) (5-year implied volumes scaled via `rates`, plus boundary-adjusted sensitivity removing estimated non-sampled sub-areas: Bristol `~50%` of Avon & Somerset, Cornwall `~33%` of Devon & Cornwall, Isle of Wight `~7%` of Hampshire & IoW):

| Study County | Police Force Area (PFA) | 12m Burg. (to Jun 26) | 5y Est. PFA Burg. | Prim. $N$ | Capture / 1k 5y PFA [95% CI] | Rel. vs. A&S (Raw / Adj.) | 2026 Prim. $N$ | 2026 Capture / 1k | Raw Share vs. True 5y Share (IPW Mult.) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Dorset** | Dorset | 2,333 | 13,376 | 21 | **1.570** `[0.97, 2.40]` | **14.11× / 7.05×** | 8 | **3.43** | `26.6%` vs `12.0%` (`0.45×`) |
| **Wiltshire** | Wiltshire | 1,693 | 9,271 | 11 | **1.187** `[0.59, 2.12]` | **10.66× / 5.33×** | 2 | **1.18** | `13.9%` vs `8.3%` (`0.60×`) |
| **Hampshire** | Hampshire & IoW | 5,663 | 35,394 | 32 | **0.904** `[0.62, 1.28]` | **8.12× / 4.37×** | 3 | **0.53** | `40.5%` vs `31.8%` (`0.78×`) |
| **Devon** | Devon & Cornwall | 3,547 | 17,380 | 11 | **0.633** `[0.32, 1.13]` | **5.69× / 4.24×** | 2 | **0.56** | `13.9%` vs `15.6%` (`1.12×`) |
| **Somerset** | Avon & Somerset | 7,672 | 35,927 | 4 | **0.111** `[0.03, 0.29]` | **1.00× / 1.00×** | 1 | **0.13** | `5.1%` vs `32.3%` (`6.37×`) |

- **Homogeneity Tests:** Uniform ascertainment is strongly rejected: Primary 5y PFA $\chi^2 = 37.08, p = 1.73 \times 10^{-7}$ (`14.1×` max/min); Primary 5y boundary-adjusted $\chi^2 = 16.32, p = 0.0026$ (`7.05×`); Broad 5y PFA $\chi^2 = 39.04, p = 6.83 \times 10^{-8}$; **2026-only Primary vs. 12m PFA** $\chi^2 = 26.66, p = 2.30 \times 10^{-5}$ (`26.3×` Dorset vs. Avon & Somerset). Unweighted KDE surfaces in [analysis.py](../scripts/baseline/analysis.py) therefore conflate police appeal-publication propensity with true crime density.

### 1.4 Coding Regex Audit (`prepare.py` Lines 73–75) & Jewellery Patch Sensitivity
Auditing [prepare.py](../scripts/baseline/prepare.py) **lines 73–75** reveals that a single negative filter (`no report of|nothing taken|no .*?jewellery|\bjewellery box\b`) is shared across all five text-mined traits (`jewellery`, `window damage`, `forced entry`, `cash`, `handbag`). Reviewing each affected record individually separates **clear regex defects** from **defensible coding ambiguity**:
1. **Clear Regex Suppression Defects:**
   - **`DOR-07`** (*"Garage entry forced... No report of a safe or jewellery"*): **`forced entry` wrongly suppressed** solely because `"No report of"` appears in the `detail` field.
   - **`DEV-05`** (*"jewellery box, gold chain, diamond ring and brooch"*) and **`DOR-H01`** (*"jewellery box containing watches, necklaces and rings"*): **`jewellery` wrongly suppressed** solely because `"jewellery box"` appears alongside explicitly stolen jewellery items (remedied by the `stalbridge/analysis.py` 7-row patch).
   - Directional regex misses: **`SOM-H01`** (*"Forced window entry"* misses `window.{0,20}forced`), **`WIL-H04`** (*"Glass heard breaking"*), **`DOR-06`** (*"Door damage with an axe"*), **`HAM-H09`** (*"Patio door damaged"*), and **`DOR-15`** (*"A window was reported smashed"* — lacks token `forced`).
2. **Legitimate Coding Ambiguity (Distinct from `DOR-07`):**
   - **`HAM-H30`** (*"A watch and a jewellery box were reported missing"*): A stolen jewellery box alone does **not** confirm jewellery theft when contents are unreported; leaving `HAM-H30` unpatched is methodologically defensible and should be reviewed independently rather than equated with `DOR-07`.
3. **Quantitative Impact of the 7-Row `stalbridge/analysis.py` Jewellery Patch:** Primary `jewellery` count rises **+17.1%** (`41 → 48 / 79`); **415 / 3,081 Primary pairs (13.47%)** change Jaccard similarity (mean shift `+0.1602`); and `watch / taken × jewellery` shifts from unpatched Fisher $p = 0.174$ (OR `1.94`, $n=28$) to patched $p = 0.0091$ (OR `3.73`, $n=35$).

---

## 2. Zero-Leakage Forensic Case Linkage Validation (Bennell–Canter / Reich–Porter Framework)

### 2.1 Zero-Leakage Incident-Disjoint Cross-Validation Protocol
To prevent background-pair training/calibration overlap, Module 2 enforces **hard zero-leakage assertions** on every fold and repeat:
- **Incident Partitioning:** Complete labelled series (`PL`, `BH`, `FA` in Benchmark $K=3$; `+ TS` in Extended $K=4$) are placed intact into separate folds, and all unlinked background incidents are partitioned stratified by `(county, premises_type)` across the same $K$ folds (`assert len(train_inc & test_inc) == 0`).
- **Strictly In-Fold Fitting & Calibration:** IDF weights, feature scalers, L2 Logistic models, Factorized Bayes KDE densities, and conformal mid-rank null calibration are fitted **strictly on training pairs where neither endpoint lies in fold $k$**.
- **Two Complementary Zero-Leakage Evaluation Modes (50 Repeated Stratified Splits Each):**
  1. **`FullZeroPairLeak` (`0.0%` training/calibration pair overlap, exact cohort denominator):** Every pair $(i, j)$ in the full `3,403` (Benchmark) / `5,356` (Extended) matrix is assigned to exactly one fold that excluded at least one endpoint (`both_test` for intra-fold pairs including 100% of positive links; single owner fold for cross-fold pairs), preserving exact cohort base rates for **Hits@10, Precision@10, Hits@25, and PR-AUC**.
  2. **`BothEndpointsDisjoint` (`0.0%` training/calibration incident overlap):** Evaluates strictly on intra-fold pairs where **neither incident** appeared in training or calibration (`~1,107` Benchmark / `~1,301` Extended pairs across all folds).
- **Operational Comparison Windows:** Every model is evaluated across **(a) All pairs**, **(b) `≤ 180 days`** (midpoint gap), and **(c) `≤ 90 days`** (midpoint gap — where all 7/8 labelled links remain intact while 5-year distant non-matches are removed). The premises-matching indicator is labelled **`"same premises type"`** throughout (matching `Home–Home`, `Business–Business`, etc., rather than identical physical addresses).

![Zero-Leakage Incident-Disjoint Case Linkage Validation: Window Compression, Hits@10 & Pair Non-Independence](../figures/fig_cla_roc_validation.png)

### 2.2 Benchmark Validation Across Plausible Operational Windows (`N = 83`, 7 Court-Linked Pairs Across 3 Series)

| Model | Window (`Pairs`, `Base Rate`) | 50-Rep Zero-Pair-Leak AUC `[5–95%]` | 50-Rep Both-Inc-Disjoint AUC `[5–95%]` | Rep-0 Incident-Cluster 95% CI *(vs Naive Pair CI)* | 50-Rep PR-AUC (AP) | 50-Rep **Hits@10** (**P@10**) | 50-Rep **Hits@25** |
|---|---|---:|---:|---|---:|---:|---:|
| **Combined Bayes Factor LLR** | All (`3,403`, `0.21%`) | **0.9866** `[.984, .989]` | **0.9871** `[.983, .990]` | `[.961, 1.000]` *(`[.974, .997]`)* | **0.1851** | **1.89 / 7** (`18.9%`) | **3.59 / 7** |
| Combined L2 Logistic LLR | All (`3,403`, `0.21%`) | 0.9798 `[.976, .983]` | 0.9811 `[.976, .986]` | `[.956, .999]` *(`[.971, .994]`)* | 0.0899 | 1.08 / 7 (`10.8%`) | 2.02 / 7 |
| Space + Time (L2 Logistic) | All (`3,403`, `0.21%`) | 0.9739 `[.969, .979]` | 0.9748 `[.968, .981]` | `[.946, 1.000]` *(`[.959, .985]`)* | 0.0758 | 1.00 / 7 (`10.0%`) | 1.00 / 7 |
| **Time Only ($-\log(1+t_{\text{mid}})$)** | All (`3,403`, `0.21%`) | **0.9727** *(exact)* | **0.9728** `[.968, .977]` | `[.936, .994]` *(`[.956, .988]`)* | 0.0464 | 0.00 / 7 (`0.0%`) | 1.00 / 7 |
| **Space Only ($-\log(1+d_{\text{km}})$)** | All (`3,403`, `0.21%`) | **0.8915** *(exact)* | **0.8947** `[.890, .899]` | `[.642, .996]` *(`[.776, .993]`)* | 0.0513 | 0.80 / 7 (`8.0%`) | 2.00 / 7 |
| Same Premises Type Only | All (`3,403`, `0.21%`) | 0.7453 *(exact)* | 0.7498 `[.750, .751]` | `[.681, .800]` *(`[.738, .754]`)* | 0.0040 | 0.04 / 7 (`0.4%`) | 0.10 / 7 |
| Property Only (IDF Jaccard) | All (`3,403`, `0.21%`) | 0.6274 `[.616, .640]` | 0.6255 `[.612, .638]` | `[.199, .956]` *(`[.380, .887]`)* | 0.0043 | 0.06 / 7 (`0.6%`) | 0.15 / 7 |
| **MO Only (IDF Jaccard)** | All (`3,403`, `0.21%`) | **0.4791** *(exact)* | **0.4789** `[.476, .481]` | `[.461, .493]` *(`[.476, .482]`)* | **0.0021** | **0.00 / 7** (`0.0%`) | **0.00 / 7** |
| | | | | | | | |
| **Combined Bayes Factor LLR** | `≤ 180 d` (`604`, `1.16%`) | **0.9289** `[.915, .939]` | **0.9307** `[.913, .952]` | `[.802, .999]` *(`[.855, .988]`)* | 0.1870 | 1.89 / 7 (`18.9%`) | 3.59 / 7 |
| **Space Only ($-\log(1+d_{\text{km}})$)** | `≤ 180 d` (`604`, `1.16%`) | 0.8789 *(exact)* | 0.8815 `[.865, .894]` | `[.597, .998]` *(`[.733, .992]`)* | **0.1879** | **2.86 / 7** (`28.6%`) | **4.00 / 7** |
| **Time Only ($-\log(1+t_{\text{mid}})$)** | `≤ 180 d` (`604`, `1.16%`) | **0.8447** *(exact)* | **0.8447** `[.814, .869]` | `[.619, .968]` *(`[.757, .930]`)* | 0.0464 | 0.00 / 7 (`0.0%`) | 1.00 / 7 |
| | | | | | | | |
| **Combined Bayes Factor LLR** | **`≤ 90 d`** (`315`, `2.22%`) | **0.8785** `[.856, .896]` | **0.8796** `[.841, .916]` | `[.688, 1.000]` *(`[.777, .973]`)* | 0.1972 | **2.03 / 7** (`20.3%`) | **3.75 / 7** |
| Combined L2 Logistic LLR | `≤ 90 d` (`315`, `2.22%`) | 0.8283 `[.803, .852]` | 0.8328 `[.790, .877]` | `[.671, .990]` *(`[.751, .944]`)* | 0.1046 | 1.17 / 7 (`11.7%`) | 2.41 / 7 |
| **Space Only ($-\log(1+d_{\text{km}})$)** | **`≤ 90 d`** (`315`, `2.22%`) | **0.8697** *(exact)* | **0.8747** `[.849, .894]` | `[.567, 1.000]` *(`[.727, .992]`)* | **0.2966** | **4.00 / 7** (`40.0%`) | **5.00 / 7** |
| Same Premises Type Only | `≤ 90 d` (`315`, `2.22%`) | 0.7516 *(exact)* | 0.7480 `[.719, .774]` | `[.678, .818]` *(`[.726, .780]`)* | 0.0438 | 0.44 / 7 (`4.4%`) | 1.09 / 7 |
| **Time Only ($-\log(1+t_{\text{mid}})$)** | **`≤ 90 d`** (`315`, `2.22%`) | **0.6990** *(exact)* | **0.7002** `[.636, .735]` | `[.273, .941]` *(`[.507, .859]`)* | 0.0464 | **0.00 / 7** (`0.0%`) | 1.00 / 7 |
| Property Only / MO Only | `≤ 90 d` (`315`, `2.22%`) | `0.6255` / `0.4756` | `0.6211` / `0.4739` | `[.180, .957]` / `[.449, .495]` | `.045` / `.022` | `0.62` / `0.00` | `1.56` / `0.23` |

### 2.3 Extended Cohort (`N = 104`, 8 Linked Pairs Including 158 km `TS`) & Key Triage Lessons

| Model | All Pairs (`5,356`) ZPL / BothDisj AUC (`H@10`, `AP`) | `≤ 180 d` (`1,001`) ZPL / BothDisj AUC (`H@10`, `AP`) | `≤ 90 d` (`526`) ZPL / BothDisj AUC (`H@10`, `H@25`, `AP`) |
|---|---|---|---|
| **Combined Bayes Factor LLR** | **0.9890 / 0.9899** (`1.43/8`, `AP 0.153`) | **0.9413 / 0.9462** (`1.43/8`, `AP 0.154`) | **0.8977 / 0.9040** (`1.43/8`, `3.00/8`, `AP 0.158`) |
| Combined L2 Logistic LLR | 0.9876 / 0.9888 (`1.00/8`, `AP 0.102`) | 0.9361 / 0.9420 (`1.00/8`, `AP 0.103`) | 0.8863 / 0.8941 (`1.00/8`, `2.15/8`, `AP 0.106`) |
| **Space Only ($-\log(1+d_{\text{km}})$)** | 0.7942 / 0.7990 (`0.53/8`, `AP 0.030`) | 0.7881 / 0.7937 (`1.90/8`, `AP 0.109`) | 0.7860 / 0.7905 (**`3.33/8`**, **`4.00/8`**, **`AP 0.192`**) |
| **Time Only ($-\log(1+t_{\text{mid}})$)** | **0.9740 / 0.9745** (`0.00/8`, `AP 0.039`) | **0.8601 / 0.8623** (`0.00/8`, `AP 0.039`) | **0.7319 / 0.7329** (`0.00/8`, `1.00/8`, `AP 0.039`) |
| Same Premises Type / Property / MO | `.770` / `.621` / `.478` | `.781` / `.628` / `.481` | `.783` / `.626` / `.478` |

**Four Operational Takeaways for Investigators:**
1. **All-Pairs AUC (`0.973–0.989`) Overstates Practical Triage Ease:** Across 5 years of data, separating links 3–66 days apart from background pairs 1–5 years apart is easy. Inside a realistic **`≤ 90-day` comparison window**, Time-only AUC falls to **`0.699–0.732`** (`0/7` and `0/8` in Top 10), and even the best Combined Bayes Factor LLR averages only **`2.0 / 7` (`P@10 = 20%`)** in Benchmark and **`1.4 / 8` (`P@10 = 14%`)** in Extended — proving automated scores are strictly **exploratory triage aids**, not proof or calibrated probabilities.
2. **Simple Spatial Proximity Inside `≤ 90 d` Rivals Fitted Models on Local Series:** Inside `≤ 90 d`, ranking by distance alone puts **`4.0 / 7` (`40%` Precision@10)** and **`5.0 / 7` in Top-25** (`PR-AUC = 0.297`) on Benchmark, because 4 of 7 court links are same-town (`0 km`). Combining Time + Space + Property beats Space-only primarily when long-range travelling crews (`TS` 158 km, `BH` 54 km) enter the pool (`0.898` vs. `0.786` in Extended `≤ 90 d`).
3. **Zero Press-Appeal MO Signal:** `MO Only` scores below random (`AUC = 0.476–0.482`, `Hits@10 = 0`) because **0 of 8** confirmed linked pairs share press-reported MO traits (`forced entry`, `window damage`, `grinder`). Police internal crime reports (unavailable in public appeals) are essential for behavioral MO linkage.
4. **Pair Non-Independence Audit:** Incident-cluster 95% CIs are **1.5×–7.5× wider** than invalid naive pair-level CIs (e.g., `Space Only ≤ 90 d` Benchmark: `[0.567, 1.000]` cluster vs. `[0.727, 0.992]` naive; `Same Premises Type Only` All: `[0.681, 0.800]` cluster vs. `[0.738, 0.754]` naive).

### 2.4 Highest-Scoring Unexplained Pairs & Poole / Stalbridge Audits
Across the 3,396 unlabelled Benchmark pairs, the top triage-ranked unexplained pairs separate into cross-domain comparisons (`DOR-10/DOR-11` West Moors `LLR +5.62`, Solent Nov–Dec 2022 handbag/watch group `HAM-H08/H10/H11/H12` `+4.51` to `+4.96`, `DOR-08/DOR-14` Stalbridge `+4.31`) versus common watch/jewellery-only pairs (`HAM-H21/H23` `+4.94`, `DOR-H12` Poole 1 day before `BH` `DOR-H13` `+4.28`). Beyond the `PL` court series (`DOR-01/03/04`), no unexplained 2026 Poole pair reaches confirmed-series LLR levels.

---

## 3. Deep Probabilistic Profile & Missing-Detail Sensitivity for `DOR-15` (Al Carns)

Scoring `DOR-15` (Poole area, 22–23 Dec 2026; `watch / taken`, `medal / taken`, `grinder / use reported, purpose unclear`, `window damage`, Home) against all **99 historical individual incidents** demonstrates why spatiotemporal recency must be separated from fine-grained behavioral specificity.

![DOR-15 Comparative Profiling, Missing-Detail Stress Tests, MNAR Omission & LCA Posteriors](../figures/fig_dor15_profile_sensitivity.png)

### 3.1 Missing-Detail & Reporting-Censoring Stress Tests (`S0`–`S4`)

| Historical Case (Locality, Date) | $d$ (km) | $t_{\text{mid}}$ (d) | Comb. Score (`S0g`) `[Rank]` | Beh. `S0` Exact | Beh. `S0g` GrindTag | Beh. `S1a/b` Safe+Grind | Beh. `S1c` +SafeTak | Beh. `S2` EntryGr | Beh. **`S4` FineSpec** | Public Sentencing Status ([OSINT Audit](REGIONAL_BURGLARY_OSINT.md)) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`DOR-H11`** (Winterborne Houghton, Aug '23) | 24.7 | 1,226 | `-6.67` `[#47]` | `#23` | `#28` | `#31/#33` | `#51` | `#43` | **`#1`** | Open (*Breitling SAS 138 Seawolf*) |
| **`DEV-H08`** (Plymouth, Nov '25) | 157.3 | 414 | `-3.83` `[#19]` | `#2` | `#7` | `#10/#7` | `#12` | `#4` | **`#2`** | **Sentenced May 2026 (7y 6m)*** |
| **`DOR-H17`** (Blandford Forum, May '25) | 20.1 | 588 | `-5.06` `[#26]` | `#4` | `#9` | `#12/#12` | `#14` | `#11` | **`#3`** | Open (RBL WWI medals) |
| **`HAM-H28`** (Lee-on-the-Solent, Nov '24) | 56.2 | 775 | `-5.88` `[#42]` | `#5` | `#11` | `#14/#16` | `#15` | `#13` | **`#4`** | Open (2 war medals) |
| **`DOR-H15`** (Weymouth, Mar '25) | 35.3 | 640 | `-6.05` `[#43]` | `#24` | `#29` | `#32/#34` | `#52` | `#44` | **`#5`** | Open (*Omega Speedmaster*) |
| **`DOR-14`** (Stalbridge, Nov '26) | 38.7 | 50 | **`+1.45`** `[#1]` | `#8` | `#13` | `#16/#18` | **`#2`** | `#15` | `#8` | Open (window + safe + dusk van) |
| **`DOR-07`** (Poole · Penn Hill, Aug '26) | 4.0 | 124 | **`+1.41`** `[#2]` | `#65` | **`#1`** | `#2/#2` | `#3` | `#6` | `#10` | Open (garage bike grinder; low match) |
| **`DOR-H18`** (Stalbridge, Dec '25) | 38.7 | 375 | `-3.03` `[#15]` | **`#1`** | `#5` | `#8/#6` | `#10` | `#9` | `#11` | Open (non-mil. harp medals + Omega) |
| **`DEV-H05`** (Combe Martin, Sep '24) | 153.6 | 838 | `-8.09` `[#75]` | `#87` | `#6` | **`#1/#1`** | `#11` | `#5` | `#17` | Open (commercial safe grinder) |
| **`DEV-H04`** (Puddington, Jul '24) | 119.2 | 893 | `-8.45` `[#86]` | `#89` | `#3` | `#4/#3` | `#5` | **`#1`** | `#15` | Open (yard/shed entry grinder) |
| **`DOR-11`** (West Moors, Oct '26) | 13.8 | 77 | **`+0.86`** `[#4]` | `#42` | `#47` | `#50/#52` | `#69` | `#61` | `#29` | Open (`WM` residential watch/cash) |

*\*Caveat on Public Sentencing Reports: Public court reports document pre-December 2026 custodial sentences in `HAM-01` (4y 2m, Aug 2026), `DEV-H08/DEV-H09` (7y 6m, May 2026), `PL` (`DOR-01/03/04`; 5y 6m, Nov 2026), and `TS` (`DEV-01/HAM-04`; 49y combined across 6 defendants, Jul 2026). Sentencing reports alone do not independently verify an individual's later whereabouts (appeals, remand credit, licence, or associates require Dorset Police PNC verification).*

- **Stress-Test Findings:** (1) Under `S4` fine specificity (stripping negated clauses), **`DOR-H11`** (*Breitling SAS 138 Seawolf*, 24.7 km) ranks `#1` (`IDF = 0.324`), while `DOR-H18` drops from `#1` (`S0`) to `#11` (non-military harp medals). (2) Adding a hypothetical safe (`S1a/b/c`) shifts top behavioral ranks dramatically (`DEV-H05` `#1` under `S1a/b`; `DOR-14` `#2` under `S1c`). (3) Under `S3` MNAR omission (55% unreported MO across 4,000 draws), no single case stably holds `#1` (`DOR-H18` and `DEV-H08` tie at median rank `#5 [1–8]`).
- **Quarantined Expanded-Corpus Sensitivity ([corpus_expansion_public.json](../data/deep_analysis/corpus_expansion_public.json), 20 new records scored):** Highest fine-grained parallels (unlinked, descriptive only) are **`EXP-OXF-01`** (Broadwell, Oxfordshire, 11 Nov 2025, 115.7 km geodesic / 177.95 km road; `fine IDF = 0.308`, modern veteran medals + rear-window smash), **`EXP-DOR-01`** (Ferndown, Dorset, Jun 2026, 11.5 km geodesic / 15.72 km road; `fine IDF = 0.163`, residential medals), and **`EXP-DOR-08`** (Poole · Canford Cliffs, Jun 2026, 4.6 km; `fine IDF = 0.145`, window damage), alongside **`EXP-SUR-01`** (Esher, Surrey, Nov–Dec 2024; documented OCG conviction showing travelling residential watch crews carrying cordless angle grinders).

---

## 4. Multivariate Trait Structure, Latent Archetypes & Zero-Leakage Incident Network

![Trait Co-Occurrence Matrix, Multiple Correspondence Analysis, and Zero-Pair-Leakage CLA Network](../figures/fig_trait_network_archetypes.png)

### 4.1 Exact 2×2 Trait Co-Occurrence Matrix (Primary $N=79$, BH-FDR Corrected)
1. **`Watch taken × Safe removed`:** $n_{11}=3$, Log-OR **`−3.14`** (`OR = 0.04`, Fisher $p = 1.1 \times 10^{-7}$, **$q < 0.0001$**) — watch thefts and safe removals form strongly separated archetypes.
2. **`Watch taken × Home premises`:** $n_{11}=41$, Log-OR **`+2.03`** (`OR = 7.58`, $p = 0.00013$, **$q = 0.0036$**).
3. **`Safe attempt/contents × Home premises`:** $n_{11}=1$, Log-OR `−2.48` (`OR = 0.08`, $p = 0.0035$, $q = 0.0635$).
4. **`Safe removed × Window damage`:** $n_{11}=4$, Log-OR `+3.26` (`OR = 26.08`, $p = 0.0059$, $q = 0.0810$); **`Watch taken × Window damage`:** $n_{11}=0$, Log-OR `−2.76` (`OR = 0.06`, $p = 0.0209$, $q = 0.1440$).
5. **`Watch taken × Jewellery`:** $n_{11}=35$, Log-OR `+1.28` (`OR = 3.60`, $p = 0.0091$, $q = 0.1005$).

### 4.2 Latent Class Analysis (EM Bernoulli Mixture) & Multiple Correspondence Analysis (MCA)
- **Model Selection (Primary $N=79$, confirmed on Broad $N=99$):** BIC selects **$K=2$** (`BIC = 762.92`, entropy `0.970`); AIC selects **$K=3$** (`AIC = 697.48`, `BIC = 780.41`, entropy `0.962`), decomposing incidents into:
  * **Class 1 (`n=51`, $\pi=0.632$) — Residential Portable-Valuables (Watch/Jewellery):** `watch=0.93`, `Home=0.86`, `jewellery=0.73`, `window_damage=0.004`, `grinder=0.004`.
  * **Class 2 (`n=20`, $\pi=0.257$) — Safe-Removal Burglaries (Home/Commercial):** `safe_taken=0.99`, `Home=0.51`, `jewellery=0.50`, `window_damage=0.20`, `watch=0.03`.
  * **Class 3 (`n=8`, $\pi=0.111$) — Non-Home Safe-Attack / Grinder Specialist:** `safe_other=0.73`, `grinder=0.26`, `Home=0.04`, `watch=0.03`.
- **`DOR-15` Hybrid Outlier Status (400 Hungarian-Aligned Bootstrap Resamples):** Under `K=3`, `DOR-15 (S0)` projects **90.5% Class 1** (`95% CI [0.007, 0.998]`), flipping to **91.9% Class 3** (`[0.030, 1.000]`) under `S1b` (+safe attack) and **72.4% Class 2** (`[0.086, 0.998]`) under `S1c` (+safe removed); under `K=2`, `S0` already assigns **79.9% Class 2** (`[0.006, 0.986]`). MCA Dim 1–2 capture **96.4% Benzécri-adjusted inertia** (`80.6% + 15.8%`; Greenacre `57.5% + 11.3%`), placing `DOR-15 (S0)` at `(-0.52, +0.47)` in the structural boundary gap between residential watch/medal thefts and heavy-tool/window-breach safe attacks.

### 4.3 Multilayer Incident Similarity Network (Zero-Pair-Leakage OOF Edges)
- **Layer 1 (Behavioral, `IDF ≥ 0.45`):** 540 edges, 22-core, `Q = 0.571`, court `ARI = 0.200`, `NMI = 0.493` (fragments `PL`, `FA`, `ST`, `HA`).
- **Layer 2 (Spatiotemporal, `≤ 35 km, ≤ 90 d`):** 57 edges, 4-core, `Q = 0.877`, court `ARI = 0.790`, `NMI = 0.901`.
- **Layer 3 (Zero-Pair-Leakage OOF Combined CLA, Top 120 edges):** 123 edges, 4-core, **`Q = 0.811`**, **`ARI = 0.790`**, **`NMI = 0.901`**, unifying `PL`, `FA`, `ST`, and `WM` (`cohesion = 1.00`) while splitting `BH` along its 54 km cross-county jump (`cohesion = 0.33`). `DOR-15`'s direct triage neighbors are strictly recency-driven (`DOR-14`, `DOR-11`, `DOR-10`).

---

## 5. Structured ACH Diagnostic Matrix, Assumption-Sensitivity Audit & Qualitative Lawful Search Priorities

![Structured ACH Diagnostic Matrix, Assumption-Sensitivity Audit & Qualitative Lawful Search Priorities](../figures/fig_bayesian_ach_search_allocation.png)

### 5.1 Non-Probabilistic Structured ACH Diagnostic Matrix (Offender Selection / Intent)
Rather than assigning unidentifiable subjective probabilities to offender motive from press summaries, we evaluate the three competing hypotheses qualitatively across **7 observable public facts (`E1–E7`)** and **5 non-public police-only scene discriminators (`U1–U5`)**:

| Code | Evidence / Investigative Question | `H1`: Specific Medal/Watch Foreknowledge | `H2`: Targeted High-Value/Absent Home + Opportunistic Medals | `H3`: General Opportunistic Residential Burglary | Analytical Note |
|---|---|---|---|---|---|
| `E1` | Pre-Christmas 18 h 15 m window (22–23 Dec, 16:00–10:15) | Consistent | Consistent | Consistent | Descriptive window; cannot establish entry time or intent. |
| `E2` | Poole residential locality | Consistent | Consistent | Consistent | Non-discriminating regional baseline. |
| `E3` | Smashed window reported | Ambiguous | Consistent | Consistent | Standard noisy entry; does not rule out H1. |
| `E4` | Angle grinder described (`0/54` Primary Home press summaries) | Consistent | Consistent | **In Tension** | Prepared tool carriage (also seen in watch OCG `EXP-SUR-01`); `0/54` press summaries cannot estimate a numerical likelihood ratio. |
| `E5` | Ransacked / extensive interior search | Ambiguous | Consistent | Consistent | Overlaps with entry/equipment; fits broad search for valuables. |
| `E6` | 11 military medals + 2 engraved SBS watches taken | Consistent | Consistent | Ambiguous | Expected under H1/H2; possible under H3 if co-located. |
| `E7` | Birmingham MP residing in Poole (low public address exposure) | **In Tension** | Consistent | Consistent | Raises bar for external medal targeting absent local/insider awareness. |
| **`U1`** | *Police-Only:* Were non-medal valuables (jewellery/cash/tech) left untouched? | **Key Test (+ if untouched)** | **Key Test (+ if also taken)** | **Key Test (+ if also taken)** | Strongest scene-inventory test of specific-item targeting vs. general sweep. |
| **`U2`** | *Police-Only:* What was the angle grinder actually used on (heavy safe vs. entry)? | **Key Test** | **Key Test (+ if safe cut)** | **Key Test (− if safe cut)** | Resolves safe-targeted equipment vs. entry defeat. |
| **`U3`** | *Police-Only:* CCTV / ANPR / doorbell: direct arrival vs. multi-house prowling? | **Key Test (+ if direct)** | **Key Test** | **Key Test (+ if prowling)** | Directly distinguishes pre-selected premises from street-level opportunism. |
| **`U4`** | *Police-Only:* Storage concealment (hidden vault vs. open bedroom/display)? | **Key Test (+ if concealed)** | **Key Test** | **Key Test (+ if open)** | Locating concealed storage without wide search informs H1 vs. H2. |
| **`U5`** | *Police-Only:* Were nearby Poole homes burgled/attempted the same night? | **Key Test (− if spree)** | **Key Test (+ if multi-target)** | **Key Test (+ if spree)** | Same-night neighbouring offences weigh against single-victim targeting. |

### 5.2 Formal Assumption-Sensitivity Audit (Why Subjective Motive Percentages Fail Audit)
Independent peer-review sensitivity checks demonstrated — and we reproduce identically below — why attaching numerical percentages to offender motive from public press summaries is scientifically invalid:

| Prior Specification (`H1 / H2 / H3`) | Unadjusted Hand Weights (`H2`) | **Omit Unestimable `E4` Grinder** (`H2`) | **Halve Overlapping Log-Weights** (`H2`) | **Omit `E4` + Halve Weights** (`H2`) | Total `H2` Swing |
|---|---:|---:|---:|---:|---:|
| `10 / 35 / 55` | `93.7%` | **`72.4%`** (`−21.3 pp`) | **`75.4%`** (`−18.3 pp`) | **`54.5%`** (`−39.2 pp`) | **39.2 pp** |
| `25 / 45 / 30` | `92.4%` | **`82.8%`** (`−9.6 pp`) | **`77.5%`** (`−14.9 pp`) | **`66.9%`** (`−25.5 pp`) | **25.5 pp** |
| `33.3 / 33.3 / 33.3` | `87.5%` | **`75.3%`** (`−12.2 pp`) | **`66.9%`** (`−20.6 pp`) | **`55.7%`** (`−31.8 pp`) | **31.8 pp** |

Because (a) `0/54` press mentions of an angle grinder cannot estimate an `11×` (`0.38/0.035`) likelihood ratio, and (b) equipment, forced entry, and searching are non-independent, **any headline motive percentage is simply an artifact of hand-assigned assumptions** and carries zero operational or evidential weight.

### 5.3 Qualitative Time-Phased Lawful Search Priority Matrix (Zero Invented Budget Percentages)
Replacing synthetic search-budget shares with a transparent **qualitative operational tier matrix (`P0–P3`)** grounded strictly in documented evidence and explicit caveats:

**Documented Evidentiary Foundation & Caveats:**
- **Asset Class A (11 Military Medals):** Carns' 31 Dec 2024 DSO (`64608/N42`, split `20 24` date on lower suspension bar, distinct from a second-award gold bar per MOD guidance) is the **only publicly gazetted King Charles III (`CIIIR`, Tudor Crown) DSO to date** (`8 Sep 2022–24 Dec 2026`, corroborated by Forces News as the first awarded with the King's cypher — while noting Gazette counts alone cannot exclude undisclosed awards, unissued Mint/Chancery stock, or replicas). Any genuine `CIIIR` DSO surfacing on the market is an immediate priority escalation trigger. Standard-specification estimates indicate `0 g` solid gold and modest silver content across the 8 silver/silver-gilt medals (`~221–252 g` estimated fine Ag; **no physical weights or assays of Carns' specific items exist**); 4 pieces (OBE + 3 Royal medals) are officially unnamed. The victim's personal officer service number is withheld from this open repository under [PRIVACY_AND_ETHICS.md](PRIVACY_AND_ETHICS.md) and restricted strictly to law-enforcement and private trade-registry use.
- **Asset Class B (2 Engraved Stainless-Steel SBS Watches):** Omega `Ref. 2539.80.00` shares commercial `2535.80` dial/case architecture (swappable caseback, though 8-digit lug serial persists; Swatch Group UK hub `SO15 0JA` sits ~30 miles away in Southampton; Carns' individual edition/serial number remains unverified). Bremont bespoke S500-case 2017 GMT displays directly photographed green arrow GMT hand, offset 2 o'clock crown, bronze rotor, and 5 Operation Frankton canoe rim engravings (exact movement and low-contrast dial year treated as provisional per [ARTIFACT_IDENTIFICATION_GUIDE.md](ARTIFACT_IDENTIFICATION_GUIDE.md)).
- **Empirical Telemetry Caveats:** **The Watch Register (2025)** reports `1,375` located watches/year (`>114k` registered), with conditional location horizons of **35% in 0–6 months, 15% in 6–12 months, and 50% >12 months** — strongly supporting permanent serial registration. The documented UK historical medal recovery review ([RECOVERY_TYPOLOGY_AND_MONITORING_SPEC.md](RECOVERY_TYPOLOGY_AND_MONITORING_SPEC.md)) contains only 10 timed recoveries (some estimated, median 18 months) — too small to establish any statistical recovery-time distribution peak. **Wiltshire Police FOI 2025/796** (`20` mixed-offence occurrences, `3` recoveries, multiple watches per incident, unknown outcomes) does **not** establish an organised-burglary watch recovery rate. **Crimestoppers** offers **up to £50,000 subject to conditions**, which cannot be treated as a guaranteed payout or behavioral predictor.

| Lawful Search Channel | Days 1–14 (Immediate) | Weeks 2–8 (Near-Term) | Months 2–12 (Medium-Term) | Years 1–5+ (Long-Tail) | Operational Scope & Actionable Basis |
|---|---|---|---|---|---|
| **C1. Official Stolen-Property Registries & Specialist Trade Alerts** | **P0 Critical** | **P0 Critical** | **P0 Critical** | **P0 Continuous** | The Watch Register, Enquirus, Omega/Swatch UK (`SO15 0JA`), Bremont Military Division, Art Loss Register, OMRS, BNTA, Noonans, Spink, Morton & Eden, NPA. Permanent zero-decay serial & specialist-vetting trap aligned with Watch Register `50% >12m` horizon. |
| **C2. Local Corridor Awareness, Discard Vigilance & Crimestoppers Appeal** | **P0 Critical** | **P1 High** | **P2 Periodic** | **P3 Background** | Dorset Police appeal & Poole/BCP/A31/A35/A338/A350 community/litter-picker awareness (preserve forensic evidence untouched → call `101`); Crimestoppers `0800 555 111` (up to £50,000 subject to conditions). |
| **C3. UK Marketplace & Regional Auction Monitoring** | **P1 High** | **P1 High** | **P1 High** | **P2 Periodic** | Retain 3-hourly eBay UK monitoring ([public_search_spec.json](../monitoring/public_search_spec.json)); fix observed matcher gaps (`DSO 20 24`, Bremont green-hand/black-bezel, GSM dual clasps); hold quiet low-priority leads (`reopen_on_material_change: true`) rather than permanently excluding; track The-Saleroom, Gumtree, Vinted, Liverpool Medals, Cash Converters. |
| **C4. International Watch Grey-Market & Caseback/Parts Monitoring** | **P1 High** | **P1 High** | **P0 Critical** | **P1 High** | Chrono24, WatchRecon, WatchCharts, global dealers; monitor **both `2539.80` and `2535.80` / Cal. 2628**, loose SBS casebacks, and Bremont rotors / all 5 Frankton canoe variants (`CUTTLEFISH`, `CONGER`, `COALFISH`, `CRAYFISH`, `CATFISH`). |
| **C5. Scrap Metal / Bullion / Refiner Advisories** | **P2 Periodic** | **P3 Low** | **P3 Low** | **P3 Low** | Initial regional NAJ / bullion-dealer circular as low-cost residual safeguard; standard-spec estimates indicate `0 g` solid gold and modest silver content. |

---

## 6. Key Limitations & Methodological Caveats

1. **Small Confirmed-Series Base (`7–8` Links Across `3–4` Series):** Zero-leakage validation confirms exploratory triage utility, but tiny confirmed-series counts prohibit calibrated probability claims or out-of-domain generalization without wide cluster-bootstrap uncertainty.
2. **Missing-Not-at-Random (MNAR) Press Reporting:** Public appeals systematically omit entry methods, tools, safes, and watch models. Absence of a reported trait is never evidence of absence at the scene.
3. **Unknown Background Labels:** Unlabelled pairs in the register have *unknown* linkage status; Precision@10 and PR-AUC are conservative lower bounds if any unlabelled cluster reflects an unsolved linked series.
4. **Town-Centroid Spatial Proxy Precision:** All geodesic distances reflect verified town-centre or suburb-centroid coordinates ([geocoded_towns.json](../data/deep_analysis/geocoded_towns.json)), never residential street locations.
