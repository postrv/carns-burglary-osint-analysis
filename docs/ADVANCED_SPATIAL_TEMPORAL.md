# Phase 4 Advanced Spatiotemporal Statistical Report: Matched Case-Control Benchmarks, Bayesian Hierarchical Models, Ratcliffe Aoristic Forensics & Multilayer Consensus Networks

**Reference Case:** `DOR-15` (Poole area, Dorset; residential burglary window 22 Dec 2026 16:00 – 23 Dec 2026 10:15; Dorset Police ref `DOR-20261223-0165`)  
**Frozen Analytical Baseline:** 115-record workspace snapshot (`79` Primary / `99` Broad historical incidents + `1` reference case `DOR-15`), cleanly separated from external matched controls (`n = 80` property-blind ordinary residential burglaries across the 5 study counties in [matched_controls_southern_england.json](../data/deep_analysis/matched_controls_southern_england.json))  
**Reproducible Script & Exact Outputs:** [advanced_spatial_temporal.py](../scripts/deep_analysis/advanced_spatial_temporal.py) (deterministic `SEED = 20261224`) → [advanced_spatial_temporal_results.json](../results/advanced_spatial_temporal_results.json)  
**Scope Guardrail:** Strictly statistical/methodological forensics on open-source public records. **No inference of offender identity, residence, travel origin, exact entry time, or operational linkage is made or implied.**

---

## Executive Summary & Plain-Language Synthesis

Phase 4 addresses four core methodological open questions identified in Phases 1–3 and in the external sensitivity audit (`Carns-ranking-sensitivity.md`): (1) whether `DOR-15`'s published linkage-shortlist score is actually unusual compared with ordinary residential burglaries that do **not** involve watches, medals, or safes; (2) how severe cross-county and within-Dorset appeal ascertainment disparities remain once exact ONS study-county boundaries, residential-only denominators, and Bayesian hierarchical partial pooling are applied; (3) whether apparent evening/post-dusk clustering survives full Ratcliffe aoristic interval propagation without midpoint collapse; and (4) whether community detection on the incident similarity network reflects a specialist offender network or ordinary regional/seasonal co-occurrence.

Across all four methods, **the Phase 4 results consistently tighten statistical discipline and reinforce conservative, non-overstated conclusions:**

| Phase 4 Method | Core Question Tested | Headline Quantitative Result | Plain-Language Verdict |
|---|---|---|---|
| **Method 1:** Matched Case-Control (`n = 80` ordinary controls, `64` bundles vs. `DOR-15` & `54` Primary Homes) | Does an ordinary property-blind residential burglary score as high as `DOR-15` against the 99-record Broad archive? | **Dorset late-2026 causal lookback (`n = 10`):** **`5/10` (`50.0%`, `p = 0.5455`)** match or beat `DOR-15`'s top-5 mean LLR (`control median = 1.068` vs. `DOR-15 = 0.959`). **Dec-26 calendar-aligned:** All controls **`6/80` (`7.5%`, bundle `p = 0.1077`)** on top-5, **`17/80` (`21.2%`, `p = 0.2769`)** on top-1; Dorset controls **`3/24` (`12.5%`, `p = 0.1818`)** on top-5 and **`9/24` (`37.5%`, `p = 0.4545`)** on top-1. | **`DOR-15`'s shortlist score is NOT statistically unusual.** Ordinary Poole/Dorset residential burglaries routinely generate equally strong or stronger top-1 and top-5 similarity scores simply from shared geography, season, and generic premises type. |
| **Method 2A:** Bayesian Hierarchical Ascertainment (4-chain ASIS MCMC; 6 Binomial-logit models, all `R̂ ≤ 1.0018`, `ESS ≥ 2,874`) | How much of the 10× Dorset/Somerset capture gap is a force-boundary artifact, and do small-area Dorset spikes survive shrinkage? | Removing Bristol/S.Glos (53.7%), Cornwall (26.5%), and IoW (4.7%) via exact ONS Table C2 cuts the 5-yr Dorset/Somerset ratio from **`10.00×` (`3.98–30.44×`)** to **`3.77×` (`1.33–11.51×`)** total and **`6.68×` (`1.62–45.74×`)** residential-only. In **2026**, residential-only Dorset/Somerset remains **`19.49×` (`2.44–782.3×`, `P(>3×) = 0.960`)**. Within Dorset's 13 policing areas (36m), raw spikes (**Blandford `12.7/1k`**, **Sherborne `10.4/1k`**, **North Dorset Rural/Stalbridge `7.9/1k`**) shrink 87–96% toward `~1.8/1k` with broadly overlapping 95% CrIs. | **Over half of the 5-year PFA disparity was a force-boundary artifact**, though a real severe **2026** Dorset-vs-Somerset appeal capture gap remains. Within Dorset, small-denominator rural spikes are indistinguishable from sampling noise once shrunk. |
| **Method 2B:** Hierarchical NB2 Spatiotemporal Count Model (`5` Dorset areas × `36m`, `R̂ = 1.0056`, `ESS = 1,243`) | Does the Phase 2 shared-cycle MLE Poole vs. North Dorset December difference (`IRR = 0.654, p = 0.040`) survive hierarchical partial pooling with area-specific seasons? | **Poole / North Dorset December IRR = `0.883` (`95% CrI [0.561, 1.123]`, includes `1.0`; `P(Poole < N.Dorset) = 0.815`).** Grand Dorset trend is **`-11.1%/yr` (`95% CrI [-18.2%, -1.6%]`)**. Posterior predictive check for Poole Jun–Oct 2026 (`209` obs vs. `180` rep, `95% CrI [145, 223]`, `ppc_p = 0.089`) shows zero anomalous surge. | **Confirms Phase 2 fragility.** No statistically credible December divergence between Poole and North Dorset exists under area-specific seasonal pooling, and Poole's late-2026 Police.uk count is normal NB2 variation. |
| **Method 4:** Ratcliffe Aoristic Temporal Forensics (`2,000` interval-propagated MC draws, zero midpoint collapse) | Does circadian post-dusk clustering hold when full burglary time intervals are propagated, and does `DOR-15` match high-value homes better than ordinary controls? | **Primary Homes (`n = 28` bounded):** Rayleigh med **`p = 0.247`** (only **`3.6%`** of draws `< 0.05`), Kuiper med **`p = 0.337`**, post-dusk **`25.0%`**. **Matched Ordinary Controls (`n = 60`):** sharp evening concentration (`17:00–19:59`), Rayleigh med **`p = 0.00395`** (`98.7%` `< 0.05`), post-dusk **`31.7%`**. `DOR-15` (`16:00–10:15`) overlaps **Primary Homes (`cos = 0.763, Bhatt = 0.836`)** and **Ordinary Controls (`cos = 0.740, Bhatt = 0.830`)** virtually identically. | **Propagating full time intervals removes circadian significance in the frozen home corpus.** Meanwhile, ordinary residential burglaries peak sharply post-dusk — proving `DOR-15`'s evening/overnight window carries **zero specialist diagnostic value**. |
| **Method 6:** Multilayer & Bipartite Consensus Networks (`300` Louvain runs + `200` degree-preserving config nulls) | Which cases stably co-cluster with `DOR-15`, does bulletin deduplication change topology, and do ordinary controls enter `DOR-15`'s community? | Modularity strongly exceeds config nulls (Raw `Q = 0.330, Z = 34.5`; Deduplicated `Q = 0.329, Z = 34.8`; Extended `Q = 0.382, Z = 66.3`; all `p = 0.00498`); deduplication shift is negligible (`ΔQ = -0.0015`). **West Moors (`DOR-10/11`)**, **Penn Hill (`DOR-07`)**, and **Canford Heath (`DOR-06`)** co-cluster with `DOR-15` at **`100% → 100% → 99.3%`**, whereas **Stalbridge Nov (`DOR-14`)** stays outside at **`4.7% → 2.3% → 5.7%`**. In the extended graph, **`12/38` (`31.6%`)** of `DOR-15`'s community peers are **ordinary matched residential controls**. | **Community structure is robust to deduplication, confirms Stalbridge Nov (`DOR-14`) sits outside `DOR-15`'s Poole–East Dorset cluster**, and proves that cluster is a **generic geographic/seasonal neighbourhood group**, not a specialist crime ring. |

---

## 1. Method 1: Matched Case-Control Shortlist Benchmark & Covariate Analysis

### 1.1 Study Design & Published Scorer Alignment
To test whether `DOR-15`'s shortlist scores against the frozen 99-record Broad archive reflect a genuinely distinctive linkage signature rather than baseline regional burglary similarity, we benchmarked `DOR-15` and the `54` frozen Primary residential-home cases against `@corpus-osint`'s externally collected control set ([matched_controls_southern_england.json](../data/deep_analysis/matched_controls_southern_england.json)): **`n = 80` property-blind ordinary residential burglaries** (`64` unique evidence bundles after shared-bulletin deduplication; `24` in Dorset across `21` bundles; `32` in 2026; `10` in Dorset during June–December 2026) collected across all five study counties without selecting on watches, medals, or safes.

To guarantee exact comparability with Astra's sensitivity audit (`carns_rank_audit.py`), we reproduced the published log-likelihood-ratio (LLR) pairwise scorer (spatial + temporal + property + MO components, aggregating shared-URL / shared-police-ref records into indivisible evidence bundles via maximum pair LLR per bundle). Against the `99` frozen Broad records (`96` evidence bundles), `DOR-15` achieves:
- **Top-1 evidence-bundle LLR:** **`1.4544`** (`DOR-14`, Stalbridge Nov 2026: `space = -1.076, time = +1.612, property = -0.861, mo = +1.268`)
- **Top-5 mean evidence-bundle LLR:** **`0.9591`** across `DOR-14` (`1.4544`), `DOR-07` Penn Hill (`1.4055`), `DOR-06` Canford Heath East (`1.1390`), `DOR-10/11` West Moors bundle (`0.8616`), and `DEV-06` (`-0.0651`)
- **Top-5 mean space+time sub-LLR:** **`1.1644`** (demonstrating that `DOR-15`'s shortlist score is carried predominantly by space/time + generic residential MO rather than specific property overlap, where every top-5 bundle has negative property LLR between `-0.861` and `-0.693`).

### 1.2 How Often Do Ordinary Property-Blind Residential Burglaries Match or Beat `DOR-15`?
We evaluated two complementary benchmark protocols so neither calendar-depth mismatch nor lookback leakage could bias the test:
1. **Strict Causal Real-Date Lookback:** Each control burglary is scored at its actual historical date only against prior frozen Broad bundles (`date_case ≤ date_control`). Because `DOR-15` occurred at the end of December 2026 when the archive has maximum depth, we also restrict to **Recent-2026 controls** (`n = 32` / `27` bundles) and **Dorset Recent-2026 controls** (`n = 10` / `10` bundles, June–December 2026).
2. **December-2026 Calendar-Aligned Counterfactual:** Each control burglary retains its exact town, coordinates, premises type, and coded property/MO features, but its timestamp is placed at `2026-12-22` so every control faces the exact same `96`-bundle historical archive depth as `DOR-15`.

| Benchmark Scenario | Control Scope (`n` records / bundles) | `DOR-15` Score | Control Median [IQR] | Control Max | Controls ≥ `DOR-15` (`%`) | Empirical `p` (Record) | Empirical `p` (Bundle) |
|---|---|---:|---:|---:|---:|---:|---:|
| **Dorset Recent-2026 Causal (Top-5 Mean LLR)** | `10` / `10` | `0.9591` | **`1.0684`** `[0.671, 1.589]` | `2.0747` | **`5/10` (`50.0%`)** | `0.5455` | **`0.5455`** |
| **All Recent-2026 Causal (Top-5 Mean LLR)** | `32` / `27` | `0.9591` | `0.6317` `[0.013, 1.088]` | `2.0747` | **`11/32` (`34.4%`)** | `0.3636` | **`0.3571`** |
| **All Controls Real-Date Causal (Top-5 Mean LLR)** | `80` / `64` | `0.9591` | `-0.0975` `[-0.742, 0.563]` | `2.0747` | **`14/80` (`17.5%`)** | `0.1852` | **`0.1846`** |
| **Dorset Controls Dec-26 Aligned (Top-5 Mean LLR)** | `24` / `21` | `0.9591` | `0.2964` `[-0.017, 0.471]` | `1.3752` | **`3/24` (`12.5%`)** | `0.1600` | **`0.1818`** |
| **All Controls Dec-26 Aligned (Top-5 Mean LLR)** | `80` / `64` | `0.9591` | `0.0418` `[-0.456, 0.367]` | `1.4908` | **`6/80` (`7.5%`)** | `0.0864` | **`0.1077`** |
| **Dorset Controls Dec-26 Aligned (Top-1 Bundle LLR)** | `24` / `21` | `1.4544` | `0.9866` `[0.566, 2.499]` | `4.6342` | **`9/24` (`37.5%`)** | `0.4000` | **`0.4545`** |
| **All Controls Dec-26 Aligned (Top-1 Bundle LLR)** | `80` / `64` | `1.4544` | `0.6476` `[0.031, 1.310]` | `4.6450` | **`17/80` (`21.2%`)** | `0.2222` | **`0.2769`** |

**Interpretation:** Under **every single benchmark specification** (all 7 tests, `p = 0.108–0.546`), `DOR-15` fails to clear even nominal `α = 0.05` distinctiveness relative to ordinary residential burglaries. Most tellingly, among the 10 ordinary Dorset residential burglaries recorded in June–December 2026 under strict causal lookback, the **median ordinary control (`1.0684`) actually exceeds `DOR-15` (`0.9591`)**, with half (`5/10`) matching or beating `DOR-15`. Even when all 24 Dorset controls from across 2022–2026 are placed on 22 December 2026, **`37.5%` (`9/24`, bundle `p = 0.4545`)** generate a top-1 bundle LLR at least as high as `DOR-15`'s `1.4544` match to `DOR-14`.

### 1.3 Bulletin-Clustered Conditional Randomization Tests (`54` Primary Homes vs. `80` Controls)
To test whether high-value watch/medal/safe residential cases differ systematically from ordinary residential appeals on spatial, temporal, reporting, or MO covariates after controlling for reporting jurisdiction and outlet type, we performed **10,000 bulletin-clustered stratified randomization permutations** within exact `county × source_type` strata (`6` matched strata covering `44` case bundles and `42` control bundles; `5` strata / `36` vs. `21` bundles for publication lag) with Benjamini-Hochberg FDR adjustment across all 9 tested covariates:

| Covariate Tested | Case Mean (`54` Homes) | Control Mean (`80` Ord.) | Stratified Diff (Case − Control) | Raw `p` (Clustered Perm) | BH-FDR `q` | Interpretation |
|---|---:|---:|---:|---:|---:|---|
| **`dec26_aligned_top5_mean_llr`** | `0.3871` | `0.0462` | `+0.3524` | `0.0065` | **`0.0306`** | **Significant:** Frozen cases sit in the same dense Dorset/Hampshire towns as the archive and carry more coded attributes. |
| **`schema_richness_score` (0–5 domains)** | `3.2115` | `2.6891` | `+0.8038` | `0.0068` | **`0.0306`** | **Significant:** Apples-to-apples coded attribute count (clock window, MO, property tags, police ref) confirms reporting-detail ascertainment bias favoring high-value appeals. |
| `dec26_aligned_top1_llr` | `1.4849` | `0.9877` | `+0.6972` | `0.0234` | `0.0702` | NS after BH-FDR. |
| `pub_lag_days` (median `6.5` vs `4.0` d) | `67.68` | `9.89` | `+52.25` | `0.0706` | `0.1588` | NS after FDR; raw mean gap reflects court/sentencing reports in the frozen archive. |
| `window_days` (median `0.0` vs `0.0` d) | `1.06` | `1.20` | `-0.57` | `0.4597` | `0.7235` | **Null:** No difference in reporting-window length. |
| `has_forced_entry` | `17.3%` | `24.2%` | `+7.95 pp` | `0.4824` | `0.7235` | **Null:** Forced entry is at least as common in ordinary controls. |
| `min_hwy_km` (median `3.66` vs `2.16` km) | `4.61 km` | `5.62 km` | `+0.17 km` | `0.9357` | `1.0000` | **Null:** Zero excess highway-corridor proximity relative to ordinary residential burglaries! |
| `has_window_damage` | `1.9%` | `11.5%` | `-2.28 pp` | `1.0000` | `1.0000` | **Null.** |
| `has_grinder` (homes only) | `0.0%` | `0.0%` | `0.00` | `1.0000` | `1.0000` | **Null:** Angle-grinder entries are virtually absent in residential homes in both cohorts. |

> **Key Methodological Note on `schema_richness_score`:** Because `matched_controls_southern_england.json` scores prose richness from full press-release text while frozen `observations.json` stores compact 2-sentence normalized summaries, raw word-count richness is not apples-to-apples. We therefore defined `schema_richness_score` strictly on structured metadata fields present in both schemas (0–5 coded domains). Even on this conservative metric, high-value cases carry **`+0.80` more coded attribute domains per bundle (`q = 0.0306`)**, directly quantifying **reporting-richness ascertainment bias**, while **every physical spatial/MO feature — including trunk-road proximity (`min_hwy_km`, `p = 0.936`) — is completely null**!

---

## 2. Method 2: Bayesian Hierarchical Ascertainment & Spatiotemporal Count Models

### 2.1 Sampler Architecture & Strict 4-Chain MCMC Convergence Audit
All eight Bayesian hierarchical models were estimated in pure `numpy`/`scipy` using **4 independent overdispersed chains** (`SEED = 20261224`) with **Yu & Meng (2011) ASIS (Ancillarity-Sufficiency Interweaving Strategy)** — alternating exact conjugate Normal Gibbs updates on group-level means with both centered and non-centered $\log\tau$ Metropolis steps (and frozen post-warmup proposal scales to guarantee strict Markovian stationarity). Every single model passed strict Gelman-Rubin split-$\hat{R} \le 1.01$ and bulk $\text{ESS} \ge 1,000$ diagnostics alongside calibrated posterior predictive checks (PPCs):

| Model ID | Hierarchy & Exposure Denominator | Units / Obs | Kept Draws (4 chains) | Max Split-$\hat{R}$ | Min ESS | PPC Calibration (`ppc_p`) | Strictly Converged? |
|---|---|---:|---:|---:|---:|---|---|
| **2A-1 (5-yr PFA)** | 5 PFAs, Primary appeals (`y = 79`, `E = 111,348` Home Office PFA total) | `5` | `16,000` | **`1.0007`** | **`7,433`** | Total `0.508`, Max `0.520`, $\chi^2$ `0.523` | **Yes** |
| **2A-1 (2026 PFA)** | 5 PFAs, 2026 Primary (`y = 16`, `E = 20,908` Home Office PFA total) | `5` | `16,000` | **`1.0001`** | **`7,484`** | Total `0.506`, Max `0.418`, $\chi^2$ `0.367` | **Yes** |
| **2A-1b (ONS 5-yr County)** | Exact 5 study counties (ONS Table C2, `y = 79`, `E = 85,073`) | `5` | `16,000` | **`1.0002`** | **`4,301`** | Total `0.524`, Max `0.516`, $\chi^2$ `0.506` | **Yes** |
| **2A-1b (ONS 5-yr Res)** | Exact 5 study counties, **residential-only** (`y = 54` homes, `E = 55,617`) | `5` | `16,000` | **`1.0007`** | **`4,505`** | Total `0.500`, Max `0.488`, $\chi^2$ `0.522` | **Yes** |
| **2A-1b (ONS 2026 Res)** | Exact 5 study counties, **2026 residential** (`y = 12` homes, `E = 10,061`) | `5` | `16,000` | **`1.0004`** | **`5,880`** | Total `0.507`, Max `0.399`, $\chi^2$ `0.353` | **Yes** |
| **2A-2 (Dorset 13-Area Prim)** | 13 Dorset policing areas, 36m Police.uk (`y = 12`, `E = 6,753`) | `13` | `16,000` | **`1.0018`** | **`2,936`** | Total `0.485`, Max `0.973`, $\chi^2$ `0.335` | **Yes** |
| **2A-2 (Dorset 13-Area Broad)** | 13 Dorset policing areas, 36m Police.uk (`y = 14`, `E = 6,753`) | `13` | `16,000` | **`1.0013`** | **`2,874`** | Total `0.483`, Max `0.749`, $\chi^2$ `0.411` | **Yes** |
| **2B (Dorset NB2 Seasonal)** | 5 disjoint Dorset areas × 36m (`180` area-months, `E = 6,753`) | `180` | `24,000` | **`1.0056`** | **`1,243`** | Var/Mean `0.648`, Dec ratio `0.240`, Poole Jun–Oct `0.089` | **Yes** |

### 2.2 Model 2A-1 vs. 2A-1b: Force-Boundary Adjustment Solves Over Half of the 5-Year Disparity, While 2026 Stays Stark
A major methodological discovery from integrating `@corpus-osint`'s official ONS Table C2 CSP-level burglary denominators (`five_force_exposure`) is that three Police Force Areas (PFAs) contain large territories outside our five study counties: **Bristol + South Gloucestershire account for 53.7% of Avon & Somerset PFA burglaries**, **Cornwall accounts for 26.5% of Devon & Cornwall PFA**, and the **Isle of Wight accounts for 4.7% of Hampshire PFA**. Comparing unadjusted PFA denominators against exact study-county and residential-only denominators reveals how much of the apparent capture disparity is administrative boundary distortion versus genuine force-level media/appeal variation:

| County / Study Unit | Unadjusted 5-yr PFA Posterior (`/1k` [95% CrI]) | Exact ONS 5-yr Study-County (`/1k` [95% CrI]) | Exact ONS 5-yr Residential Homes (`/1k` [95% CrI]) | Exact ONS 2026 Residential Homes (`y/E`, Posterior `/1k` [95% CrI]) |
|---|---:|---:|---:|---:|
| **Dorset** | `1.48` `[0.93, 2.23]` (`y=21`) | `1.42` `[0.88, 2.15]` | **`1.59`** `[0.91, 2.61]` (`y=15`) | `8/1,477` → **`4.42`** `[1.78, 8.79]` |
| **Wiltshire** | `1.10` `[0.58, 1.88]` (`y=11`) | `1.07` `[0.58, 1.83]` | `1.02` `[0.47, 1.91]` (`y=7`) | `1/1,146` → `0.72` `[0.09, 3.02]` |
| **Hampshire** | `0.89` `[0.61, 1.22]` (`y=32`) | `0.93` `[0.65, 1.29]` | `1.07` `[0.70, 1.54]` (`y=25`) | `1/3,630` → `0.34` `[0.04, 1.22]` |
| **Devon** | `0.62` `[0.33, 1.04]` (`y=11`) | `0.85` `[0.47, 1.39]` | `0.75` `[0.31, 1.43]` (`y=6`) | `2/1,622` → `1.00` `[0.20, 3.13]` |
| **Somerset** | `0.15` `[0.05, 0.32]` (`y=4`) | `0.38` `[0.14, 0.83]` | `0.24` `[0.04, 0.76]` (`y=1`) | `0/2,186` → **`0.23`** `[0.007, 1.30]` |
| **Dorset / Somerset Posterior Ratio** | **`10.00×`** `[3.98, 30.44]` (`P>5× = 0.929`) | **`3.77×`** `[1.33, 11.51]` (`P>3× = 0.665`, `P>5× = 0.300`) | **`6.68×`** `[1.62, 45.74]` (`P>3× = 0.856`, `P>5× = 0.642`) | **`19.49×`** `[2.44, 782.3]` (`P>3× = 0.960`, `P>5× = 0.885`) |

- **Takeaway 1 (Boundary Correction):** Simply removing Bristol/South Gloucestershire from the Avon & Somerset denominator slashes the 5-year Dorset/Somerset total capture ratio from **`10.00×` down to `3.77×`** (`95% CrI [1.33, 11.51]`), and eliminates most of the apparent Devon lag (`0.62 → 0.85/1k`).
- **Takeaway 2 (Genuine 2026 Ascertainment Gradient):** Even after removing every out-of-county borough **and** restricting strictly to ONS residential burglary denominators (`E = 10,061` across the 5 counties in 2026), Dorset generated `8/1,477` (`5.42/1k` raw, `4.42/1k` shrunk) primary home appeals in 2026 while Somerset generated `0/2,186` (`0.23/1k` shrunk) and Hampshire `1/3,630` (`0.34/1k` shrunk) — yielding a **2026 Dorset/Somerset posterior ratio of `19.49×` (`95% CrI [2.44, 782.3]`, `P(>3×) = 0.960`)**. Any cross-county pattern analysis using open-source appeals MUST adjust for this massive 2026 Dorset ascertainment skew.

### 2.3 Model 2A-2: Dorset 13-Area Hierarchical Shrinkage (36 Months Police.uk, Nov 2023 – Oct 2026)
Within Dorset's 13 identifiable policing areas (`E = 6,753` official Police.uk burglaries over 36 months; `y = 12` Primary / `14` Broad frozen appeals), unshrunk raw rates create visually dramatic small-denominator spikes in rural North/West Dorset (**Blandford Forum `1/79 = 12.66/1k`**, **Sherborne `1/96 = 10.42/1k`**, **North Dorset Rural / Stalbridge `2/253 = 7.91/1k`**). Under the hierarchical Binomial-logit model (`τ_logit median = 0.624`, pooled rate `1.78/1k` Primary):
- **Blandford Forum (`1/79`):** shrinks **`95.8%`** from `12.66/1k` → posterior median **`2.24/1k` (`95% CrI [0.59, 14.85]`)**
- **Sherborne (`1/96`):** shrinks **`95.1%`** from `10.42/1k` → posterior median **`2.20/1k` (`95% CrI [0.57, 12.99]`)**
- **North Dorset Rural / Stalbridge (`2/253`):** shrinks **`86.9%`** from `7.91/1k` → posterior median **`2.58/1k` (`95% CrI [0.81, 11.73]`)**
- **Weymouth (`2/409`):** shrinks **`83.2%`** from `4.89/1k` → posterior median **`2.30/1k` (`95% CrI [0.74, 8.18]`)**
- **East Dorset / Wimborne–West Moors (`2/573`):** shrinks **`80.1%`** from `3.49/1k` → posterior median **`2.12/1k` (`95% CrI [0.70, 6.57]`)**
- **Poole (`2/1,402` Prim; `4/1,402` Broad):** `1.43/1k` → **`1.55/1k` (`[0.44, 3.62]`)** Primary; `2.85/1k` → **`2.31/1k` (`[0.95, 5.15]`)** Broad
- **Bournemouth (`2/2,589`):** `0.77/1k` → **`1.20/1k` (`[0.30, 2.64]`)** Primary; seven zero-appeal areas (`Christchurch`, `Gillingham/Shaftesbury`, `Dorchester`, `Portland`, `Purbeck`, `Bridport`) shrink upward from `0.00/1k` to **`1.39–1.63/1k`**.

**Conclusion:** All 13 Dorset areas have broadly overlapping 95% credible intervals around the `1.78/1k` county baseline; apparent rural "hotspots" like Stalbridge or Blandford Forum cannot be distinguished statistically from small-denominator Poisson noise.

### 2.4 Model 2B: Hierarchical NB2 5-Area × 36-Month Spatiotemporal Volume Model
To formally resolve Phase 2's fragility finding (where an unpooled shared-seasonal-cycle MLE yielded a borderline Poole vs. North Dorset December interaction `IRR = 0.654, p = 0.040`), we fitted a full hierarchical Negative Binomial (`NB2`) count model across all 5 disjoint Dorset regions × 36 months (`180` area-months, total `6,753` burglaries) with **area-specific intercepts, area-specific linear trends, area-specific seasonal harmonics (`sin`/`cos`), area-specific December indicators, and area-specific NB2 overdispersion ($\alpha_a$)** partially pooled toward Dorset-wide hyperparameters (`max split-R̂ = 1.0056`, `min ESS = 1,243.4`):

| Dorset Region (Disjoint) | 36-Month Burglaries | Annual Trend `%/yr` [95% CrI] | `P(Declining)` | Seasonal Peak/Trough Ratio [95% CrI] | December IRR [95% CrI] | `P(Dec > 1)` | NB2 Dispersion $\alpha_a$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Poole** | `1,402` | `-9.9%` `[-15.3%, -3.4%]` | `0.997` | `1.22×` `[1.07, 1.41]` | **`1.03×`** `[0.82, 1.25]` | `0.617` | `0.011` |
| **Bournemouth + Christchurch** | `3,009` | `-15.0%` `[-20.0%, -10.1%]` | `1.000` | `1.24×` `[1.10, 1.42]` | **`1.03×`** `[0.85, 1.22]` | `0.616` | `0.013` |
| **East Dorset** | `573` | `-11.3%` `[-19.1%, -2.6%]` | `0.992` | `1.28×` `[1.09, 1.62]` | **`1.08×`** `[0.82, 1.41]` | `0.742` | `0.033` |
| **North Dorset** | `468` | `-6.8%` `[-15.0%, +6.9%]` | `0.846` | `1.20×` `[1.04, 1.43]` | **`1.18×`** `[0.93, 1.70]` | `0.908` | `0.043` |
| **Rest of Dorset Council** | `1,301` | `-11.8%` `[-18.5%, -4.4%]` | `0.998` | `1.21×` `[1.06, 1.42]` | **`1.19×`** `[0.96, 1.59]` | `0.944` | `0.035` |
| **Grand Dorset Hyperparameter** | **`6,753`** | **`-11.1%`** `[-18.2%, -1.6%]` | — | — | **`1.10×`** `[0.89, 1.40]` | — | — |
| **Contrast: Poole / North Dorset Dec IRR** | — | — | — | — | **`0.883×`** **`[0.561, 1.123]`** | `P(Poole < N.D.) = 0.815` | **95% CrI includes `1.0`** |

- **December Divergence Null Confirmed:** Under area-specific seasonal pooling, the Poole-over-North-Dorset December IRR shrinks from `0.654` to **`0.883` (`95% CrI [0.561, 1.123]`)**, comfortably spanning `1.0`. No statistically reliable December divergence between urban Poole and rural North Dorset is established.
- **Late-2026 Poole Volume Check:** The posterior predictive distribution for Poole burglaries across June–October 2026 yields a median of **`180` (`95% CrI [145, 223]`)** versus **`209` observed** (`ppc_p = 0.089`), confirming no statistically anomalous late-2026 volume surge in Poole beyond normal NB2 variance.

![Matched Case-Control Shortlist Null & Bayesian Hierarchical Shrinkage](../figures/fig_matched_case_control_hier.png)
*Figure 1 ([fig_matched_case_control_hier.png](../figures/fig_matched_case_control_hier.png)): Panel A compares `DOR-15`'s Dec-26 aligned top-5 bundle LLR (`0.96`) against `54` Primary Homes and `80` matched ordinary controls (`24` Dorset controls marked as triangles). Panel B contrasts 5-year and 2026 hierarchical five-force ascertainment rates (with ONS residential benchmark inset). Panel C displays hierarchical shrinkage across 13 Dorset policing areas over 36 months. Panel D shows hierarchical NB2 area-specific December IRRs and the shrunk Poole/North Dorset ratio spanning `1.0`.*

---

## 3. Method 4: Ratcliffe Aoristic Temporal Forensics (Zero Midpoint Collapse)

### 3.1 Exact Interval Allocation & 2,000-Draw Interval-Propagated Uncertainty
Police burglary appeals frequently report multi-hour or overnight discovery windows rather than exact entry timestamps (e.g., `DOR-15`: Tuesday 22 Dec 2026 16:00 to Wednesday 23 Dec 2026 10:15 = `1,095` minutes). Collapsing intervals to midpoints creates artificial circular-test precision. Following Ratcliffe (2002), we allocated every bounded incident's exact probability mass across a `7 × 24` (`168`-cell) day-of-week × local-hour matrix using both **uniform within-window allocation** and an **astronomical twilight-weighted sensitivity kernel** (computing exact NOAA sunset/dusk and dawn for each incident's date and latitude/longitude), and then ran **`2,000` independent Monte Carlo timestamp draws** within each incident's true window to propagate full interval uncertainty directly into Rayleigh and Kuiper circular uniformity tests:

| Cohort (Bounded Clock Windows Only) | `n` Bounded (`<24h` / `≥24h`) | Median Window (min) | Rayleigh $\bar{R}$ Med | Rayleigh Med `p` [95% MC Range] | `%` Draws `p < 0.05` | Kuiper Med `p` (`% < 0.05`) | Twilight-Wt Rayleigh `p` | Post-Dusk Share `%` [95% MC CrI] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Primary Homes Bounded** | `28` (`26` / `2`) | `120.0` | `0.224` | **`0.2465`** `[0.043, 0.694]` | **`3.6%`** | `0.3372` (`1.8%`) | `0.2046` | **`25.0%`** `[17.9, 32.1%]` |
| **Primary All Bounded** | `45` (`40` / `5`) | `120.0` | `0.194` | **`0.1855`** `[0.012, 0.701]` | **`15.0%`** | `0.3216` (`7.1%`) | `0.0999` | `28.9%` `[22.2, 35.6%]` |
| **Primary Sub-24h Bounded** | `40` (`40` / `0`) | `45.0` | `0.211` | `0.1698` `[0.021, 0.592]` | `12.0%` | `0.3220` (`3.3%`) | `0.1082` | `30.0%` `[25.0, 35.0%]` |
| **Broad All Bounded** | `57` (`52` / `5`) | `60.0` | `0.210` | `0.0807` `[0.005, 0.447]` | `34.8%` | `0.1182` (`26.4%`) | `0.0412` | `29.8%` `[24.6, 35.1%]` |
| **Primary Safe Bounded** | `17` (`17` / `0`) | `15.0` | `0.261` | `0.3183` `[0.074, 0.749]` | `0.7%` | `0.3473` (`4.5%`) | `0.2800` | `35.3%` `[29.4, 41.2%]` |
| **Dorset Broad Homes Bounded** | `6` (`5` / `1`) | `423.0` | `0.263` | `0.6785` `[0.222, 0.987]` | `0.0%` | `0.7265` (`0.0%`) | `0.7037` | `0.0%` `[0.0, 33.3%]` |
| **Matched Ordinary Residential Controls** | **`60`** (`56` / `4`) | **`60.0`** | **`0.302`** | **`0.00395`** `[0.0002, 0.039]` | **`98.7%`** | **`0.00188`** (`99.9%`) | **`0.00184`** | **`31.7%`** `[26.7, 36.7%]` |

### 3.2 `DOR-15` Overlap: Generic Ordinary Residential Timing, Zero Specialist Signal
Comparing the exact uniform aoristic profile of `DOR-15` (`16:00 Tue – 10:15 Wed`) against each cohort's hourly (`24h`) and hour-by-day-of-week (`168`-cell) density exposes the operational reality of burglary timing:

| Comparison Pair | 24h Hourly Cosine Sim | 24h Bhattacharyya Coeff | 24h JSD (bits) | 24×7 (`168`-cell) Cosine Sim | 24×7 Bhattacharyya Coeff |
|---|---:|---:|---:|---:|---:|
| **`DOR-15` vs. Primary Homes (`n = 28`)** | **`0.7631`** | **`0.8356`** | `0.1863` | **`0.2556`** | `0.2569` |
| **`DOR-15` vs. Matched Ordinary Controls (`n = 60`)** | **`0.7403`** | **`0.8301`** | `0.1987` | **`0.2287`** | `0.2281` |
| `DOR-15` vs. Primary All (`n = 45`) | `0.8577` | `0.8861` | `0.1264` | `0.3798` | `0.4138` |
| `DOR-15` vs. Primary Safe (`n = 17`) | `0.6944` | `0.8078` | `0.2187` | `0.2518` | `0.3455` |
| `DOR-15` vs. Dorset Broad Homes (`n = 6`) | `0.5401` | `0.7835` | `0.2458` | `0.2155` | `0.2639` |
| **Primary Homes vs. Matched Ordinary Controls** | `0.7341` | `0.8801` | `0.1659` | `0.2932` | `0.5666` |

**Interpretation:** Two decisive findings emerge. First, once full window widths are properly propagated, **Primary residential watch/medal/safe burglaries (`n = 28`) do NOT exhibit statistically significant circadian non-uniformity** (median Rayleigh `p = 0.247`, only `3.6%` of realizations `< 0.05`), and the `6` timed Dorset homes are completely flat (`p = 0.678`). Second, **ordinary property-blind residential burglaries (`n = 60`) DO cluster strongly in the early evening post-dusk window (`17:00–19:59`, `~10%/hr`; Rayleigh `p = 0.00395`, `98.7%` `< 0.05`, post-dusk share `31.7%`)** — an even **higher** evening concentration than the high-value homes (`25.0%`)! Consequently, `DOR-15`'s evening/overnight window overlaps ordinary residential controls (`cos = 0.740`, `Bhatt = 0.830`) almost identically to Primary Homes (`cos = 0.763`, `Bhatt = 0.836`), proving that **a 16:00–10:15 overnight winter burglary window is completely generic to everyday residential crime in Southern England and provides zero discriminatory evidence of a specialist offender.**

![Ratcliffe Aoristic Temporal Signatures & Interval Uncertainty](../figures/fig_aoristic_temporal_signature.png)
*Figure 2 ([fig_aoristic_temporal_signature.png](../figures/fig_aoristic_temporal_signature.png)): Panel A displays the 7×24 Ratcliffe aoristic probability heatmap for bounded Primary Homes (`n = 28`) with `DOR-15`'s exact Tue 16:00–Wed 10:15 window outlined in red. Panel B overlays 24-hour density profiles and the 95% interval-propagated MC uncertainty band against `60` matched ordinary controls (orange triangles), highlighting the sharper 17:00–19:59 post-dusk peak in ordinary burglaries.*

---

## 4. Method 6: Multilayer & Bipartite Consensus Network Community Detection

### 4.1 Graph Construction, Null Modularity Verification & Deduplication Stability
We constructed a weighted multilayer similarity graph combining three normalized layers (`0.40` geodesic proximity $\exp(-d/25\text{ km})$ + shared arterial corridor; `0.30` temporal proximity $\exp(-\Delta t/60\text{ d})$; `0.30` IDF-weighted behavioral/property Jaccard + same premises type; edge threshold `w ≥ 0.28`) alongside an independent **bipartite incident–attribute Newman hyperbolic projection** ($w_{ij} = \sum_{a \in N(i) \cap N(j)} 1 / (\deg(a) - 1)$). For each graph we executed **300 multi-resolution Louvain runs** (`γ ∈ {0.8, 1.0, 1.2} × 100` deterministic seeds) to build an exact consensus co-clustering matrix, checked cross-algorithm stability via greedy modularity (`ARI`/`NMI`), and benchmarked modularity against **200 degree-preserving double-edge-swap configuration-model null graphs** with shuffled edge weights:

| Network Specification | Nodes (`n`) | Edges (`m`, density) | Louvain `γ=1.0` Mean `Q` (`±SD`) | Config Null `Q` (`±SD`) | Null `Z`-score (`p`) | Consensus `k` (`Q`) | Greedy `ARI` / `NMI` | Bipartite Projection `Q` (`ARI`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Raw Individual Graph** (`99` Broad + `DOR-15`) | `100` | `1,058` (`0.214`) | `0.3303` (`±0.0037`) | `0.1449` (`±0.0054`) | **`34.52`** (`0.00498`) | `5` (`0.3318`) | `0.688` / `0.758` | `0.2056` (`0.407`) |
| **Bulletin-Deduplicated** (`96` Bundles + `DOR-15`) | `97` | `984` (`0.211`) | `0.3288` (`±0.0076`) | `0.1478` (`±0.0052`) | **`34.83`** (`0.00498`) | `5` (`0.3309`) | `0.769` / `0.775` | `0.1972` (`0.686`) |
| **Extended + Controls** (`97` Bundles + `80` Controls) | `177` | `2,739` (`0.176`) | `0.3818` (`±0.0030`) | `0.1339` (`±0.0037`) | **`66.34`** (`0.00498`) | `7` (`0.3823`) | `0.378` / `0.470` | `0.2365` (`0.464`) |

Collapsing multi-incident shared bulletins (`100 → 97` nodes) produces virtually zero topological perturbation (`ΔQ = -0.0015`, `ΔZ = +0.31`) and actually **improves** agreement between multilayer Louvain consensus, greedy modularity (`ARI 0.688 → 0.769`), and the bipartite Newman projection (`ARI 0.407 → 0.686`).

### 4.2 Focal Case Co-Clustering With `DOR-15` & The Extended-Control Community Composition Test
Inspecting exact 300-run consensus co-clustering probabilities with `DOR-15` across all three networks provides an independent topological cross-check on Astra's ranking sensitivity audit:

| Focal Historical Case / Bundle | Raw Individual (`n = 100`) | Bulletin-Deduplicated (`n = 97`) | Extended + 80 Controls (`n = 177`) | Same Consensus Community? |
|---|---:|---:|---:|---|
| **West Moors (`DOR-10/11`)** | **`100.0%`** | **`100.0%`** | **`99.3%`** | **Yes (all 3 graphs)** |
| **Penn Hill (`DOR-07`)** | **`100.0%`** | **`100.0%`** | **`99.3%`** | **Yes (all 3 graphs)** |
| **Canford Heath East (`DOR-06`)** | **`100.0%`** | **`100.0%`** | **`99.3%`** | **Yes (all 3 graphs)** |
| **Stalbridge Nov (`DOR-14`)** | **`4.7%`** | **`2.3%`** | **`5.7%`** | **No (all 3 graphs)** |
| **Stalbridge Aug (`DOR-08`)** | `4.7%` | `2.7%` | `51.3%` *(boundary shift)* | No (frozen) / Borderline (ext) |
| **Stalbridge Dec 2025 (`DOR-H18`)** | `4.7%` | `2.7%` | `0.0%` | **No (all 3 graphs)** |
| **Winterborne Houghton (`DOR-H11`)** | `6.7%` | `3.3%` | `55.7%` *(boundary shift)* | No (frozen) / Borderline (ext) |

**Two Critical Topological Discoveries:**
1. **Stalbridge Nov (`DOR-14`) Does NOT Belong to `DOR-15`'s Network Community:** Even though `DOR-14` narrowly holds Rank 1 on the published pairwise LLR (`1.4544` vs. `DOR-07` `1.4055`) due to temporal recency (`+1.612`) and generic MO (`+1.268`), network-wide multilayer structure consistently places `DOR-14` in the **North Dorset / Stalbridge community** (`2.3–5.7%` co-clustering with `DOR-15`), while placing **West Moors (`DOR-10/11`)**, **Penn Hill (`DOR-07`)**, and **Canford Heath East (`DOR-06`)** inside `DOR-15`'s Poole–East Dorset community at **`99.3–100.0%`**. This independently corroborates Astra's ranking sensitivity audit showing `DOR-14`'s top rank is fragile to weighting/deduplication choices.
2. **Ordinary Controls Comprise `31.6%` of `DOR-15`'s Extended Community:** When the `80` property-blind ordinary residential burglaries are added to the network (`177` nodes), **`DOR-15`'s consensus community contains `38` peers: `26` frozen bundles and `12` ordinary matched residential controls (`31.6%`)** — indeed, an ordinary Dorset residential control (`CTL-01`) co-clusters with `DOR-15` at **`100.0%`**! **This decisively rules out interpreting network modularity (`Z = 34.8–66.3`) as evidence of a specialist criminal syndicate:** high modularity reflects strong **regional + seasonal neighbourhood structure** shared equally by ordinary domestic burglaries and high-value appeals alike.

![Multilayer Consensus Co-Clustering & Deduplication Stability](../figures/fig_network_communities.png)
*Figure 3 ([fig_network_communities.png](../figures/fig_network_communities.png)): Panel A shows the 300-run Louvain consensus co-clustering matrix on the bulletin-deduplicated 97-bundle graph (`Q = 0.329`, config-null `Z = 34.8, p = 0.005`), with `DOR-15`'s community highlighted. Panel B compares focal case co-clustering probabilities with `DOR-15` across raw vs. bulletin-deduplicated graphs (contrasting West Moors/Penn Hill/Canford Heath at `100%` against Stalbridge Nov `DOR-14` at `2–5%`) and annotates the `31.6%` ordinary-control composition of `DOR-15`'s extended community.*

---

## 5. Methodological Limitations, Non-Claims & Calibrated Operational Implications

### 5.1 Explicit Methodological Boundaries & Non-Claims
1. **No Offender Attribution or Linkage Proof:** Neither shortlist LLR rank, hierarchical rate elevation, aoristic overlap, nor `100%` consensus co-clustering proves that any two burglaries share an offender, nor do they locate any offender's home base or travel origin.
2. **Control-Sample Coverage Constraints:** While `@corpus-osint`'s `80` matched controls (`64` bundles, `60` timed) are property-blind ordinary residential burglaries across all five counties, open-source police media archives are themselves a filtered subset of total recorded crime (~`1–5` appeals per `1,000` residential burglaries) and do not capture non-appealed domestic offences.
3. **Interval-Censoring Limits:** Within-window uniformity in Ratcliffe aoristic modeling is an uninformative baseline prior; true burglary entry hazards within a `16:00–10:15` window depend on unobserved occupancy schedules (e.g., whether occupants were away all evening vs. asleep overnight).
4. **Wide Credible Intervals on Small Subsets:** Although all 8 MCMC models strictly converged (`max R̂ ≤ 1.0056`), posterior ratios involving zero or single-digit appeal counts (e.g., 2026 Somerset residential `0/2,186` yielding `95% CrI [2.44×, 782.3×]`) remain genuinely uncertain in magnitude even when directionally robust (`P(>3×) = 0.960`).

### 5.2 Calibrated Implications for the Recovery Search
- **Do Not Narrow Recovery Monitoring Using Burglary-Linkage Shortlists or Geography Alone:** Because ordinary late-2026 Dorset residential burglaries match or exceed `DOR-15`'s shortlist score **`50%` of the time (`p = 0.5455`)**, and because `DOR-15`'s network community consists of **`31.6%` ordinary property-blind residential burglaries**, open-source incident linkage provides **no statistical basis** to restrict recovery monitoring to North Dorset / Stalbridge (which sits outside `DOR-15`'s consensus community at `2–6%`) or to treat any single prior burglary as a confirmed linked offence.
- **Weight Evidence by Physical Identifiers, Not Circadian or Highway Similarity:** Trunk-road proximity (`p = 0.936`), forced entry (`p = 0.482`), and evening/overnight timing (`DOR-15` vs. ordinary controls `cos = 0.740` vs. Primary Homes `0.763`) fail to distinguish high-value watch/medal cases from everyday residential burglaries. Operational search prioritization should therefore stay anchored on **unique item-level physical forensics** (engraved SBS watch casebacks/dials, named military medal bars, verified auction/militaria/horology secondary-market liquidity channels) rather than broad spatiotemporal burglary profiles.
- **Adjust Cross-County Comparisons for 2026 Ascertainment Skew:** Any downstream cross-county inference (e.g., comparing Dorset against Somerset or Hampshire in 2026) must explicitly incorporate the verified **`6.7×` (5-yr residential)** to **`19.5×` (2026 residential)** Dorset-over-Somerset appeal capture disparity established after exact ONS Table C2 boundary correction.

---

### Artifacts & Verification Links
- **Script:** [advanced_spatial_temporal.py](../scripts/deep_analysis/advanced_spatial_temporal.py)
- **Exact JSON Results:** [advanced_spatial_temporal_results.json](../results/advanced_spatial_temporal_results.json)
- **External Matched Controls & ONS Exposure:** [matched_controls_southern_england.json](../data/deep_analysis/matched_controls_southern_england.json)
- **Figures (300 DPI, visually verified):**
  - [fig_matched_case_control_hier.png](../figures/fig_matched_case_control_hier.png)
  - [fig_aoristic_temporal_signature.png](../figures/fig_aoristic_temporal_signature.png)
  - [fig_network_communities.png](../figures/fig_network_communities.png)
