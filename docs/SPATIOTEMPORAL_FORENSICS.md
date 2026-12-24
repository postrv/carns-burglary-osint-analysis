# Spatiotemporal Point-Process, Corridor & Seasonality Forensics

**Five-County Burglary Corpus (25 Dec 2021 – 24 Dec 2026) & Reference Case `DOR-15` (Poole Area, 22–23 Dec 2026)**

*Module: Spatiotemporal Point-Process, Corridor & Seasonality Analysis (Peer-Review Revised Public Edition)*  
*Reproducible Script:* [`scripts/deep_analysis/spatial_temporal.py`](../scripts/deep_analysis/spatial_temporal.py) (deterministic seed `20261224`)  
*Machine-Readable Output:* [`results/spatial_temporal_results.json`](../results/spatial_temporal_results.json)  
*Reproducibility:* Standalone portable execution (`python3 scripts/deep_analysis/spatial_temporal.py`) reproduces [`results/spatial_temporal_results.json`](../results/spatial_temporal_results.json) and all four 300-DPI figures directly from the frozen baseline (`data/baseline/`) and quarantined open-data supplements (`data/deep_analysis/`).

---

## Executive Summary & Plain-Language Bottom Line

This analysis evaluates the frozen five-county public burglary register (`115` total records: `79` Primary, `99` Broad Individual, `77` One-Per-Source deduplicated, `1` Reference `DOR-15`)—alongside cleanly separated sensitivity passes incorporating verified town-centre WGS84 coordinates ([`geocoded_towns.json`](../data/deep_analysis/geocoded_towns.json)), 36-month official Police.uk API burglary counts (`2023-11` to `2026-10`, [`police_uk_context.json`](../data/deep_analysis/police_uk_context.json)), and the sanitized expanded regional corpus ([`corpus_expansion_public.json`](../data/deep_analysis/corpus_expansion_public.json))—using geodesic geometry, multi-scale space-time interaction tests, NOAA astronomical twilight alignment, calendar seasonality models, and continuous-time point processes.

**Scope Note for Law-Enforcement Readers:** All spatial locations in this study are **town-centre or suburb-centroid proxies** (never residential streets or exact addresses) and cannot locate incidents precisely. Likewise, statistical timing and volume patterns across sparse public appeals are strictly **descriptive context**—they cannot establish actual entry time, offender origin, offender identity, or offender intent for `DOR-15`.

### Headline Quantitative Findings

1. **The Legacy 10 km Integer Grid Introduces Measurable Boundary Reclassification (11%–17% Near Cutoffs), Especially Around Poole:**  
   Replacing the frozen 10 km rounded grid with verified town-centre WGS84 Haversine distances (`geocoded_towns.json`) yields a mean absolute error of **3.41 km** (RMSE **4.19 km**, max **11.90 km**) across all **4,851 Broad historical pairs**, reclassifying **73 pairs at 20 km** (15.8% of union), **89 at 30 km** (13.1%), and **173 at 50 km** (11.4%). Around Poole (`DOR-15`, 99 reference pairs), the legacy grid exhibits a **−2.07 km systematic downward bias** (underestimating town-proxy distance to Bournemouth by 7.28 km, Ringwood by 5.65 km, and Horton Heath by 10.38 km), dropping **1 pair at 30 km** (`HAM-H19` Lymington: 30.0 → 31.35 km) and **4 pairs at 50 km** (`HAM-02`, `HAM-07`, `HAM-03`, `HAM-H10`). On the frozen `analysis.py` 30 km / 90 d strict screen (same premises type + shared feature-role), exact town-proxy Haversine changes the Primary count from **15 → 16** (and **17 → 18** in Broad) by gaining Southsea–Petersfield (`HAM-H26`/`HAM-H25`: grid 31.62 km → exact 25.87 km). Across Southern England, OSRM town-centre road distances exceed straight-line geodesic distances by a median factor of **1.29×** (IQR 1.23–1.39×); Poole to Stalbridge (`DOR-H18`/`08`/`14`) is **38.71 km** straight-line, **47.85 km** by road (~**51.6 min** free-flow drive).

2. **Pooled vs. Stratified Space-Time Tests Answer Different Statistical Questions—Within County × Year Strata, No Multi-Scale Interaction Survives Correction:**  
   Across 42 Knox space × time cutoffs (`5–75 km × 7–180 d`, 10,000 permutations), an **unstratified pooled permutation test** (asking whether incidents cluster in space and time globally across the 5-county, 5-year archive) flags **5–7 BH-FDR $q < 0.05$ cells**, **3 Holm $p < 0.05$ cells**, omnibus max-$Z$ $p = 0.015$–$0.019$, and Diggle $D_0(s,t)$ $p = 0.006$. By contrast, a **stratified `(county, year)` permutation test** (asking whether fine-scale space-time clustering persists *within* the same county and calendar year after holding county-year reporting volume fixed) yields **0/42 BH-FDR or Holm cells across every subset** (`Primary All` omnibus $p = 0.106$, `Same Premises Type + Shared Role` $p = 0.309$, `Watch` $p = 0.365$, `Safe` $p = 0.638$, `One-Per-Source` $p = 0.130$, `Broad` $p = 0.222$), Diggle $D_0$ $p = 0.299$, and Partial Mantel controlling for county $r = -0.009$ ($p = 0.791$). The divergence reflects strong county-by-year archive imbalance (**81.3%** of Hampshire Primary records fall in 2022–2024 vs. **57.1%** of Dorset Primary records in 2025–2026). Furthermore, deduplicating to **one record per source URL** (`n = 77`) reduces the tightest near-repeat ring (`0–5 km × 0–14 d`) from **$2.49\times$ ($p = 0.079$)** to **$1.25\times$**.  
   *Forensic Calibration:* Absence of global within-stratum contagion does **not** exclude localized linked series (documented court series `FA`, `PL`, `BH`, `TS` prove they occur); rather, public appeals sample **<0.1%** of regional burglaries and cannot distinguish local sprees from county-year reporting waves at regional scale.

3. **No Differential Trunk-Road Proximity by Loot Category (Once A38/A350/M4 Are Included):**  
   Primary town proxies lie median **3.79 km** from the 7 core corridors (`A31/A35/A338/M27/M3/A303/M5`) vs. **10.40 km** for a uniform five-county land baseline ($p < 10^{-8}$), but that baseline is **confounded by urban settlement clustering along trunk roads**. Within-corpus category contrasts (controlling for settlement geography) yield **zero BH-FDR differences** ($q \ge 0.118$). The sole nominal raw 7-highway contrast (Medal 10.31 km vs. non-Medal 3.65 km, raw $p = 0.020$, $q = 0.118$; KW $p = 0.042$) disappears completely ($p = 0.853$, KW $p = 0.943$) when the **A38** (Exeter–Plymouth), **A350** (Poole–M4), and **M4** are included, because Plymouth (`DEV-H08`) sits directly on the A38 beyond M5 J31. On the 10-corridor network, **87.3%** of Primary town proxies lie within 10 km of a trunk road; Poole (`DOR-15`) sits **1.26 km** from the A35 and **8.87 km** from the A31.

4. **Descriptive Circadian & Twilight Context—All-Premises Post-Dusk Enrichment vs. Non-Significant Residential-Only Subset (`p = 0.422`):**  
   Using NOAA solar ephemeris for **Poole (`50.7167°N, -1.9833°W`) on 22 Dec 2026**, sunset occurs at **16:05 GMT** and civil dusk ($-6^\circ$) at **16:45 GMT** (next-morning civil dawn **07:29 GMT**, sunrise **08:08 GMT**). The `DOR-15` incident window (`16:00` 22 Dec → `10:15` 23 Dec; 18 h 15 m = 1,095 min) begins 5.3 minutes before sunset and spans **88.0%** astronomical darkness (**80.7%** civil darkness). **This 18 h 15 m overnight window starting near sunset is purely descriptive and cannot establish actual entry time or offender intent.**  
   Benchmarking historical numeric sub-24h windows against each incident's **exact date- and latitude-specific baseline night length** via 10,000 Monte Carlo interval draws shows an important distinction between **all premises** and **residential homes only**:
   - **Primary Homes Only ($n = 26$ clock-eligible):** Post-dusk evening (`dusk → 23:00`) = **23.9%** (MC 95% CI 19.2–30.8%) vs. **16.8%** date-adjusted baseline (**$RR = 1.42\times$, two-sided $p = 0.422$, NOT statistically significant**); civil darkness = **42.2%** vs. **46.5%** ($RR = 0.91\times, p = 0.682$); civil daylight = **57.8%** vs. **53.5%** ($RR = 1.08\times, p = 0.695$); late night (`23:00 → dawn`) = **18.3%** vs. **29.7%** ($RR = 0.62\times, p = 0.289$). Short residential windows $\le 4\text{ h}$ ($n = 17$) also show no significant unimodal circular concentration (Rayleigh $p = 0.118$).
   - **All Premises Combined (Homes + Businesses + Other):** Post-dusk evening reaches **29.8%** vs. **17.9%** in Primary All ($n = 40$; $RR = 1.66\times$, two-sided $p = 0.055$, upper $p = 0.042$; short $\le 4\text{ h}$ Rayleigh $p = 0.021$) and **30.8%** vs. **17.7%** in Broad All ($n = 52$; $RR = 1.74\times$, two-sided $p = 0.014$; sunset-relative short $\le 4\text{ h}$ Rayleigh $p = 0.012$, Rao $p = 0.0024$, Kuiper $p = 0.0105$), bolstered by commercial/safe-attack incidents occurring after closing hours (`Primary Safe` $n = 17$: civil dark 70.3% vs. 51.5%, $RR = 1.36\times, p = 0.128$).
   - **Day-of-Week Occupancy Pattern (Exploratory):** Single-day residential homes (`window = 0`, $n = 40$) occur **92.5% Monday–Friday** (`37/40`; all single-day Primary Sat–Sun vs. Mon–Fri $IRR = 0.25\times, p = 0.0008$), while multi-day windows ($n = 25$) bridge weekends/holidays (`60%` touch Sat–Sun), consistent with occupancy-driven residential burglary windows.

5. **Null Regional Hawkes Self-Excitation, Like-for-Like Poole Police.uk Volume (`249 → 151 → 209`), and Fragility of December Regional Interactions:**  
   - **Appeal Corpus Seasonality & Point-Process Models:** Historical Primary appeals surge in **November** (**15 events, $IRR = 2.62\times, p = 0.0029$**) while `Dec 15–31` contains only **1** historical Primary record ($IRR = 0.26\times, p = 0.275$), heavily affected by publication-lag right-censoring (median **6.0 d**, IQR **3–47 d**) and holiday press-office pauses. Regional **Hawkes self-excitation is indistinguishable from zero** (Primary $\hat{\eta} = 0.018$, parametric bootstrap LRT $p = 0.479$; one-per-source $\hat{\eta} = 0.011, p = 0.521$; Seasonal+Trend Hawkes $\hat{\eta} = 0.000, p = 1.000$); Homogeneous Poisson wins AIC/BIC (`656.2 / 658.6`, time-rescaling KS $p = 0.730$).
   - **Official Police.uk 36-Month Volume (`2023-11` to `2026-10`, 6,753 Dorset / 1,402 Poole burglaries):** Overall Dorset volume declined **−12.7%/yr** ($p < 0.0001$) and Poole declined **−9.1%/yr** ($p = 0.010$), with confirmed NB2 overdispersion in BCP ($p = 0.0007$), Dorset Council ($p = 0.0026$), East Dorset ($p = 0.021$), North Dorset ($p = 0.017$), and Poole South ($p = 0.048$). Comparing **like-for-like June–October totals**, Poole moved **`249` (2024) → `151` (2025) → `209` (2026)**: **+38.4% year-on-year** above the 2025 trough, but still **−16.1% below 2024** (avoiding any misleading cross-season comparison against Sep–Dec 2025).
   - **Fragility of the December Interaction (Peer-Review Refit):** Poole itself shows **no December spike** (adjusted IRR **0.97×**, $p = 0.799$). Although a joint NB2 model with a *shared* annual harmonic initially yielded a nominal Poole vs. North Dorset December interaction ($IRR = 0.654, p = 0.0403$), **independent sensitivity refits prove this result is fragile and rests on only 3 Decembers (`2023-12`, `2024-12`, `2025-12`)**: allowing **area-specific seasonal cycles** weakens it to **$IRR = 0.697, p = 0.1165$**, and **leave-one-December-out (LODO)** refits yield **$p = 0.0652$–$0.1273$** under shared seasonality (**$p = 0.1335$–$0.2309$** under area-specific cycles). Likewise, Dorset Council's standalone December indicator (`1.27×, p = 0.026`) drops to **$1.13\times$ ($p = 0.329$)** when `2024-12` alone is omitted. **Do not treat these 36-month counts as establishing a regional December effect.**
   - **Expanded-Corpus Sensitivity Pass (`81 Primary`, `102 Broad`, `104 Broad + Bordering`):** All core spatiotemporal conclusions remain stable across all three quarantined expansion tiers (0/42 stratified Knox FDR cells, null Hawkes $p \ge 0.42$, persistent November surge and midweek single-day asymmetry).

---

## Methodological Guardrails & Exploratory vs. Confirmatory Separation

* **Zero Offender-Origin, Identity, or Intent Inference:** KDE surfaces, Standard Deviational Ellipses, highway distances, and clock windows describe **reported incident proxies** only. They never identify offender home anchors, individuals, exact burglary entry times within multi-hour windows, or offender motive.
* **Confirmatory vs. Exploratory Distinction:**
  * *Confirmatory checks:* (1) Quantifying exact town-proxy Haversine deviations from the legacy 10 km integer grid; (2) Testing date-adjusted darkness/post-dusk shares while accounting for interval censoring; (3) Testing NB2 overdispersion and multi-year trend in official 36-month Police.uk series.
  * *Exploratory scans:* Multi-scale 42-cell Knox matrices, 20-ring near-repeat tables, within-corpus highway contrasts, day-of-week & holiday checks, subgroup Hawkes fits, and Poole vs. North Dorset December interactions. Multi-cell tables are controlled via **Benjamini-Hochberg FDR ($q$)**, **Holm-Bonferroni FWER**, and **global max-$Z$ omnibus permutation tests**, and fragile subgroup signals (e.g., Poole vs. North Dorset December interaction; Dorset-only Hawkes flicker) are explicitly flagged as non-robust.
* **No P-Value Ratios Across Distinct Tests:** Pooled vs. stratified Knox tests (and single-test vs. multi-scale scans) answer **different statistical questions**; we never divide p-values across distinct tests to assert a numerical "bias multiplier."
* **Strict Separation of Frozen vs. Expanded Data:** All primary figures and tables use the exact frozen 24 Dec 2026 baseline (`79` Primary / `99` Broad / `1` Reference). The quarantined regional expansion ([`corpus_expansion_public.json`](../data/deep_analysis/corpus_expansion_public.json)) is reported separately in Section 5.

---

## 1. Geodesic Geometry vs. 10 km Grid Audit, Directional Anisotropy & Highway Corridors

![Spatial Corridors, Grid Error Audit, and Trunk Road Proximity](../figures/fig_spatial_corridors.png)

### 1.1 Exact Town-Proxy Geodesic Audit of the Legacy 10 km Integer Grid

The frozen study (`prepare.py`) projected each town from `towns.txt` onto a rounded 10 km Cartesian grid (`x = round((lon + 4.5)*70/10)*10`, `y = round((lat - 50.2)*111/10)*10`) and merged Poole sub-localities (`Poole · Canford Heath East`, `Poole · Penn Hill`) into `[180, 60]`. Using verified town/suburb-centroid WGS84 coordinates (`data/deep_analysis/geocoded_towns.json`, 115/115 IDs covered) and exact spherical Haversine distance ($R = 6371.0088\text{ km}$), Table 1 quantifies the distance errors (remembering that both methods operate on **town-centre proxies**, not street addresses).

| Pair Cohort | Pairs ($M$) | Signed Bias (Grid − Exact) | MAE (km) | RMSE (km) | 95th Pct \|Err\| | Max \|Err\| (km) | Reclassified @20 km | Reclassified @30 km | Reclassified @50 km |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Broad Historical** (`n = 99`) | 4,851 | −0.82 km | 3.41 | 4.19 | 8.21 km | 11.90 | **73** (46 FP / 27 FN; 15.8%) | **89** (50 FP / 39 FN; 13.1%) | **173** (103 FP / 70 FN; 11.4%) |
| **Primary Historical** (`n = 79`) | 3,081 | −0.83 km | 3.48 | 4.26 | 8.33 km | 11.90 | **50** (34 FP / 16 FN; 16.8%) | **62** (39 FP / 23 FN; 13.9%) | **111** (59 FP / 52 FN; 11.5%) |
| **Reference `DOR-15` Pairs** | 99 | **−2.07 km** | 3.48 | 4.34 | — | 10.38 | **0** (0 FP / 0 FN) | **1** (1 FP / 0 FN) | **4** (4 FP / 0 FN) |

*Key Concrete Reclassifications:*
* **Frozen Strict Screen (`analysis.py`: same premises type + shared feature-role + `max_days <= 90`):** At **30 km**, exact town-proxy Haversine shifts the observed count from **15 → 16** in Primary (and **17 → 18** in Broad) by gaining `HAM-H26`/`HAM-H25` (Southsea–Petersfield, 87 d: grid 31.62 km → exact **25.87 km**). At **20 km**, exact Haversine gains `HAM-H25`/`HAM-H01` (Petersfield–Bishop's Waltham: 22.36 → **19.95 km**) and drops `HAM-H31`/`HAM-H30` (Broad: Horndean–Southampton 20.0 → **28.27 km**). At **50 km**, five Primary strict-90d pairs flip, including both Poole–Warsash pairs (`DOR-H08`/`HAM-H10` and `DOR-H02`/`HAM-H10`: grid 41.23 km → exact **50.50 km**, dropped at 50 km).
* **Reference (`DOR-15`, Poole area) Distance Compression:** Because Poole (`50.7167, -1.9833`) and Bournemouth (`50.720, -1.880`) shared cell `[180, 60]`, the legacy grid systematically underestimates distances east from Poole:
  * **Poole → Bournemouth:** grid `0.0 km` vs. exact **7.28 km** (OSRM road **9.53 km**, 16.2 min).
  * **Poole → West Moors:** grid `10.0 km` vs. exact **13.77 km** (road **18.11 km**, 21.6 min).
  * **Poole → Ringwood:** grid `14.14 km` vs. exact **19.79 km** (road **26.09 km**, 27.5 min).
  * **Poole → Lymington (`HAM-H19`):** grid `30.0 km` → exact **31.35 km** (dropped outside 30 km).
  * **Poole → Stalbridge (`DOR-H18`/`08`/`14`):** grid `36.06 km` vs. exact **38.71 km** (OSRM road **47.85 km**, **51.6 min** drive).
  * **Poole → Warsash / Eastleigh / Horton Heath (`HAM-H10`, `HAM-02`, `HAM-07`, `HAM-03`):** grid `41.2–50.0 km` → exact **50.50–55.10 km** (all 4 dropped outside 50 km).
* **Road-Network Detour Factor:** Across 90 Broad records $> 5\text{ km}$ from Poole with OSRM driving routes, the road-to-geodesic ratio has median **1.290×** (mean 1.302×, IQR **1.228–1.388×**).

### 1.2 Directional Anisotropy (Standard Deviational Ellipses & Axial Bearings)

Yuill's Standard Deviational Ellipse (SDE) on exact local metric coordinates reflects Southern England's **ENE–WSW** geographic spine:

| Cohort / Subset | $n$ | Centroid (Lat, Lon) | $\sigma_{\text{major}}$ (km) | $\sigma_{\text{minor}}$ (km) | Anisotropy ($\sigma_1/\sigma_2$) | Eccentricity | Principal Axis Bearing |
|---|---:|---|---:|---:|---:|---:|---|
| **Primary All** | 79 | 50.964°N, 1.970°W | 62.61 | 27.49 | **2.28** | 0.899 | **76.7° / 256.7°** (ENE–WSW) |
| **Primary (County-Equal Weighted)** | 79 | 50.993°N, 2.377°W | 65.11 | 31.30 | **2.08** | 0.877 | **76.1° / 256.1°** (ENE–WSW) |
| **Broad All** | 99 | 50.969°N, 2.011°W | 64.07 | 30.19 | **2.12** | 0.882 | **78.4° / 258.4°** (ENE–WSW) |
| **Primary Watch** | 48 | 50.936°N, 1.990°W | 66.80 | 27.06 | **2.47** | 0.914 | **71.8° / 251.8°** (ENE–WSW) |
| **Primary Safe** | 30 | 50.986°N, 1.922°W | 60.27 | 28.03 | **2.15** | 0.885 | **82.8° / 262.8°** (ENE–WSW) |
| **Primary Medal** | 6 | 50.931°N, 2.284°W | 68.69 | 29.32 | **2.34** | 0.904 | **65.4° / 245.4°** (ENE–WSW) |
| **Dorset Primary** | 21 | 50.795°N, 2.120°W | 17.61 | 11.14 | 1.58 | 0.774 | **118.6° / 298.6°** (WNW–ESE) |
| **Hampshire Primary** | 32 | 51.016°N, 1.137°W | 25.16 | 12.40 | 2.03 | 0.870 | **33.9° / 213.9°** (NNE–SSW) |

*Interpretation:* County-equal weighting preserves the orientation (**76.1° vs. 76.7°**), showing that regional elongation follows the east-west geometry of the five-county coastline and settlement belt rather than Hampshire sample weight alone. Pairwise bearings between non-zero-distance Primary pairs within 50 km and 90 days ($n = 96$) average **72.0°** (axial $2\theta$ Rayleigh $\bar{R} = 0.169$, $p = 0.064$).

### 1.3 Proximity to Major Arterial Highways (Corridor vs. Settlement Confounding)

* **Reference `DOR-15` (Poole town proxy):** **1.26 km** to **A35**, **8.20 km** to **A338**, **8.87 km** to **A31**.
* **Land-Uniform Null Caveat:** Primary town proxies lie median **3.79 km** (IQR 1.26–10.79 km; 57.0% $\le 5\text{ km}$, 72.2% $\le 10\text{ km}$) from the 7 core corridors (`A31/A35/A338/M27/M3/A303/M5`) vs. **10.40 km** for 10,000 uniform land points ($p < 10^{-8}$). Because Southern England's population centres sit directly along trunk roads, uniform land sampling reflects settlement geography rather than differential offender highway targeting.
* **Within-Corpus Category Contrasts (Controlling for Settlement Geography):**

| Within-Corpus Contrast | Group 1 Median (km, $n$) | Group 2 Median (km, $n$) | 7-Hwy Raw $p$ | 7-Hwy BH-FDR $q$ | 10-Hwy Sensitivity (+A38/A350/M4) |
|---|---:|---:|---:|---:|---|
| Watch vs. non-Watch (Primary) | 4.04 (48) | 3.79 (31) | 0.737 | 0.884 | No difference |
| Safe vs. non-Safe (Primary) | 3.51 (30) | 4.58 (49) | 0.243 | 0.549 | No difference |
| **Medal vs. non-Medal (Primary)** | 10.31 (6) | 3.65 (73) | 0.020 | **0.118 (NS)** | **4.12 vs. 2.96 km ($p = 0.853$)** |
| Grinder vs. non-Grinder (Broad) | 19.27 (5) | 3.67 (94) | 0.306 | 0.549 | $p = 0.169$ (NS) |
| Home vs. Business (Primary) | 4.49 (54) | 3.51 (13) | 0.366 | 0.549 | No difference |
| Linked Series vs. Unlinked (Broad) | 2.21 (12) | 3.79 (87) | 0.962 | 0.962 | No difference |
| **Disjoint Loot Kruskal-Wallis (4 grps)** | — | — | 0.042 | — | **$H = 0.38, p = 0.943$ (NS)** |

*Takeaway:* No loot or premises-type category shows differential highway proximity after FDR adjustment, and adding the three omitted trunk corridors (`A38` Exeter–Plymouth, `A350` Poole–M4, `M4` Bristol–Swindon) removes the raw 7-highway medal difference completely ($p = 0.853$, KW $p = 0.943$), with **87.3%** of Primary town proxies within 10 km of the 10-corridor network (median **3.51 km**).

---

## 2. Multi-Scale Space-Time Interaction Diagnostics (Zero Cherry-Picking)

![Multi-Scale Knox Matrices, Diggle D-Function, and Near-Repeat Decay Rings](../figures/fig_knox_spacetime_heatmap.png)

### 2.1 Multi-Scale Knox Matrices (42 Scales × 10,000 Permutations): Pooled vs. Stratified Questions

Every subset was evaluated across all 42 cutoffs ($s \in \{5, 10, 15, 20, 30, 50, 75\}\text{ km} \times t \in \{7, 14, 30, 60, 90, 180\}\text{ days}$) using exact town-proxy Haversine distances, multiple interval-gap definitions (`min`, `mid`, `max`), BH-FDR ($q$), Holm-Bonferroni, and a global simultaneous max-$Z$ omnibus test. Note that the **pooled** and **stratified** permutation tests answer **different statistical questions**: pooled asks whether the full 5-county archive is jointly uniform in space and time (which is sensitive to county-by-year reporting volume shifts), whereas stratified `(county, year)` asks whether fine-scale space-time interaction exists *within* each county and year after conditioning on county-year archive totals.

| Subset & Gap Mode | Null Model | $n$ | Raw $p < .05$ (/42) | BH-FDR $q < .05$ | Holm $p < .05$ | Omnibus Max-$Z$ $p$ | Peak Scale ($O/E$, raw $p$, FDR $q$) |
|---|---|---:|---:|---:|---:|---:|---|
| **Primary All (`max`)** | **Stratified (County×Year)** | 79 | 3 | **0** | **0** | **0.1058** | 10 km / 180 d ($1.36\times$, $p=.010$, $q=.420$) |
| Primary All (`mid`) | Stratified (County×Year) | 79 | 5 | **0** | **0** | **0.1093** | 10 km / 180 d ($1.36\times$, $p=.009$, $q=.374$) |
| Primary All (`min`) | Stratified (County×Year) | 79 | 3 | **0** | **0** | **0.1360** | 10 km / 180 d ($1.34\times$, $p=.012$, $q=.389$) |
| *Primary All (`max`)* | *Pooled (Unstratified)* | 79 | *17* | ***5*** | ***3*** | ***0.0185*** | *75 km / 90 d ($1.23\times$, $p=.0007$, $q=.013$)* |
| *Primary All (`mid`)* | *Pooled (Unstratified)* | 79 | *18* | ***7*** | ***3*** | ***0.0153*** | *5 km / 7 d ($7.58\times$, $p=.007$, $q=.049$)* |
| **Same Premises Type + Shared Role (`max`)** | **Stratified (County×Year)** | 79 | 1 | **0** | **0** | **0.3094** | 5 km / 180 d ($1.55\times$, $p=.035$, $q=.725$) |
| *Same Premises Type + Shared Role (`max`)* | *Pooled (Unstratified)* | 79 | *11* | *0* | *0* | *0.0430* | *20 km / 30 d ($3.19\times$, $p=.0035$, $q=.137$)* |
| **Primary Watch-Only (`max`)** | **Stratified (County×Year)** | 48 | 0 | **0** | **0** | **0.3646** | 5 km / 30 d ($3.26\times$, $p=.103$, $q=.670$) |
| **Primary Safe-Only (`max`)** | **Stratified (County×Year)** | 30 | 0 | **0** | **0** | **0.6376** | 10 km / 180 d ($1.16\times$, $p=.215$, $q=1.000$) |
| **Primary One-Per-Source (`max`)** | **Stratified (County×Year)** | 77 | 1 | **0** | **0** | **0.1296** | 10 km / 180 d ($1.37\times$, $p=.012$, $q=.487$) |
| **Broad All (`max`)** | **Stratified (County×Year)** | 99 | 4 | **0** | **0** | **0.2218** | 10 km / 180 d ($1.20\times$, $p=.017$, $q=.463$) |

**Empirical County × Year Archive Distribution Explaining the Pooled vs. Stratified Difference:**

| County | 2022 | 2023 | 2024 | 2025 | 2026 | Primary Total | Broad Total | Temporal Concentration |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Hampshire** | 10 | 7 | 9 | 3 | 3 | 32 | 37 | **81.3% in 2022–2024** |
| **Dorset** | 4 | 4 | 1 | 4 | **8** | 21 | 25 | **57.1% in 2025–2026 (38% in 2026)** |
| **Devon** | 1 | 2 | 2 | 4 | 2 | 11 | 14 | Mid/late-weighted |
| **Wiltshire** | 3 | 4 | 0 | 2 | 2 | 11 | 15 | 63.6% in 2022–2023 |
| **Somerset** | 1 | 0 | 1 | 1 | 1 | 4 | 8 | Sparse |

### 2.2 Mantel, Partial Mantel, Diggle $D_0(s,t)$ & Near-Repeat Decay Rings

* **Mantel & Partial Mantel Tests (10,000 permutations, Primary $n = 79$):**
  * Unstratified `log(1 + D_S)` vs. `log(1 + D_T)`: $r = +0.0593$ ($p = 0.009$), Spearman $\rho = +0.0599$ ($p = 0.037$).
  * **Controlling for `same_county` (Partial Mantel):** **$r = -0.0091$ ($p = 0.791$)**, $\rho = +0.0234$ ($p = 0.420$).
  * **Within-County Stratified Mantel:** linear space-time $r = +0.0331$ ($p = 0.575$), log-log $r = +0.0593$ ($p = 0.099$).
  * **Feature-Dissimilarity Correlations (Jaccard & IDF-weighted):** Space vs. feature dissimilarity $r = -0.010$ ($p = 0.834$; IDF $r = -0.021, p = 0.582$); time vs. feature dissimilarity $r = +0.019$ ($p = 0.551$).
* **Space-Time Ripley's $K$ / Diggle $D_0(s,t)$ (1,000 permutations across $s \in [5, 75]\text{ km}$, $t \in \{14, 30, 60, 90\}\text{ d}$):**
  * Pooled null: $\sum Z = 78.47$ ($p = 0.006$), $\max Z = 4.03$ ($p = 0.013$).
  * **Stratified `(county, year)` null:** Primary $\sum Z = 13.66$ (**$p = 0.299$**), $\max Z = 2.07$ (**$p = 0.332$**); One-Per-Source $\sum Z = 5.09$ (**$p = 0.414$**); Broad $\sum Z = 18.80$ (**$p = 0.212$**).
* **Near-Repeat Victimization Decay Rings (Stratified Null, 20 Disjoint Rings):**
  * In `Primary All`, the tightest ring (`0–5 km × 0–14 d`) shows $O = 3$ vs. $E = 1.21$ (**$O/E = 2.49\times$**, raw $p = 0.079$, FDR $q = 0.57$; exact same-town `0 km × 0–14 d`: $O = 3$ vs. $E = 1.03$, $O/E = 2.91\times$, raw $p = 0.040$, FDR $q = 0.50$).
  * **One-Per-Source Deduplication (`n = 77`):** Drops `0–5 km × 0–14 d` from **$2.49\times \to 1.25\times$**. Across all 20 disjoint rings, **0/20** reach BH-FDR $q < 0.05$.

---

## 3. Circadian, Astronomical Darkness & Calendar Seasonality Forensics

![Circadian Polar Clock, Local Sunset Alignment, and Regime Enrichment](../figures/fig_circadian_twilight.png)

### 3.1 Descriptive Astronomical Context for `DOR-15` (Poole, 22–23 Dec 2026)

Computed via two-pass NOAA solar ephemeris at Poole (`50.71667°N, -1.98333°W`, Europe/London GMT/BST):
* **22 Dec 2026:** Sunset = **16:05 GMT** (`965.3 min`), Civil Dusk ($-6^\circ$) = **16:45 GMT** (`1004.7 min`).
* **23 Dec 2026:** Civil Dawn = **07:29 GMT**, Sunrise = **08:08 GMT**.
* **`DOR-15` Reported Window (`16:00` 22 Dec → `10:15` 23 Dec; 18 h 15 m = 1,095 min):** Starts 5.3 minutes before sunset and 44.7 minutes before civil dusk; spans **88.0%** (963 min) astronomical darkness, **80.7%** (884 min) civil darkness, **34.3%** (375 min) post-dusk evening (16:45–23:00), **38.4%** (420 min) late night (23:00–06:00), and **12.0%** (132 min) daylight.
* **Evidentiary Limit:** An 18 h 15 m overnight absence window beginning near winter sunset is **purely descriptive**—it reflects when the property was left unattended and discovered, and **cannot establish when entry actually occurred or imply offender intent**.

### 3.2 Darkness vs. Daylight & Three-Regime Tests (All Premises vs. Residential Homes Only)

Applying `stalbridge/poole.py`'s strict clock filter (excluding all 7 report-time/phone-call/multi-visit records and `DOR-H08`'s report timestamp), **40 Primary** (`26` residential Homes; `26` short $\le 4\text{ h}$, `21` sharp $\le 1\text{ h}$) and **52 Broad** (`36` short $\le 4\text{ h}$, `29` sharp $\le 1\text{ h}$) incidents provide single numeric sub-24h windows. Every cohort is tested against its own **exact date- and latitude-specific night length** via 10,000 Monte Carlo interval draws.

| Cohort ($n$ clock $<24$h) | Regime | Strict Inside / Compat. Upper | MC Draw Mean (95% CI) | Date-Adj. Expected | Rate Ratio ($O/E$) | Two-Sided $p$ (Upper $p$) |
|---|---|---:|---:|---:|---:|---:|
| **Primary Homes Only** ($n = 26$) | Astro Dark (Sunset–Sunrise) | 10 / 15 | 47.7% (42.3–53.8%) | 51.6% | 0.93× | **0.689** (0.785) |
| | Civil Dark (Dusk–Dawn) | 7 / 15 | 42.2% (34.6–50.0%) | 46.5% | 0.91× | **0.682** (0.741) |
| | **Post-Dusk Eve (Dusk–23:00)** | **4 / 11** | **23.9% (19.2–30.8%)** | **16.8%** | **1.42×** | **0.422** (0.268) |
| | Late Night (23:00–Dawn) | 3 / 7 | 18.3% (11.5–23.1%) | 29.7% | 0.62× | **0.289** (0.924) |
| | Civil Daylight (Dawn–Dusk) | 11 / 19 | 57.8% (50.0–65.4%) | 53.5% | 1.08× | **0.695** (0.413) |
| **Primary All Premises** ($n = 40$) | Astro Dark (Sunset–Sunrise) | 19 / 28 | 61.4% (55.0–67.5%) | 53.3% | 1.15× | 0.255 (0.154) |
| | Civil Dark (Dusk–Dawn) | 16 / 28 | 57.3% (50.0–62.5%) | 48.2% | 1.19× | 0.256 (0.151) |
| | **Post-Dusk Eve (Dusk–23:00)** | **9 / 20** | **29.8% (25.0–35.0%)** | **17.9%** | **1.66×** | **0.055** (0.042) |
| | Late Night (23:00–Dawn) | 6 / 15 | 27.5% (22.5–32.5%) | 30.3% | 0.91× | 0.735 (0.700) |
| | Civil Daylight (Dawn–Dusk) | 12 / 24 | 42.7% (37.5–50.0%) | 51.8% | 0.82× | 0.252 (0.917) |
| **Broad All Premises** ($n = 52$) | Astro Dark (Sunset–Sunrise) | 28 / 38 | 64.9% (59.6–69.2%) | 53.4% | 1.22× | 0.080 (0.0495) |
| | Civil Dark (Dusk–Dawn) | 25 / 38 | 61.5% (55.8–65.4%) | 48.2% | 1.28× | 0.057 (0.032) |
| | **Post-Dusk Eve (Dusk–23:00)** | **13 / 25** | **30.8% (26.9–36.5%)** | **17.7%** | **1.74×** | **0.014** (0.011) |
| | Late Night (23:00–Dawn) | 11 / 20 | 30.7% (26.9–34.6%) | 30.5% | 1.01× | 1.000 (0.532) |
| **Primary Safe** ($n = 17$) | Civil Dark (Dusk–Dawn) | 9 / 13 | 70.3% (58.8–76.5%) | 51.5% | 1.36× | 0.128 (0.077) |
| | Post-Dusk Eve (Dusk–23:00) | 5 / 9 | 35.4% (29.4–41.2%) | 20.0% | 1.77× | 0.125 (0.105) |

*Circular Tests & Premises-Type Nuance:*
* **Primary Homes Only (`short <= 4 h`, $n = 17$):** Circular mean **17:24**, $\bar{R} = 0.354$, Rayleigh **$p = 0.118$**, Kuiper $p = 0.259$, Rao $p = 0.727$; 3-regime $\chi^2 = 2.10, p = 0.351$. Residential burglaries in the corpus span **both** daytime commuter absences (57.8%) and post-dusk evenings (23.9%), with late night (23:00–dawn) lower at 18.3% ($p = 0.289$).
* **All Premises Combined (`Primary short <= 4 h`, $n = 26$ / `Broad short <= 4 h`, $n = 36$):** Including commercial/business safe and outbuilding attacks sharpens the evening signal: Primary short $\le 4\text{ h}$ circular mean **19:27** (Rayleigh $p = 0.021$, Kuiper $p = 0.090$; 3-regime $\chi^2 = 6.35, p = 0.042$), sharp $\le 1\text{ h}$ ($n = 21$) sunset-relative mean **+3.61 h** (Rayleigh $p = 0.038$); Broad short $\le 4\text{ h}$ ($n = 36$) wall-clock mean **20:58** (Rayleigh $p = 0.0042$, Kuiper $p = 0.0130$) and sunset-relative mean **+3.59 h** (Rayleigh $p = 0.0117$, Rao $p = 0.0024$, Kuiper $p = 0.0105$).
* **Qualitative Non-Numeric Context:** Of the 8 excluded Primary records with text-only timing, 7/8 (87.5%) cite dark periods ("Evening", "Overnight", "Early hours", "While occupants slept") vs. 1 daytime ("Around midday"). Even so, because **residential-only post-dusk enrichment is statistically non-significant ($p = 0.422$)**, clock timing should be treated strictly as descriptive context, not proof of early-evening entry in `DOR-15`.

### 3.3 Calendar Seasonality, Day-of-Week Asymmetry & Pre-Christmas Incidence Audit

* **Monthly Seasonality (Primary $n = 79$, 1,826 exposure days, `2021-12-25` to `2026-12-24`):**
  * Counts Jan–Dec: `[5, 9, 4, 4, 8, 4, 6, 6, 7, 7, 15, 4]` (Broad: `[10, 11, 4, 5, 10, 5, 8, 8, 9, 9, 16, 4]`).
  * **November Surge (Exploratory):** **15** Primary incidents in November (vs. 6.5 expected) → **$IRR = 2.62\times$** (95% CI 1.39–4.65, exact $p = 0.0029$; Broad: 16 events, $IRR = 2.15\times, p = 0.0085$).
  * **Winter (Oct–Feb) vs. Summer (Apr–Aug):** Primary 40 vs. 28 → $IRR = 1.45\times$ (95% CI 0.87–2.43, $p = 0.146$); complete uncensored years `2022–2025` ($n = 63$): $IRR = 1.43\times$ ($p = 0.197$). Omnibus monthly MC $\chi^2$ $p = 0.090$, Roger $p = 0.227$, Edwards $p = 0.239$, circular DOY Rayleigh $p = 0.138$ (peak ~06 Nov).
* **Late-December Window (`Dec 15–31`) & Publication-Lag Right-Censoring:**
  * Only **1** historical Primary/Broad record (`HAM-H12`, 16 Dec 2022) falls in `Dec 15–31` across 85 exposure days ($IRR = 0.26\times$, $p = 0.275$; sensitivity incl. `DOR-15`: 2 events, $IRR = 0.53\times, p = 0.591$).
  * **Publication-Lag Audit ($n = 66$ dated Primary records):** Median lag from incident end to first public appeal is **6.0 days** (IQR **3.0–46.8 days**; 90th pct **188 days**; 56.1% $\le 7\text{ d}$, 68.2% $\le 14\text{ d}$, 28.8% $> 30\text{ d}$). Combined with official Police.uk Poole December volume remaining flat (`0.97×`, Section 4.2), the late-December appeal trough reflects right-censoring and holiday press-office slowdowns rather than an absence of late-December burglaries.
* **Day-of-Week Occupancy Pattern (Exploratory):**
  * **Single-Day Primary (`window = 0`, $n = 54$):** `Mon=7, Tue=12, Wed=13, Thu=10, Fri=7, Sat=3, Sun=2` ($\chi^2 = 13.91$, MC $p = 0.029$; Sat–Sun vs. Mon–Fri $IRR = 0.25\times, p = 0.0008$; Fri–Sun vs. Mon–Thu $IRR = 0.38\times, p = 0.0022$). Single-day **Homes ($n = 40$)** occur **92.5% Monday–Friday** (`37/40`).
  * **Multi-Day Windows (`window >= 1`, $n = 25$):** 72% start Thu–Sun and **60% (15/25)** span a weekend—consistent with multi-day away windows such as `DOR-15` (Tue 22 → Wed 23 Dec).

---

## 4. Temporal Point-Process & Official Police.uk Volume Modeling

![Monthly Seasonality, Day-of-Week, Hawkes Process Fit, and Police.uk NB2 GLM](../figures/fig_seasonality_hawkes.png)

### 4.1 Continuous-Time Point-Process Comparison (HPP vs. Seasonal NHPP vs. Hawkes)

Because $\alpha = 0$ lies on the boundary of parameter space and decay $\beta$ is unidentifiable under $H_0$, we evaluate Hawkes self-excitation via **exact parametric bootstrap LRTs** (300–500 simulated HPP trajectories) plus **50-draw interval-censoring sensitivity**.

| Cohort ($n$) | Inter-Arrival CV (Disp. 30d) | M1 HPP AIC / BIC (KS $p$) | M2 Seasonal NHPP AIC / BIC (LRT $p$, Peak, P/T) | M3 Hawkes Exp AIC / BIC ($\hat{\eta}$, $t_{1/2}$, Boot LRT $p$) | M4 Seas+Trend+Hawkes ($\hat{\eta}$, LRT $p$) |
|---|---:|---|---|---|---|
| **Primary All** (79) | 0.91 (0.89) | **656.2 / 658.6** (.730) | 656.2 / 663.3 ($p = .137$, ~06 Nov, 1.90×) | 660.0 / 667.1 ($\hat{\eta} = .018$, 1.0 d, **$p = .479$**) | $\hat{\eta} = 0.000$ ($p = 1.000$) |
| **One-Per-Source** (77) | 0.88 (0.90) | **643.6 / 645.9** (.416) | 644.6 / 651.6 ($p = .227$, ~09 Nov, 1.75×) | 647.5 / 654.5 ($\hat{\eta} = .011$, 0.9 d, **$p = .521$**) | $\hat{\eta} = 0.000$ ($p = 1.000$) |
| **Broad All** (99) | 0.96 (0.98) | 777.1 / **779.7** (.708) | **777.0** / 784.8 ($p = .129$, ~06 Nov, 1.79×) | 780.7 / 788.4 ($\hat{\eta} = .024$, 0.7 d, **$p = .397$**) | $\hat{\eta} = 0.000$ ($p = 1.000$) |
| **Primary Watch** (48) | 0.82 (0.92) | **447.3 / 449.2** (.767) | 449.6 / 455.2 ($p = .422$, ~17 Oct, 1.72×) | 451.3 / 456.9 ($\hat{\eta} = .000$, —, **$p = 1.000$**) | $\hat{\eta} = 0.000$ ($p = 1.000$) |
| **Primary Safe** (30) | 1.25 (0.85) | 308.5 / **309.9** (.563) | **307.9** / 312.1 ($p = .097$, ~05 Dec, 3.16×) | 312.5 / 316.7 ($\hat{\eta} = .040$, 73 d, **$p = .588$**) | $\hat{\eta} = 0.000$ ($p = 1.000$) |
| **Dorset Primary** (21) | 1.08 (0.95) | **231.6 / 232.6** (.854) | 235.5 / 238.7 ($p = .998$, flat) | 232.2 / 235.3 ($\hat{\eta} = .105$, 0.9 d, $p = .047^*$) | $\hat{\eta} = .104$ ($p = .200$, NS) |

*Synthesis:* Regional inter-arrival times match a Homogeneous Poisson Process closely ($CV = 0.88$–$0.96$, KS $p = 0.67$), and **regional self-excitation is null** across Primary, One-Per-Source, Broad, Watch, and Safe cohorts (interval-censoring MC median $\hat{\eta} = 0.016$). The sole exploratory Dorset-only subgroup flicker ($n = 21$) is not selected by AIC or BIC and vanishes once the annual reporting trend is modeled (`M4` $p = 0.200$).

### 4.2 Official Police.uk 36-Month Burglary Volume Modeling (`2023-11` to `2026-10`) & Sensitivity Audit

Exact analytical-gradient **Poisson vs. Negative Binomial (NB2) vs. Quasi-Poisson GLMs** ($\log\mu_t = \beta_0 + \beta_1 \text{yr}_t + \beta_2\cos\omega m_t + \beta_3\sin\omega m_t + \beta_4 \mathbb{1}[\text{Dec}]$) fitted to the 36-month official Police.uk API series (`data/deep_analysis/police_uk_context.json`) (`2023-11` to `2026-10`, containing exactly **3 Decembers**: `2023-12`, `2024-12`, `2025-12`):

| Geography (36 Months) | Total | Mean / mo | Raw Var/Mean | Quasi $\hat{\phi}$ | NB2 Overdisp. $p$ ($\Delta\text{AIC}$) | Annual Trend (NB2 $p$) | Seasonal LRT (NB2 $p$, Peak, P/T) | December Adj. IRR ($p$) |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| **Dorset Total** | 6,753 | 187.6 | 4.24 | 1.60 | 0.078 (0.0) | **−12.7%/yr** ($<.0001$) | **$p = .0014$** (Jul–Aug, 1.19×) | 1.08× (.172) |
| **BCP Unitary Authority** | 4,411 | 122.5 | 4.43 | 2.23 | **0.0007** (−8.1) | **−14.3%/yr** ($<.0001$) | **$p = .0070$** (Jul, 1.23×) | 0.98× (.824) |
| **Poole Total** | 1,402 | 38.9 | 1.67 | 1.53 | 0.119 (+0.6) | **−9.1%/yr** (.010) | $p = .193$ (Jul, 1.18×) | **0.97× (.799)** |
| — *Poole South* | 813 | 22.6 | 1.74 | 1.66 | **0.048** (−0.7) | −9.3%/yr (.055) | $p = .195$ (Aug, 1.26×) | 0.92× (.633) |
| — *Poole North* | 589 | 16.4 | 0.99 | 0.93 | 1.000 (+2.0) | −8.9%/yr (.062) | $p = .247$ (May, 1.22×) | 1.05× (.772) |
| **Dorset Council (Non-BCP)** | 2,342 | 65.1 | 2.73 | 2.10 | **0.0026** (−5.8) | **−9.4%/yr** (.003) | $p = .237$ (Sep, 1.16×) | 1.27× (.026; LODO $p = .329^*$) |
| **East Dorset** | 573 | 15.9 | 1.92 | 1.86 | **0.021** (−2.1) | **−12.7%/yr** (.029) | $p = .087$ (Jul–Aug, 1.42×) | 1.09× (.692) |
| **North Dorset** | 468 | 13.0 | 1.77 | 1.82 | **0.017** (−2.5) | +2.1%/yr (.770) | $p = .796$ (Dec, 1.12×) | 1.39× (.136) |
| — *North Dorset Rural* | 253 | 7.0 | 1.69 | 1.71 | **0.043** (−1.0) | +10.4%/yr (.277) | $p = .750$ (Jan, 1.19×) | 1.50× (.151) |
| **Stalbridge (3 km radius)** | 17 | 0.47 | 0.91 | 0.99 | 1.000 (+2.0) | +31.9%/yr (.348) | $p = .871$ (flat) | 0.58× (.624) |

**Like-for-Like June–October Annual Volume Context (Avoiding Cross-Season Comparisons):**

| Geography | Jun–Oct 2024 | Jun–Oct 2025 | Jun–Oct 2026 | 2026 vs. 2025 (YoY) | 2026 vs. 2024 (2-Yr) |
|---|---:|---:|---:|---:|---:|
| **Poole Total** | **249** | **151** | **209** | **+38.4%** | **−16.1%** |
| — *Poole South* | 150 | 85 | 128 | +50.6% | −14.7% |
| — *Poole North* | 99 | 66 | 81 | +22.7% | −18.2% |
| **BCP Unitary Authority** | 750 | 532 | 597 | +12.2% | −20.4% |
| **Dorset Total** | 1,092 | 903 | 862 | −4.5% | −21.1% |
| **North Dorset** | 53 | 72 | 56 | −22.2% | +5.7% |

Poole's June–October 2026 volume (`209`) rebounded **+38.4%** from an unusually low June–October 2025 trough (`151`), yet remained **16.1% below June–October 2024 (`249`)**, fully consistent with its 36-month downward trend (**−9.1%/yr**, $p = 0.010$).

**Peer-Review Sensitivity Audit — Why the Poole vs. North Dorset December Interaction Is Fragile (Do NOT Treat as Established):**

| NB2 Model Specification (`Poole` vs. `North Dorset`) | Omitted Month | Decembers Kept | Dec Interaction IRR | 95% CI | Two-Sided Wald $p$ |
|---|---|---:|---:|---|---:|
| **Shared annual seasonal cycle** | None (all 36 m) | 3 | 0.6536 | 0.435 – 0.981 | **0.0403** |
| **Area-specific seasonal cycles (`area×cos`, `area×sin`)** | None (all 36 m) | 3 | 0.6972 | 0.444 – 1.094 | **0.1165 (NS)** |
| Shared cycle — Leave-One-December-Out (LODO) | Omit `2023-12` | 2 | 0.6475 | 0.408 – 1.028 | **0.0654 (NS)** |
| Shared cycle — Leave-One-December-Out (LODO) | Omit `2024-12` | 2 | 0.6755 | 0.408 – 1.119 | **0.1273 (NS)** |
| Shared cycle — Leave-One-December-Out (LODO) | Omit `2025-12` | 2 | 0.6403 | 0.399 – 1.028 | **0.0652 (NS)** |
| Area-specific cycles — LODO range (omitting each Dec) | `2023/24/25-12` | 2 | 0.679 – 0.721 | — | **0.1335 – 0.2309 (NS)** |

*Additional Check (`dorset_council_total` standalone December LODO):* Omitting `2024-12` alone drops Dorset Council's December IRR from `1.27×` ($p = 0.026$) to **`1.13×` (95% CI 0.88–1.45, $p = 0.329$, NS)** (omitting `2023-12`: $1.31\times, p = 0.038$; omitting `2025-12`: $1.40\times, p = 0.007$). Likewise, all formal **Area × Trend** interaction tests are non-significant: Poole vs. Rest-of-Dorset $p = 0.181$, Poole vs. Rest-of-BCP $p = 0.091$, Poole vs. North Dorset $p = 0.155$, Poole vs. Stalbridge 3 km $p = 0.247$. **Bottom line:** With only **3 Decembers** in the series, neither the Poole vs. North Dorset interaction nor the rural Dorset Council December bump is robust to model specification or leave-one-December-out checks and **should not be treated as an established regional December effect**.

---

## 5. Cleanly Separated Expanded-Corpus Sensitivity Pass (`corpus_expansion_public.json`)

Evaluating the strictly separated expansion tiers in `data/deep_analysis/corpus_expansion_public.json`—**Expanded Primary (`n = 81`: +`EXP-HAM-01`, `EXP-DOR-02`)**, **Expanded Five-County Broad (`n = 102`: +`EXP-DOR-01`)**, and **Expanded Broad + Bordering Individual (`n = 104`: +`EXP-OXF-01`, `EXP-WSX-01`)**—confirms stability of all baseline findings:

| Metric | Frozen Primary (79) | Expanded Primary (81) | Frozen Broad (99) | Expanded Broad (102) | Broad + Bordering (104) |
|---|---:|---:|---:|---:|---:|
| **Stratified Knox FDR $q < .05$ (/42)** | **0** ($p_{\text{omn}} = .106$) | **0** ($p_{\text{omn}} = .108$) | **0** ($p_{\text{omn}} = .222$) | **0** ($p_{\text{omn}} = .229$) | **0** ($p_{\text{omn}} = .186$) |
| **Hawkes Branching $\hat{\eta}$ (Boot $p$)** | .018 ($p = .479$) | .015 ($p = .492$) | .024 ($p = .397$) | .025 ($p = .422$) | — |
| **November Surge IRR ($p$)** | 2.62× (.0029) | 2.54× (.0033) | 2.15× (.0085) | 2.08× (.0107) | 2.18× (.0062) |
| **Winter vs. Summer IRR ($p$)** | 1.45× (.146) | 1.48× (.118) | 1.41× (.120) | 1.39× (.136) | 1.38× (.140) |
| **Single-Day DOW MC $p$** | .029 | .033 | .035 | .030 | .020 |
| **All-Premises Civil Dark % ($p_2$)** | 57.3% (.256) | 58.3% (.187) | 61.5% (.057) | 62.3% (.047) | 61.9% (.038) |
| **All-Premises Post-Dusk Eve % ($p_2$)** | 29.8% (.055) | 29.0% (.061) | 30.8% (.014) | 30.2% (.019) | 29.2% (.030) |
| **All-Premises Short $\le 4$ h Rayleigh $p$** | .021 (19:27) | .023 (19:50) | .0042 (20:58) | .0035 (21:13) | .0031 (21:27) |

---

## 6. Key Limitations & Calibrated Operational Implications for Dorset Police

### Methodological Limitations
1. **Severe Ascertainment Sparsity & County-Year Archive Skew:** The 79 Primary appeals represent **<0.1%** of the ~19,000/yr recorded burglaries across the five police force areas (`forces.json`) and are heavily influenced by force-level appeal policies (Hampshire 2022–2024 vs. Dorset Alert 2026).
2. **Town-Centre Proxy Precision:** All coordinates are town/suburb centroids (1–3 km typical uncertainty in large towns) and cannot localize incidents to street level.
3. **Small Subsample Sizes & Publication Right-Censoring:** Only 26 Primary Homes have sub-24h numeric clock windows, Police.uk monthly data span only 3 Decembers (`2023–2025`), and late-December 2026 appeals remain right-censored at the 24 Dec freeze (median publication lag 6 d, IQR 3–47 d).

### Calibrated Implications for Lawful Investigation & Search Support
1. **Treat `DOR-15`'s 18 h 15 m Overnight Window as Full-Window Descriptive Context:** Because residential-only post-dusk enrichment is non-significant (`n = 26`, $RR = 1.42\times, p = 0.422$) and an 18 h 15 m overnight window starting at `16:00` (5 min before sunset) cannot establish actual entry time or offender intent, **CCTV/ANPR/doorbell reviews along Poole's A35/A338/A31 feeders should cover the entire 16:00–10:15 interval**, using the broader all-premises post-dusk evening pattern (`16:45–23:00`) at most as a sensible initial review ordering rather than an exclusionary assumption.
2. **Replace 10 km Grid Cutoffs with Exact Geodesic / Road-Time Catchments (~1.3× Detour Factor):** Regional intelligence or dealer/pawn alerts radiating from Poole should use exact geodesic or OSRM driving radii (30 km geodesic ≈ 39 km road ≈ 35–45 min drive; 50 km geodesic ≈ 65 km road ≈ 50–60 min drive, reaching Stalbridge, Salisbury, Weymouth, and Southampton).
3. **Do Not Assume a Multi-County Contagion Wave or a Regional December Spike:** Neither stratified Knox, Diggle $D_0$, Partial Mantel, nor Hawkes models indicate a regional self-exciting burglary wave, and Police.uk NB2 sensitivity models show **no established December spike in Poole (`0.97×, p = 0.799`)** or robust regional December interaction (`p = 0.117` with area-specific seasonality; `LODO p = 0.065–0.127`). Re-check regional police appeals in mid-January 2027 once the 6–47 day publication lag clears for late-December 2026 offences.
4. **Prioritize Police-Verified Case Intelligence Over Regional Density:** Because global within-stratum space-time clustering is null and public MO similarity does not decay with space or time, case linkage around `DOR-15` requires police-internal scene forensics, ANPR/telecoms, and PNC verification of documented sentencing/release status rather than aggregate press-appeal clustering.
