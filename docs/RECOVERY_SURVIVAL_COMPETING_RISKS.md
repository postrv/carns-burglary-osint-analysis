# Method 5: Empirical Recovery Survival & Competing-Risks Analysis

**Study Focus:** Empirical time-to-recovery, competing disposal/resurfacing pathways, hazard-rate shape, theft-to-recovery distance forensics, and reporting-bias sensitivity across documented UK & Commonwealth stolen military medal and luxury/military watch thefts (2005–2026 primary cohort, $n = 62$; extended all-years sensitivity including 1969–2002 cold cases, $n = 67$).  
**Reference Case Exclusion:** Al Carns' residential burglary (`DOR-15`, Poole area, 22–23 Dec 2026; Dorset Police ref `DOR-20261223-0165`; Crimestoppers `0800 555 111`) is **strictly excluded** from all model fitting to prevent target leakage.  
**Reproducibility:** All statistics, bootstrap intervals ($B = 1{,}000$, deterministic seed `20261224`), parametric MLE fits, and 300-DPI figures are generated end-to-end by [recovery_survival.py](../scripts/deep_analysis/recovery_survival.py) from [recovery_survival_cases.json](../data/deep_analysis/recovery_survival_cases.json) and persisted in [recovery_survival_results.json](../results/recovery_survival_results.json).

---

## 1. Executive Summary

1. **Decisive Rejection of Constant Hazard — Recovery Is Front-Loaded with a Heavy Multi-Year Tail:**  
   Right-censored parametric MLE model comparison across the primary 2005–2026 cohort ($n = 62$: 32 observed recoveries/resurfacings, 30 right-censored unresolved thefts) decisively rejects the constant-hazard **Exponential** model ($\Delta\text{AICc} = 41.90$, Akaike weight $w < 10^{-9}$; Weibull vs. Exponential LRT $\chi^2 = 40.46$, $p = 2.00 \times 10^{-10}$). The Weibull shape parameter is strictly below unity at **$k = 0.445$ (bootstrap 95% CI: $[0.352, 0.583]$)**. Across every structural and bias sensitivity tested, the heavy-tailed **Log-Normal** model ranks first by AICc ($w = 0.589$), followed closely by **Log-Logistic** ($\Delta\text{AICc} = 1.27$, $w = 0.312$, $\beta = 0.552 < 1$) and **Weibull** ($\Delta\text{AICc} = 3.57$, $w = 0.099$). Contrary to a simple "delayed cooling-off surge" hypothesis, aggregate instantaneous recovery hazard peaks immediately post-theft and decays steeply like a power law after Day 90 (with a modest empirical Nelson-Aalen shoulder across Days 45–120 driven by Watch Register dealer flags, police raids, and early anonymous returns), while maintaining a non-zero multi-year/multi-decade resurfacing tail.

2. **Null Aggregate Survival Differences Conceal a Massive Competing-Risks Pathway Divergence Between Medals and Watches ($p = 0.00098$):**  
   Standard Kaplan-Meier Log-Rank tests show **no statistically significant difference in aggregate recovery survival** by item category (3-group $\chi^2 = 0.15, p = 0.930$; medals vs. watches $\chi^2 = 0.02, p = 0.887$), publicity tier ($\chi^2 = 0.29, p = 0.589$), or named/engraved markings ($\chi^2 = 0.33, p = 0.563$). However, Aalen-Johansen competing-risks decomposition exposes *why* those aggregate curves cross and cancel:
   - **Watches (`watches_only`, $n = 26$, 13 recovered):** **100% of primary-cohort watch recoveries (13/13) occurred within 365 days** (`1yr KM = 50.0%`, `3yr KM = 50.0%`, zero recoveries in Years 1–6). **76.9% (10/13)** came via **pawnshops/jewellers (`5/13`)** and **police raids (`5/13`)**; **0.0% (0/13)** were ever dumped or returned via public tips.
   - **Military Medals (`medals_only`, $n = 29$, 16 recovered):** Recovery starts slower (`1yr KM = 31.8%`) but climbs steadily across Years 1–6 (`3yr KM = 50.6%`, `6yr KM > 60%`). **68.8% (11/16)** came via **public tips/dumps/anonymous returns (`6/16`, 37.5%)** and **online marketplaces (`5/16`, 31.3%)**, expanding further into specialist auctions in the multi-decade tail.
   - Comparing channel distributions across recovered `medals_only` vs. `watches_only` yields a highly significant **overall $2\times 5$ contingency divergence ($\chi^2 = 12.44, df = 4, p = 0.0144$)**, significant separation on local dumping/tips (**Fisher's Exact $p = 0.0205$**), and an **Odds Ratio of $36.7$ (Fisher's Exact $p = 0.00098$)** separating `[public_tip_dumped + online_marketplace]` (`11 vs. 3` for medals) from `[pawn_jeweller_retail + police_raid_seizure]` (`1 vs. 10` for watches).

3. **Channel Timing Hierarchy Explains Why Day 1–90 Online Marketplace Silence Is Normal:**  
   Observed channel medians differ markedly (Kruskal-Wallis $H = 8.35, p = 0.0796$):
   - **Pawnshop / Jeweller / Retail:** fastest median **61.0 days** (IQR `20.0–187.5d`, min `1d` — 66.7% of all Day 7 detections).
   - **Police Raid / Linked Seizure:** median **81.0 days** (IQR `28.0–113.0d`, min `3d`).
   - **Public Tip / Dumped / Anonymous Return:** bimodal distribution — rapid panic discards & reward-driven anonymous returns (`11d, 47d, 70d, 76d`) plus late accidental finds (`476d–2,192d`), overall median **276.0 days** (IQR `64.2–1,181.2d`).
   - **Specialist Auction / Dealer:** median **299.0 days** in primary 2005–2026 (`75d–862d`), stretching to **2,318.5 days (~6.3 years)** once 1969–2002 cold-case auction recoveries are included.
   - **Online Marketplaces (eBay / Facebook):** **slowest channel in the 2005–2026 cohort** — median **532.5 days** (IQR `152.5–1,570.2d`, min `121d`), with **`0.0%` cumulative incidence through Day 90** (`0/6` cases). Zero listings on eBay, Vinted, or Gumtree during the first 90 days post-theft is therefore empirically expected rather than evidence of permanent destruction or loss.

4. **Local Discard vs. Inter-Regional Fencing Distance Separation ($p = 0.0231$):**  
   Across $n = 27$ verified UK-domestic town-to-town recovery pairs (primary cohort), overall geodesic Haversine displacement is right-skewed (median **9.07 km**, IQR `0.0–78.1 km`, mean **58.1 km**, max **371.4 km**; 59.3% within 15 km, 18.5% over 100 km). **Dumped/tip recoveries occur overwhelmingly locally (median `0.0 km`, IQR `0.0–3.6 km`, max `27.5 km`)**, significantly closer than commercial/seizure/online channels combined (**median `18.45 km`**, **Mann-Whitney $U = 29.5, p = 0.0231$**; all-years $p = 0.0145$). Meanwhile, organised thefts exhibit rapid long-range displacement (e.g., Derby → Croydon `195.9 km` in 3 days; Brentford → Bournemouth `138.9 km`; Wakefield → Portsmouth `319.6 km`) and confirmed cross-border export (Plymouth → Australia `~17,085 km`; Athens → London `2,392 km`).

5. **Reporting-Bias Honesty ($\rho = 1\times \to 10\times$):**  
   Public news and police press portals disproportionately report *recoveries* and *high-profile appeals* while omitting routine unresolved thefts. Multiplying the right-censored unresolved risk set by $\rho \in \{1\times, 2\times, 3\times, 5\times, 10\times\}$ attenuates implied 1-year recovery probability sharply from **`39.3%` ($\rho = 1\times$)** to **`26.6%` ($2\times$)**, **`20.1%` ($3\times$)**, **`13.5%` ($5\times$)**, and **`7.4%` ($10\times$)** (3-year: `47.6%` → `9.0%`). **Critically, structural operational conclusions remain invariant:** Log-Normal stays #1 by AICc across every $\rho$, Weibull shape stays steeply front-loaded ($k = 0.445 \to 0.385$, all LRT $p < 10^{-4}$), and conditional 1-year channel shares remain virtually identical (`pawn ~29.2%`, `police_raid ~29.1%`, `public_tip ~16.3%`, `specialist_auction ~12.7%`, `online_marketplace ~12.6%`).

---

## 2. Dataset Provenance, Curation Rules & Exclusions

The dataset in [recovery_survival_cases.json](../data/deep_analysis/recovery_survival_cases.json) comprises **67 individually verified, real-world stolen military medal and luxury/military watch cases** backed exclusively by canonical direct HTTPS primary sources (official UK/NZ police releases, CPS/court reporting, UK regional/national news archives, The Watch Register 10-Year Report, and cross-referenced local appeals from the workspace corpus). Zero redirect links, zero synthetic records, zero street addresses, and zero postcodes are included.

### 2.1 Cohort Architecture & Composition

| Cohort / Sensitivity Subset | Total ($n$) | Observed Events ($E=1$) | Right-Censored ($E=0$) | Definition & Purpose |
|---|---:|---:|---:|---|
| **Primary Cohort (`primary_2005_2026`)** | **62** | **32** | **30** | Modern digital-marketplace & Watch Register era thefts (2006–2026), right-censored at `2026-12-24`. Basis for main inference. |
| All-Years Incl. Pre-2005 Cold Cases | 67 | 37 | 30 | Adds 5 verified 1969–2002 multi-decade auction/online recoveries (`SURV-C01`–`SURV-C05`) to evaluate long-tail sensitivity. |
| UK-Only (`2005–2026`) | 60 | 30 | 30 | Excludes Waiouru NZ (`SURV-25`, Lord Ashcroft reward precedent) and Athens→London (`SURV-09`). |
| Exact-Dates-Only (`2005–2026`) | 37 | 11 | 26 | Retains only cases with exact documented theft date AND exact recovery or right-censoring date (eliminates midpoint imputation). |
| Cluster-Deduplicated (`2005–2026`) | 60 | 30 | 30 | Collapses the correlated 2016 Met Flying Squad handler cluster (`MET_HANDLER_2016`: `SURV-08`, `SURV-19`, `SURV-20`) to its single index Hatton Garden detection (`SURV-08`). |

### 2.2 Explicit Methodological Exclusions (Audit Trail)
To avoid contaminating time-to-event estimates with non-thefts, unknown origin dates, or ambiguous partial recoveries, the following prominent cases were audited and **excluded**:
- **Whetstone (Jun 2014) 92yo D-Day veteran medals:** Excluded because Scotland Yard confirmed five days later (`11 Jun 2014`) that the medals were found safe inside the victim's own house (non-theft).
- **Accidental losses (e.g., M6 Toll 2017; Brighton beach 1939):** Excluded as non-criminal losses rather than thefts.
- **Undocumented theft dates (York Acomb police raid Nov 2011; Hereford John McAleese SAS badges seized May 2010):** Excluded because elapsed survival time $T = t_{\text{event}} - t_{\text{theft}}$ cannot be computed without fabricating a theft date.
- **Ambiguous partial-series recoveries (`DEV-H08` Plymouth Nov 2025; `HAM-01` Southampton/Exeter 2026):** Excluded because court press releases did not verify whether the specific military medals/Omega watch were among recovered property.
- **Reference Case (`DOR-15`, Poole, 22–23 Dec 2026):** Strictly excluded to avoid target leakage.

---

## 3. Kaplan-Meier Survival Analysis & Stratified Log-Rank Tests

![Empirical Recovery Survival and Competing-Risks Channel Incidence](../figures/fig_recovery_survival_km_cif.png)

Across the primary cohort ($n = 62$), the overall Kaplan-Meier median time to observed recovery/resurfacing is **1,799 days (~4.9 years; 95% log-log CI lower bound: `365.0 days`, upper bound not reached)**, reflecting the right-censored unresolved half of the sample.

### 3.1 Stratified Survival Milestones & Hypothesis Tests (Primary Cohort, $n = 62$)

| Stratification Variable | Stratum | $n$ | Events | Censored | KM Rec. 30d | KM Rec. 90d | KM Rec. 1yr | KM Rec. 3yr | Weibull $k$ | Log-Rank $\chi^2$ ($p$) | Breslow Early $p$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| **Item Category** | `medals_only` | 29 | 16 | 13 | 6.9% | 17.2% | 31.8% | 50.6% | 0.483 | 3-grp: 0.15 (`0.930`) | `0.798` |
| | `watches_only` | 26 | 13 | 13 | 7.7% | 23.1% | **50.0%** | **50.0%** | 0.413 | M vs W: 0.02 (`0.887`) | `0.556` |
| | `medals_and_watches` | 7 | 3 | 4 | 14.3% | 28.6% | 28.6% | 28.6% | 0.411 | — | — |
| **Publicity Tier** | `national_high_profile` | 21 | 11 | 10 | 0.0% | 19.0% | 33.3% | 48.1% | 0.497 | 0.29 (`0.589`) | `0.519` |
| | `regional_local` | 41 | 21 | 20 | 12.2% | 22.0% | 42.4% | 45.3% | 0.430 | — | — |
| **Named / Engraved** | `True` (named/unit) | 35 | 18 | 17 | 8.6% | 20.0% | 29.0% | 44.2% | 0.466 | 0.33 (`0.563`) | `0.360` |
| | `False` (serialised/unmarked) | 27 | 14 | 13 | 7.4% | 22.2% | 51.9% | 51.9% | 0.432 | — | — |

### 3.2 Interpreting the Null Aggregate Log-Rank Results
The null aggregate Log-Rank results are **substantively meaningful rather than merely underpowered**:
1. **Why `publicity_tier` is null ($p = 0.589$):** High-profile national cases split cleanly into two opposing extremes: (a) **high-publicity medal/museum thefts** that trigger rapid reward-backed anonymous returns (Waiouru 76d, Chelmsford VCs ~47d) or specialist dealer flags (Elgar ~233d), versus (b) **high-profile luxury watch OCG raids** targeting celebrities and London dealers (Tamara Ecclestone, Ashley Cole, Mark Cavendish, Amir Khan, Raheem Sterling, Jack Grealish, 247 Kettles) whose high liquidity enables rapid international exfiltration with **0% recovery despite major national media coverage and multi-decade prison sentences**. Pooling both mechanisms yields a flat aggregate difference.
2. **Why `medals_only` vs. `watches_only` is null on total time ($p = 0.887$) yet massively divergent on channels ($p = 0.00098$):** Watches surge faster in Year 1 (`50.0%` vs. `31.8%` at 365d) and then hit a hard plateau (`50.0%` through Year 6 — zero recoveries after 12 months), whereas medals overtake watches after Year 3 (`50.6%` at 3yr, `60%+` at 5–6yr) via delayed finds and online/auction resurfacing.

---

## 4. Aalen-Johansen Competing-Risks Analysis & Monitoring-Horizon Table

The Aalen-Johansen cause-specific Cumulative Incidence Functions satisfy the exact algebraic identity across all event times:
$$\max_t \left| \sum_{k=1}^{5} \hat{F}_k(t) - \left(1 - \hat{S}_{\text{KM}}(t)\right) \right| = 2.22 \times 10^{-16}.$$

### 4.1 Monitoring-Horizon Table (Primary Cohort, $n = 62$, 1,000-Replicate Bootstrap 95% CIs)

> **Selection-Bias Caveat:** Percentages below reflect the unadjusted public-source sample ($\rho = 1\times$). See Section 7 for attenuation under $2\times$–$10\times$ unobserved silent thefts; **conditional channel shares** (parentheses) remain stable across $\rho$.

| Horizon | Overall Recovered CIF [95% Boot CI] | Public Tip / Dumped CIF (Share) | Pawnshop / Retail CIF (Share) | Police Raid / Seizure CIF (Share) | Online Marketplace CIF (Share) | Specialist Auction / Dealer CIF (Share) |
|---|---:|---:|---:|---:|---:|---:|
| **7 days** | **4.8%** `[0.0, 11.3]` | 0.0% `[0.0, 0.0]` *(0%)* | **3.2%** `[0.0, 8.1]` *(67%)* | **1.6%** `[0.0, 4.8]` *(33%)* | 0.0% `[0.0, 0.0]` *(0%)* | 0.0% `[0.0, 0.0]` *(0%)* |
| **30 days** | **8.1%** `[1.6, 16.1]` | 1.6% `[0.0, 4.8]` *(20%)* | **3.2%** `[0.0, 8.1]` *(40%)* | **3.2%** `[0.0, 8.1]` *(40%)* | 0.0% `[0.0, 0.0]` *(0%)* | 0.0% `[0.0, 0.0]` *(0%)* |
| **90 days** | **21.0%** `[11.3, 32.3]` | **6.5%** `[1.6, 12.9]` *(31%)* | **6.5%** `[1.6, 12.9]` *(31%)* | **6.5%** `[1.6, 12.9]` *(31%)* | 0.0% `[0.0, 0.0]` *(0%)* | 1.6% `[0.0, 4.8]` *(8%)* |
| **180 days** | **29.2%** `[17.9, 40.5]` | 6.5% `[1.6, 12.9]` *(22%)* | 8.1% `[1.8, 14.7]` *(28%)* | **9.7%** `[3.2, 17.7]` *(33%)* | 3.3% `[0.0, 8.3]` *(11%)* | 1.6% `[0.0, 4.8]` *(6%)* |
| **1 year** | **39.3%** `[27.6, 51.5]` | 6.5% `[1.6, 12.9]` *(16%)* | **11.5%** `[4.8, 19.8]` *(29%)* | **11.4%** `[4.8, 19.8]` *(29%)* | 4.9% `[0.0, 11.5]` *(13%)* | 5.0% `[0.0, 11.3]` *(13%)* |
| **3 years** | **47.6%** `[34.6, 60.8]` | 10.5% `[2.5, 19.9]` *(22%)* | **11.5%** `[4.8, 19.8]` *(24%)* | **11.4%** `[4.8, 19.8]` *(24%)* | 7.0% `[1.6, 14.7]` *(15%)* | 7.1% `[1.6, 14.6]` *(15%)* |

### 4.2 Observed Channel Timing & Item-Type Channel Divergence

| Competing Channel | Primary $n$ | Primary Median (Days) | Primary IQR (Days) | Primary Min–Max | All-Years $n$ | All-Years Median (Days) | `medals_only` Count (`3yr CIF`) | `watches_only` Count (`3yr CIF`) |
|---|---:|---:|---|---|---:|---:|---:|---:|
| **Pawnshop / Jeweller / Retail** | 7 | **61.0** | `20.0 – 187.5` | `1 – 365` | 7 | 61.0 | 2 `(7.1%)` | **5** `(19.2%)` |
| **Police Raid / Linked Seizure** | 7 | **81.0** | `28.0 – 113.0` | `3 – 273` | 7 | 81.0 | 1 `(3.5%)` | **5** `(19.2%)` |
| **Public Tip / Dumped / Anon Return** | 8 | **276.0** | `64.2 – 1,181.2` | `11 – 2,192` | 8 | 276.0 | **6** `(19.3%)` | **0** `(0.0%)` |
| **Specialist Auction / Dealer** | 4 | **299.0** | `193.5 – 489.2` | `75 – 862` | 8 | **2,318.5** | 2 `(8.7%)` | 2 `(7.7%)` |
| **Online Marketplace (eBay / FB)** | 6 | **532.5** | `152.5 – 1,570.2` | `121 – 1,962` | 7 | 884.0 | **5** `(12.1%)` | 1 `(3.8%)` |

- **Channel Timing Variation (Primary):** Kruskal-Wallis $H = 8.35, p = 0.0796$ (borderline given $n = 32$ across 5 groups, driven by the ~9× gap between pawnshop median `61d` and online marketplace median `533d`).
- **Medals vs. Watches Channel Composition Divergence:**
  - Full $2\times 5$ contingency test across recovered `medals_only` vs. `watches_only`: **$\chi^2 = 12.44, df = 4, p = 0.0144$**.
  - `public_tip_dumped` vs. other channels (`6/16` medals vs. `0/13` watches): **Fisher's Exact $p = 0.0205$**.
  - `[public_tip_dumped + online_marketplace]` (`11 vs. 3` medals) vs. `[pawn_jeweller_retail + police_raid_seizure]` (`1 vs. 10` watches): **Odds Ratio = $36.7$, Fisher's Exact $p = 0.00098$**.

---

## 5. Parametric Survival Fits & Hazard Shape Evaluation

![Parametric Hazard Forensics, Theft-to-Recovery Distance and Reporting-Bias Sensitivity](../figures/fig_recovery_hazard_distance.png)

To formally evaluate whether stolen-property recovery follows (a) a memoryless constant hazard, (b) a monotonically decreasing front-loaded hazard, or (c) a delayed unimodal "cooling-off" surge (e.g., peaking at 6–18 months), we fitted four right-censored parametric survival families by maximum likelihood.

### 5.1 Parametric Right-Censored MLE Comparison (Primary Cohort, $n = 62$)

| Rank | Model Family | $k$ | Log-Lik ($\ell$) | AIC | AICc | $\Delta\text{AICc}$ | BIC | Akaike Weight ($w$) | Estimated Parameters | Implied Hazard Shape |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| **1** | **Log-Normal** | 2 | **-256.82** | 517.63 | **517.83** | **0.00** | **521.89** | **0.589** | $\mu = 7.177$, $\sigma = 3.106$ | Peaks at `<1d`, heavy power-law decay |
| **2** | **Log-Logistic** | 2 | -257.45 | 518.90 | 519.10 | 1.27 | 523.16 | 0.312 | $\alpha = 1242.5\text{d}$, $\beta = 0.552$ | Monotone decreasing ($\beta < 1$) |
| **3** | **Weibull** | 2 | -258.60 | 521.20 | 521.41 | 3.57 | 525.46 | 0.099 | $k = 0.445$, $\lambda_{\text{sc}} = 3224.4\text{d}$ | Monotone decreasing ($k < 1$) |
| **4** | **Exponential** | 1 | -278.83 | 559.67 | 559.73 | 41.90 | 561.79 | 0.000 | $\lambda = 4.47\times 10^{-4}\text{d}^{-1}$ | Constant hazard (rejected) |

- **Likelihood Ratio Test (Weibull vs. Exponential):** $\chi^2 = 40.46, df = 1, p = 2.00 \times 10^{-10}$; bootstrap 95% CI on Weibull shape $k = [0.352, 0.583]$ — strictly below 1.0.
- **Why Log-Normal & Log-Logistic Beat Weibull ($\Delta\text{AICc} = 2.3$–$3.6$):** Both Log-Normal ($\sigma = 3.11$) and Log-Logistic ($\beta = 0.552 < 1$) possess heavier right tails than Weibull, simultaneously capturing rapid Day 1–90 detections AND multi-year medal/auction resurfacings without over-predicting mid-horizon recoveries.
- **Reconciling Aggregate Front-Loaded Hazard with Channel-Specific Cooling-Off:** Aggregate hazard drops monotonically from `>20%/30d` in Week 1 to `<1%/30d` past Year 1 (with only a modest empirical Nelson-Aalen shoulder across Days 45–120 in Fig. 2B). Crucially, the **"cooling-off" effect IS real inside `online_marketplace` (min `121d`, median `533d`) and `specialist_auction_dealer` (median `299d` primary / `2,319d` all-years)**, but in aggregate hazard it is masked by the far faster initial hazard of pawnshops (`1d–36d`) and police warrants (`3d–121d`).

---

## 6. Theft-to-Recovery Haversine Distance Forensics

Across the primary cohort, **27 recovered cases** have verified UK-domestic town-to-town coordinate pairs (3 additional recovered cases involved cross-border/Commonwealth movements, and 2 had unspecified UK recovery towns).

### 6.1 UK-Domestic Geodesic Haversine Distance by Channel (Primary $n = 27$)

| Channel | UK Domestic $n$ | Median (km) | IQR (km) | Mean (km) | Min–Max (km) | Empirical Spatial Signature |
|---|---:|---:|---|---:|---|---|
| **Public Tip / Dumped / Anon Return** | 7 | **0.0** | `0.0 – 3.6` | 4.9 | `0.0 – 27.5` | Immediate local discard (5/7 same-town; max 27.5 km Barnsley→Eggborough along A19/M62) |
| **Pawnshop / Jeweller / Retail** | 6 | **11.8** | `2.9 – 21.7` | 31.2 | `0.0 – 138.9` | Local/sub-regional high street (0–25 km), plus inter-regional London→Bournemouth (`138.9 km`) |
| **Specialist Auction / Dealer** | 2 | **36.4** | `19.7 – 53.1` | 36.4 | `3.0 – 69.8` | Regional/London trade hubs (expands to median `149.8 km`, max `291.8 km` in all-years $n=4$) |
| **Police Raid / Linked Seizure** | 6 | **78.1** | `25.2 – 86.2` | 74.7 | `0.0 – 195.9` | Travelling OCG & London handler corridors (Milton Keynes/Oxford/Derby → London; Cheshire → W. Midlands) |
| **Online Marketplace (eBay / FB)** | 6 | **66.6** | `2.0 – 271.1` | 137.4 | `0.0 – 371.4` | Nationally dispersed online buyer/dealer chains (Bath→Surrey `125 km`; Wakefield→Portsmouth `320 km`; Warminster→Darlington `371 km`) |
| **All UK Domestic Combined** | **27** | **9.1** | `0.0 – 78.1` | **58.1** | `0.0 – 371.4` | **59.3% within 15 km; 66.7% within 50 km; 18.5% > 100 km** |

- **Local Discard Hypothesis Confirmed:** `public_tip_dumped` median distance (**0.0 km**) is significantly shorter than all other channels combined (**18.45 km**): **Mann-Whitney $U = 29.5, p = 0.0231$** (all-years $n = 29$: `0.0 km` vs. `47.4 km`, **$p = 0.0145$**). Five-group Kruskal-Wallis across UK channels yields $H = 6.20, p = 0.184$ (all-years $H = 7.86, p = 0.097$).
- **Distance vs. Elapsed Time:** Spearman correlation within UK domestic recoveries is null ($\rho = 0.019, p = 0.923$) — long-range movement happens both in **72 hours** (Derby → Croydon `195.9 km` in 3 days) and across **years** (Bath → Surrey `125.4 km` in 5 years).
- **Documented Cross-Border / Commonwealth Transfers (Excluded from UK-Domestic Summary):**
  - `SURV-07`: Plymouth (42 Commando RM) → Sydney/Australia (**~17,085 km**, 862 days, specialist militaria trade).
  - `SURV-09`: Athens → Central London (**2,392 km**, ~365 days, Watch Register hit at London watch trader).
  - `SURV-25`: Waiouru → Auckland, NZ (**302.7 km**, 76 days, solicitor intermediary following Lord Ashcroft NZ$200k reward).
  - `SURV-C05` (pre-2005 cold case): Himachal Pradesh, India → London DNW/Noonans (**6,423 km**, ~10.3 years).

---

## 7. Reporting-Bias Sensitivity ($\rho = 1\times \to 10\times$) & Structural Robustness

### 7.1 Silent-Non-Recovery Selection-Bias Sensitivity
Because media archives and police news feeds under-report routine unresolved residential thefts relative to headline recoveries, we re-estimated weighted KM curves, Aalen-Johansen CIFs, and parametric MLE fits after multiplying every right-censored unresolved case by $\rho \in \{1\times, 2\times, 3\times, 5\times, 10\times\}$ (simulating $2\times$ to $10\times$ as many silently unresolved cases with the same observation-age profile).

| Multiplier $\rho$ | Eff. $n$ (Events / Cens.) | 30d Rec. | 90d Rec. | 1yr Rec. | 3yr Rec. | 1yr Cond. Share (Pawn / Raid / Tip / Online / Auction) | Best AICc Model | Weibull $k$ (LRT $p$) |
|---:|---:|---:|---:|---:|---:|---|---|---:|
| **1×** *(observed)* | 62 (32 / 30) | 8.1% | 21.0% | 39.3% | 47.6% | `29.2% / 29.1% / 16.4% / 12.6% / 12.7%` | **Log-Normal** | **0.445** (`<0.0001`) |
| **2×** | 92 (32 / 60) | 5.4% | 14.1% | 26.6% | 32.3% | `29.2% / 29.1% / 16.4% / 12.6% / 12.7%` | **Log-Normal** | **0.416** (`<0.0001`) |
| **3×** | 122 (32 / 90) | 4.1% | 10.7% | 20.1% | 24.5% | `29.2% / 29.1% / 16.4% / 12.6% / 12.8%` | **Log-Normal** | **0.405** (`<0.0001`) |
| **5×** | 182 (32 / 150) | 2.8% | 7.1% | 13.5% | 16.5% | `29.2% / 29.1% / 16.3% / 12.6% / 12.8%` | **Log-Normal** | **0.394** (`<0.0001`) |
| **10×** | 332 (32 / 300) | 1.5% | 3.9% | 7.4% | 9.0% | `29.2% / 29.1% / 16.2% / 12.6% / 12.7%` | **Log-Normal** | **0.385** (`<0.0001`) |

**Key Methodological Takeaway:** Absolute recovery rates are highly sensitive to unobserved non-recovery selection bias (dropping roughly fivefold at $\rho = 10\times$) and **must never be cited as unconditional point predictions for any individual case**. Conversely, **relative channel shares, channel timing order, and front-loaded heavy-tailed hazard shape ($k \approx 0.38$–$0.44$, Log-Normal best AICc) are mathematically invariant** to silent-non-recovery underreporting.

### 7.2 Structural Cohort Sensitivity Matrix

| Sensitivity Specification | $n$ (Events) | 90d Rec. | 1yr Rec. | 3yr Rec. | Best AICc Model | Weibull $k$ (LRT $p$) |
|---|---:|---:|---:|---:|---|---:|
| **Primary (`2005–2026`)** | 62 (32) | 21.0% | 39.3% | 47.6% | **Log-Normal** | `0.445` (`2.0e-10`) |
| All-Years Incl. Pre-2005 Cold Cases (`1969–2026`) | 67 (37) | 19.4% | 36.3% | 43.7% | **Log-Normal** | `0.465` (`6.4e-12`) |
| UK-Only (`2005–2026`) | 60 (30) | 20.0% | 37.2% | 45.8% | **Log-Normal** | `0.437` (`3.6e-10`) |
| Exact-Dates-Only (`2005–2026`) | 37 (11) | 27.0% | 29.8% | 29.8% | **Log-Normal** | `0.265` (`2.7e-10`) |
| Cluster-Deduplicated (`MET_HANDLER_2016` collapsed) | 60 (30) | 20.0% | 37.2% | 45.8% | **Log-Normal** | `0.442` (`6.8e-10`) |

Every single sensitivity specification reproduces the exact same model ranking (Log-Normal #1, Exponential decisively rejected with $\Delta\text{AICc} > 38$) and strongly front-loaded Weibull shape ($k \in [0.265, 0.465]$). Note that `exact_dates_only` shows lower 1yr–3yr incidence (`29.8%`) precisely because multi-year archival recoveries (`online_marketplace`, `specialist_auction_dealer`) more often report theft month/year rather than exact calendar day, whereas rapid Day 1–90 recoveries report exact dates — further underscoring why including month/year-precision archival recoveries alongside exact-date sensitivity is essential.

---

## 8. Operational Implications for Lawful Monitoring (`DOR-20261223-0165`)

Without extrapolating an unsupported point recovery probability for `DOR-15`, the competing-risks divergence between medals and watches ($\text{OR} = 36.7, p = 0.00098$) implies that Al Carns' dual-asset loss (**11 named/mounted military medals + 2 engraved SBS luxury watches**) requires a **strictly bifurcated, time-phased lawful monitoring posture**:

1. **Track A — Two Engraved Watches (`Omega Seamaster GMT 2539.80.00` & `Bremont SBS GMT` — Fast-Decay 0–12 Month Clock):**
   - **Empirical basis:** 100% of primary-cohort watch recoveries occurred within 12 months (`0/13` ever dumped; `76.9%` via pawnshops/jewellers and police raids; `15.4%` via specialist watch dealers). High-value watches can move 150–200+ km within 72 hours (Derby → Croydon) or be exported overseas.
   - **Priority actions (Days 1–90, sustained through Month 12):** Confirm immediate serial-number registration on **The Watch Register** (Art Loss Register), **Enquirus** (Omega/Swatch Group & Richemont ecosystem), and manufacturer service registries (**Omega** and **Bremont** UK service centres), alongside UK-wide pawnbroker/pre-owned trade alerts (BCP/Dorset/Hampshire local pawnbrokers, Hatton Garden, Burlington Arcade, Watchfinder, Subdial) and Dorset Police cross-force property-seizure matching (e.g., Operation Ambler-style warrant caches).

2. **Track B — 11 Named Full-Size Medals (Dual-Regime: Days 10–90 Local Discard/Reward + Months 4–60+ Collector/Online Tail):**
   - **Phase 1 (Days 1–90 — Local Discard & Reward-Intermediary Window):** `public_tip_dumped` accounts for **37.5%** of primary medal recoveries at a UK median displacement of **0.0 km** (`p = 0.0231` vs. other channels). The £50,000 conditional Crimestoppers reward (`0800 555 111`) directly mirrors the Waiouru (76d) and Chelmsford (~47d) anonymous/intermediary return pathways. Local search attention should cover Poole/BCP/A31 roadside verges, hedgerows, laybys, bins, waterways, and local charity/clearance intake points — while strictly preserving public safety and handing any find untouched to **Dorset Police (`101`, ref `DOR-20261223-0165`)**.
   - **Phase 2 (Months 4–60+ & Multi-Decade Tail — Online Marketplaces & Specialist Militaria Auctions):** Online marketplaces exhibited **0.0% cumulative incidence through Day 90** (median `532.5d`), and specialist auctions span **Months 3–60+ into multi-decade horizons** (`299d` primary median; `2,319d` all-years median). Automated, low-cost persistent saved searches across eBay, Vinted, Gumtree, Facebook Marketplace, The-Saleroom, Noonans, Spink, Morton & Eden, Liverpool Medals, and specialist militaria forums must remain active **indefinitely** — covering both whole-group AND split-piece variants (especially rare singletons such as CIIIR DSO, 2011 MC, OSM Afghanistan with silver oak leaf, and GSM Global Operations).

---

## 9. Limitations & Methodological Caveats

1. **Public-Source Selection & Survivorship Bias:** As quantified in Section 7.1, press-indexed theft collections over-sample recovered and high-publicity cases. Unadjusted KM and CIF percentages must be read strictly as *conditional on entering the public-appeal record*, never as general population clearance rates.
2. **Date-Precision Imputation:** Roughly 21 of 32 primary recovered cases rely on documented month-midpoint or window-midpoint theft/recovery dates; exact-date sensitivity ($n = 37$) confirms that front-loaded hazard and Log-Normal dominance are unaffected, though exact Day 1–30 boundaries carry wider uncertainty.
3. **Small Channel Cell Counts:** Individual channel CIFs rest on $n = 4$–$8$ observed events per channel in the primary cohort, resulting in wide bootstrap 95% confidence intervals (typically $\pm 5$–$10$ percentage points).
4. **Town-Centroid Spatial Approximation:** All coordinates are town-level WGS84 centroids (to uphold strict OPSEC and privacy); within-town recoveries register `0.0 km` geodesic distance rather than exact street-level displacement (typically `0.5–5 km`).
5. **Non-Independence of Multi-Case Raids:** Three 2016 watch cases (`SURV-08`, `SURV-19`, `SURV-20`) share a single Met Flying Squad handler arrest; collapsing them (`cluster_deduplicated`, $n = 60$) changes 1-year incidence by only `-2.1` percentage points (`39.3% → 37.2%`) and preserves all model rankings and hazard conclusions.
6. **Lawful Reporting Boundary:** Any member of the public or trade who encounters a suspected match to `DOR-15` must **never** confront sellers, bid, or accuse individuals; all sightings must be reported privately to **Dorset Police (`101`, ref `DOR-20261223-0165`)** or anonymously to **Crimestoppers (`0800 555 111`)**.
