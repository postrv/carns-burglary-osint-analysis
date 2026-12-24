# Open-Source Geographic, Forensic & Statistical Analysis — Poole Burglary Investigation (`DOR-20261223-0165`)

> **Official Lawful Reporting Channels ONLY**  
> If you have information regarding the stolen military medals or engraved Special Boat Service (SBS) watches of Colonel Alistair Scott Carns MP (Poole area residential burglary, **22–23 December 2026**, 16:00–10:15 UTC):
> - **Dorset Police:** Call **`101`** quoting crime reference **`DOR-20261223-0165`** (or submit via the [Dorset Police Existing Case Report portal](https://www.dorset.police.uk/tua/tell-us-about/cor/tell-us-about-existing-case-report/)).
> - **Crimestoppers UK (100% Anonymous):** Call **`0800 555 111`** or submit via the [Crimestoppers Anonymous Online Form](https://crimestoppers-uk.org/give-information/forms/give-information-anonymously). Crimestoppers has announced a reward of **up to £50,000** funded by Lord Ashcroft, **subject to Crimestoppers conditions** (information must be passed directly to Crimestoppers with a reward code to qualify).
> - **Official Public Photo Reference Guide:** [find-carns-medals.pages.dev](https://find-carns-medals.pages.dev/)
>
> **Strict Ethical & Statistical Guardrails:** Do **not** contact sellers, place bids, handle potentially discarded items bare-handed, or conduct vigilante inquiries. Statistical proximity, similarity scores, and spatial models summarize comparative patterns in public records **only** — they **never** prove common authorship, linkage, or offender identity. Formal Bayesian clustering estimates an **80.8%–95.0% posterior probability that `DOR-15` is an unlinked singleton** relative to the 99 public baseline records. See [`docs/PRIVACY_AND_ETHICS.md`](docs/PRIVACY_AND_ETHICS.md) for what is intentionally withheld from this open repository.

---

## Why This Repository Exists

This clean-room open-source repository preserves the reproducible Python code, verified public datasets, 16 publication-grade 300-DPI figures, and peer-reviewed methodology from an ongoing open-source intelligence (OSINT) and forensic-statistical investigation supporting lawful recovery efforts for burglary **`DOR-20261223-0165`** (`DOR-15`).

Building on the frozen 115-record five-county baseline register (`25 Dec 2021 – 24 Dec 2026`) and Phase 2 peer-review recalibration ([`docs/PEER_REVIEW_CHANGELOG.md`](docs/PEER_REVIEW_CHANGELOG.md)), **Phase 4** ([`docs/PHASE4_ADVANCED_STATS_SUMMARY.md`](docs/PHASE4_ADVANCED_STATS_SUMMARY.md)) adds **three new real-world external datasets** (`80` property-blind Southern England residential burglary controls + ONS Table C2/Police.uk five-force denominators, `19` zero-overlap court-convicted UK residential burglary series covering `118` linked pairs, and `67` historical UK & Commonwealth medal/watch recovery cases) and **seven advanced statistical pipelines**: 120-specification curve & Shapley attribution, Reich–Porter (2015) Bayesian linkage, matched case-control randomization, ONS boundary-adjusted hierarchical MCMC, Ratcliffe aoristic 24×7 forensics, multilayer consensus networks, positive-unlabelled (PU) learning, competing-risks recovery survival analysis, and prior-robust Bayesian Value-of-Information (VoI / EVSI).

---

## 1. Priority Geographic Leads, Lead-Robustness Stress Tests & Corridor Lines of Inquiry

![120-Specification Curve Analysis & Exact Shapley Feature Attribution for DOR-15 Shortlist](figures/fig_specification_curve_linkage.png)

### 1.1 Which Geographic Comparators Are Actually Robust? (120-Specification Curve & Shapley Attribution)
Prompted by an independent 16-configuration ranking sensitivity audit (`24/24` published scores verified within `4.90 × 10⁻⁷`), we expanded lead-robustness testing into a **120-specification curve** ([`docs/ADVANCED_LINKAGE_SPEC_CURVE_PU_VOI.md`](docs/ADVANCED_LINKAGE_SPEC_CURVE_PU_VOI.md)) crossing **4 model families** (`NB-KDE`, **Reich–Porter 2015 Bayesian Linkage**, `L2 Logistic`, `Space+Time Only`) × **4 training-series holdouts** × **3 distance metrics** (town-centre WGS84 geodesic, exact `76 × 76` symmetrized OSRM driving km, 10 km grid) × **3 tool/property codings** across `96` deduplicated evidence bundles:

- **West Moors (`DOR-10/11`, `18.11 km` road on A31) is the sole cross-model robust spatiotemporal comparator:** Ranks **Top-5 in `111/120` specifications (`92.5%`, median `#3.0`)** (`36/36` NB-KDE, `36/36` Reich–Porter, `12/12` Space+Time, `27/36` L2 Logistic), `16/16` in the base sensitivity audit (`#2–#4` across all calendar-day bounds), **`99.3%–100%` co-clustered** with `DOR-15` in consensus networks, and elevated to **`#2`** by both `nnPU` and Bagging PU.
- **Stalbridge Nov (`DOR-14`, `47.85 km` road / `51.6 min`) is highly model- and series-sensitive:** Ranks **Top-5 in only `62/120` specifications (`51.7%`, median `#5.0`, max `#23`; `0/36` under L2 Logistic)**, collapsing whenever cross-town series `BH` is omitted (space LLR drops from `−1.076` to `−3.192`), excluded from `DOR-15`'s Poole–East Dorset consensus network community (`2.3%–5.7%`), and demoted to **`#8–#9`** under PU learning.
- **Penn Hill (`DOR-07`) & Canford Heath East (`DOR-06`):** `DOR-06` reaches Top-5 in `97/120` (`80.8%`), while `DOR-07` (`78/120`, `65.0%`) collapses to `#84` once coarse grinder matching is removed (it concerned bicycle security).
- **Exact 32-Coalition Shapley Proof of What Drives the Shortlist:** On `NB-KDE`, **`Time` (`+24.9` to `+25.3` ranks)** and **`Space` (`+6.8` to `+26.8` ranks)** explain the entire Top-5. **`Property` is strictly negative for every single Top-5 comparator** (`DOR-14 −7.65`, `DOR-06 −8.63`, `DOR-07 −6.16`, `DOR-10/11 −1.16`), and positive *only* for **`DOR-H11`** (Winterborne Houghton *Breitling SAS 138 Seawolf*, `+6.16`, swamped by `Time −25.38` so it lands `0/120` Top-5).
- **Bayesian Singleton Posterior (`Reich–Porter 4-Chain CRP Gibbs MCMC`, `max R̂ = 1.0007`, `ESS > 4,400`):** The posterior probability that `DOR-15` is an **unlinked singleton** relative to the 99 public records is **`95.0%`** ($\pi_0=0.002$), **`88.4%`** ($\pi_0=0.005$), and **`80.8%`** ($\pi_0=0.010$); even the highest-probability bundle (`West Moors`) reaches only **`1.7%–8.0%`** (`DOR-14`: `1.2%–3.3%`).

### 1.2 Exact Road-Network Geometry & Trunk Corridors Radiating From Poole
![Five-County Geodesic Distribution, 10 km Grid Audit & Trunk-Road Proximity](figures/fig_spatial_corridors.png)

Auditing the baseline register's rounded 10 km grid against verified town-centre WGS84 coordinates across **99 localities** ([`data/deep_analysis/geocoded_towns.json`](data/deep_analysis/geocoded_towns.json)) revealed a **3.41 km MAE** (RMSE `4.19 km`, max `11.90 km`) and a **`−2.07 km` systematic downward compression around Poole**. Verified OSRM driving routes exceed straight-line geodesics by a median factor of **`1.29×`** (IQR `1.23–1.39×`).

- **Immediate Trunk-Road Access:** Poole (`DOR-15`) sits **`1.26 km`** from the **A35**, **`8.20 km`** from the **A338**, and **`8.87 km`** from the **A31**. Across the five counties, **`87.3%`** of Primary burglary appeals occur within 10 km of the 10-highway Southern England trunk network (`A31, A35, A338, A350, A38, M27, M3, A303, M4, M5`).
- **Four Primary Egress & Investigative Corridors:**
  1. **Eastbound `A31 → M27 → M3 / A3`:** West Moors (`18.11 km`), Ferndown (`15.72 km`), Southampton (`59.82 km` / ~48 min), Basingstoke–Aldershot (`102.49 km` / ~75 min), Surrey / Heathrow (`162.15 km` / ~100 min).
  2. **Northbound `A350 → A357 / A303 → M4`:** Blandford Forum (`20.1 km` geodesic), Stalbridge (`47.85 km` OSRM road / `51.6 min`; `38.71 km` geodesic), Sherborne (`58 km`), Chippenham (`97 km`).
  3. **Northeastbound `A338 / A354 → A303`:** Salisbury (`47 km`), Swindon (`115 km`), Broadwell, Oxfordshire (`177.95 km` road).
  4. **Westbound `A35 → A30 / M5 / A38`:** Bridport (`65 km`), Exeter (`126 km`), Plymouth (`192 km`), East Cornwall (`203 km`).

### 1.3 Critical Physical Recovery & Manufacturer Service-Centre Geography
1. **Swatch Group UK Service Hub — Southampton (`SO15 0JA`, ~30 miles / ~50 min east via A31/M27):** The official UK Omega servicing centre lies directly along Poole's primary eastbound corridor. Even if the distinctive white SBS caseback of the stolen **Omega Seamaster Diver 300M Co-Axial GMT (`Ref. 2539.80.00`)** is swapped onto a commercial `Ref. 2535.80.00` back, the **8-digit factory serial persists permanently on the 7 o'clock lug underside and Calibre `2628` movement**.
2. **Bremont Military & Special Projects Division — Henley-on-Thames (`RG9 4GE`):** Maintains direct owner-to-serial allocation records for bespoke unit commissions; the stealth dial, bronze SBS rotor, and 5-canoe perimeter rim make every major component independently traceable at servicing.
3. **Local Physical Discard Awareness (`Poole / BCP / A35 / A31 / A338 / A350`):** Our Phase 4 recovery-survival distance analysis (`n = 27` UK domestic pairs) proves that **dumped/tip medal recoveries occur overwhelmingly locally (median `0.0 km`, IQR `0.0–3.6 km`, Mann-Whitney `p = 0.0231` vs. all other channels at `18.5 km`)**. Public appeals to local walkers, litter-pickers, and groundskeepers should highlight the **black `D.S.O.` box, red Coronation box, black GSM box, and court-mounted rack**, advising finders **not to handle items bare-handed** and to call Dorset Police `101`.

### 1.4 Open Regional Parallels vs. Documented Pre-Dec 2026 Sentenced Series *(Unlinked Context Only)*

No confirmed investigative link exists between `DOR-15` and any prior record below. Public sentencing reports are strictly separated from open parallels and **cannot establish individual whereabouts or custodial status on 22–23 Dec 2026** (official Police National Computer verification is required).

| Case / Group | Locality & Distance From Poole | Dates & Reported Features | Status & Phase 4 Robustness Context |
|---|---|---|---|
| **`DOR-10..13`** *(Group `WM`)* | West Moors, Dorset (`18.11 km` road on A31) | 30 Sep – 11 Oct 2026 — 4 absent-occupant homes (safe, watches, jewellery, cash) | **Open / Unsolved.** Most robust spatiotemporal comparator (`111/120 = 92.5%` Top-5; `99.3%–100%` network co-cluster; `#2` under `nnPU`; RP posterior `1.7%–8.0%`). |
| **`DOR-H11`** *(Frozen Primary)* | Winterborne Houghton, Dorset (`24.7 km` geo) | Aug 2023 — **Breitling SAS 138 Seawolf** military special-forces watch | **Open / Unsolved.** `#1` fine-grained military-watch match (`+6.16` property Shapley), buried at `0/120` Top-5 purely by 3.4-yr age (`Time −25.38`) — review manually by item MO. |
| **`DOR-08 / DOR-14`** *(Group `ST`)* | Stalbridge, Dorset (`47.85 km` road / `51.6 min`) | Aug & 3 Nov 2026 — safes + jewellery; `DOR-14` notes evening window damage + suspicious van (`18:00–20:30`) | **Open / Unsolved.** Fragile to model/holdout choice (`62/120 = 51.7%` Top-5; `0/36` L2 Logistic; `2.3%–5.7%` network co-cluster; `#8–#9` under `nnPU`; RP posterior `1.2%–3.3%`). |
| **`DOR-H18`** *(Frozen Primary)* | Stalbridge, Dorset (`47.85 km` road) | 11–14 Dec 2025 — **3 solid gold harp-shaped (non-military) medals** + 4 watches incl. Omega | **Open / Unsolved.** Demoted `#1 → #11` once non-military harp medals are distinguished from British military awards. |
| **`EXP-OXF-01`** *(Quarantined Tier-2)* | Broadwell, Oxfordshire (`177.95 km` road) | 11 Nov 2025 (Remembrance Day) — smashed rear window while veteran away + **modern operational medals** (NI, Afghanistan, Iraq, Kosovo, ACSM, Jubilees, LSGC) | **Open / Unsolved.** Closest bordering-county MO analogue (`fine IDF = 0.308`): calendar absence + rear window smash + modern veteran medals. |
| **`EXP-DOR-01`** *(Quarantined Tier-1A)* | Ferndown, Dorset (`15.72 km` road on A31) | 23–30 Jun 2026 — WWI medals, Victorian coins & stamps from home loft | **Open Appeal.** Closest local medal theft (non-forced theft in dwelling; unlinked). |
| **`EXP-HAM-02 / 03`** *(Quarantined Tier-1B)* | Aldershot / Basingstoke / Hook / Farnborough (`102.5 km` M3) | 18 & 30 Nov 2026 — 5 linked **early-evening post-dusk (`16:00–21:00`)** gold/jewellery/cash burglaries | **Open / Unsolved.** Demonstrates active travelling dusk burglary crews along M3 J4–J6 weeks before `DOR-15`. |
| **`EXP-SUR-01`** *(Court Precedent)* | Esher & Epsom, Surrey (`162.15 km` M3/A3) | Nov–Dec 2024 — 11+ pre-Christmas dusk affluent-home raids (>£80k watches/jewellery); **DNA on broken cordless angle-grinder blade** | **Sentenced (2025, Guildford Crown Court).** Empirically proves travelling residential watch crews carry cordless angle grinders into affluent homes. |
| **`HAM-01`, `PY`, `PL`, `TS`** *(Frozen Series)* | Southampton/Exeter, Plymouth, Poole, Torquay/Southampton | 2025–2026 watch & medal series (`DEV-H08/09` [PY] officially linked by police release) | **Documented Pre-Dec 2026 Custodial Sentences** (Aug 2026 4y 2m; May 2026 7y 6m; Nov 2026 5y 6m; Jul 2026 6 defendants 49y combined). *PNC verification required.* |

Full geocoding, corridor, and court-citation documentation: [`docs/REGIONAL_BURGLARY_OSINT.md`](docs/REGIONAL_BURGLARY_OSINT.md).

---

## 2. Phase 4 Advanced Statistical Findings: Controls, Hierarchical MCMC, Survival & VoI

### 2.1 Matched Case-Control Null, ONS Boundary-Adjusted Hierarchical MCMC, Aoristic & Networks
![Matched Case-Control Null & Bayesian Hierarchical Ascertainment Shrinkage](figures/fig_matched_case_control_hier.png)

Using `n = 80` newly collected **property-blind ordinary residential burglary controls** across all five counties ([`data/deep_analysis/matched_controls_southern_england.json`](data/deep_analysis/matched_controls_southern_england.json); `0` overlap with frozen `observations.json`; `watch 3.8% vs 68.4%`, `medal 0.0% vs 9.2%`, `safe 1.2% vs 22.4%`) and exact **ONS `Table C2` Community Safety Partnership denominators** (`YE June 2026`) ([`docs/ADVANCED_SPATIAL_TEMPORAL.md`](docs/ADVANCED_SPATIAL_TEMPORAL.md)):

- **Matched Case-Control & Property-Blind Dilution:** Under strict causal lookback, **`5/10` (`50.0%`, `p = 0.5455`)** recent-2026 Dorset ordinary controls match or beat `DOR-15`'s Top-5 mean LLR (`control median 1.068 > 0.959`). Adding the `80` ordinary controls into the candidate pool (`N = 179`) causes property-blind controls (`watch = 0, medal = 0`) to take **`4/5` Top-5 under NB-KDE** (`#1 CTL-01` Poole 3 Dec copper/tools theft, `+5.95`) and **`5/5` Top-5 under Reich–Porter & L2 Logistic**. Across `10,000` bulletin-clustered `county × source_type` permutations, every physical/MO/spatial covariate is null (`min_hwy_km p = 0.936`, `forced_entry p = 0.482`, `window_days p = 0.460`); only `schema_richness_score` (`+0.804, q = 0.031`, reporting-detail bias) and Dec-26 alignment survive BH-FDR.
- **ONS Table C2 Boundary Fix & 8-Model Bayesian Hierarchical MCMC (`max split-R̂ = 1.0056`, `min ESS = 1,243`):**
  - **Out-of-County PFA Distortion:** `Bristol + South Gloucestershire` account for **`53.7%`** (`4,117/7,672`) of Avon & Somerset PFA burglaries; `Cornwall + Scilly` **`26.5%`** (`939/3,547`) of Devon & Cornwall; `Isle of Wight` **`4.7%`** (`264/5,663`) of Hampshire. Removing these territories cuts the 5-year hierarchical Dorset/Somerset capture ratio from **`10.00×` `[3.98–30.44]`** to **`3.77×` `[1.33–11.51]`** total (`6.68×` residential-only), while **2026 residential capture disparity stays stark at `19.49×` `[2.44–782.3]` (`P(>3×) = 0.960`)**.
  - **Small-Area Partial Pooling & December Retirement:** Across 13 Dorset policing areas (36m Police.uk, `E = 6,753`), rural small-`n` appeal spikes shrink **`87%–96%`** toward `~1.8/1k` (Blandford `12.7 → 2.24`, Sherborne `10.4 → 2.20`, Stalbridge `7.9 → 2.58`). Under area-specific hierarchical NB2 seasons, the Poole-vs-North-Dorset December IRR shrinks to **`0.883` (`95% CrI [0.561, 1.123]`)**, formally retiring any December-surge claim.
  - **Open-Data Quality Flag:** Cross-checking 36-month Police.uk sums against ONS `Table P1` caught a confirmed missing-upload anomaly in **`Hampshire 2025-08`** (`87` total / `0` in Southampton, Portsmouth, Basingstoke vs. `~480/mo` normal) and a partial upload in **`Devon & Cornwall 2023-11`** (`158`).
- **Ratcliffe Aoristic 24×7 Forensics & Multilayer Consensus Networks:** Propagating exact `[start, end]` intervals across `2,000` Monte Carlo draws ([`fig_aoristic_temporal_signature.png`](figures/fig_aoristic_temporal_signature.png)) drops Primary Homes (`n = 28`) circadian clustering to null (`Rayleigh med p = 0.247`), whereas matched ordinary controls (`n = 60`) peak sharply post-dusk (`17:00–19:59`, `p = 0.00395`); `DOR-15` overlaps both identically (`cos = 0.763` vs `0.740`). Across `300` Louvain runs vs `200` configuration-model nulls ([`fig_network_communities.png`](figures/fig_network_communities.png)), modularity is invariant to bulletin deduplication (`Q = 0.330 → 0.329`, `Z = 34.8`), and **`12/38` (`31.6%`)** of `DOR-15`'s extended community peers are ordinary matched controls (`CTL-01` at `100%`).

### 2.2 19-Series Independent External Validation, Prospective Ceiling & Positive-Unlabelled (PU) Learning
![Independent 19-Series External Validation & Positive-Unlabelled Learning Robustness](figures/fig_prospective_validation_pu.png)

- **Empirical Prospective Observability Ceiling (`19` Zero-Overlap Convicted UK Series, `72` Incidents, `118` Pairs):** Auditing [`data/deep_analysis/independent_linked_series.json`](data/deep_analysis/independent_linked_series.json) proves **`17/19` (`89.5%`)** convicted UK residential burglary series never produced a pre-linkage public appeal strictly prior to a subsequent crime (rapid `1h–15d` bursts or covert ANPR/DNA/footwear linkage); only **`2/19` (`10.5%`, `6/118 = 5.1%` pairs: `IND-S01` Bournemouth/Kinson and `IND-S02` Cheshire)** were strictly prospective.
- **External Court-Linked Generalization (Scored Once Per Series Against `179` Real Appeals):** Trained strictly on the frozen 83-record baseline, **`Reich–Porter Bayes`** achieves **`Hits@1 = 81.8%`, `Hits@5 = 90.9%`, `MRR = 0.8737`** on the `11` Native Five-County Core series (beating `Nearest-by-Distance`, `p = 0.0039`) and **`Hits@1 = 89.5%`, `Hits@5 = 94.7%`, `MRR = 0.9269`** across all `19` moat-controlled UK series — statistically significantly outperforming **both `Nearest-by-Time` (`ΔMRR = +0.236, p = 0.0214`) and `Nearest-by-Distance` (`ΔMRR = +0.360, p = 0.0004`)**.
- **Positive-Unlabelled (PU) Contamination Audit:** Out-of-fold Elkan–Noto propensity estimation gives $\hat{c} = 0.1764$ (`[0.134, 0.229]`, implied $\hat{\pi} = 1.17\%$, SCAR caveat). Balanced logistic **`nnPU` (Kiryo et al. 2017)** outperforms standard L2 Logistic across every prevalence $\pi \in [0.2\%, 5.0\%]$ (`≤ 90 d` zero-leakage AUC `0.754 → 0.825` vs `0.745`), elevates **West Moors to `#2`**, and demotes **Stalbridge Nov to `#8–#9`**, while PU-Bayes, Spy-PU, and 5 latent-positive What-Ifs confirm global rank stability (`Spearman ρ = 0.982–1.000`).

### 2.3 Bifurcated Recovery-Survival & Competing-Risks Clock (`n = 62` Primary `2005–2026`)
![Recovery Survival Kaplan-Meier & Aalen-Johansen Competing-Risks CIFs](figures/fig_recovery_survival_km_cif.png)

Analysing `62` documented modern-era (`2005–2026`) UK & Commonwealth medal and military/luxury watch thefts (`32` recovered/resurfaced, `30` right-censored at `2026-12-24`; `+5` pre-2005 cold cases; `DOR-15` strictly excluded) ([`docs/RECOVERY_SURVIVAL_COMPETING_RISKS.md`](docs/RECOVERY_SURVIVAL_COMPETING_RISKS.md)):

- **Front-Loaded Heavy-Tailed Hazard:** Constant-hazard Exponential recovery is decisively rejected (`ΔAICc = 41.90`, Weibull LRT $\chi^2 = 40.46, p = 2.00 \times 10^{-10}$, Weibull $k = 0.445$ `[0.352, 0.583]`). Heavy-tailed **Log-Normal** ranks `#1` by AICc across every structural subset and unobserved-theft bias multiplier (`ρ = 1× → 10×`).
- **Stark Competing-Risks Divergence Between Medals & Watches (`OR = 36.7, Fisher p = 0.00098`; `2×5 χ² = 12.44, p = 0.0144`):**
  - **Watches (`watches_only`):** **`100%` (`13/13`) of primary recoveries occurred inside `≤ 365 days`** — `76.9%` via **pawnshops/jewellers** (`median 61d`) and **police raids/seizures** (`median 81d`), and **`0%` ever dumped**.
  - **Medals (`medals_only`):** **`68.8%` (`11/16`) recovered via local discard/tips (`37.5%`, UK median `0.0 km` vs `18.5 km` all other channels, Mann-Whitney `p = 0.0231`) and online marketplaces (`31.3%`, median `532.5 days`, `0.0%` CIF through Day 90)**, continuing through Years 1–6+ and multi-decade specialist auctions.
- **Operational Clock & Bias Guardrail:** Zero live eBay/Vinted/Gumtree listings in Days 1–90 is **empirically normal** for stolen medals (`0.0%` CIF through Day 90). Unadjusted public-source survival curves (`39.3%` at 1 yr / `47.6%` at 3 yr) attenuate sharply under `10×` silent non-recovery underreporting (`7.4%` / `9.0%`) ([`fig_recovery_hazard_distance.png`](figures/fig_recovery_hazard_distance.png)) and must never be quoted as unconditional recovery probabilities for `DOR-15` — while the bifurcated channel clock (`0–12m` watch registry/pawn/seizure push; `10–90d` Poole/BCP/A31 local discard & Crimestoppers awareness; indefinite `4m–60m+` online/auction alerts for medals) remains invariant.

### 2.4 Prior-Robust Bayesian Value-of-Information (VoI / EVSI) Across 1,000 Simplex Draws
![Prior-Robust Bayesian Value-of-Information & EVSI Across Prior Simplex and Likelihood Perturbations](figures/fig_prior_robust_voi_evsi.png)

Eliminating arbitrary point priors altogether, Method 7 integrates Expected Information Gain $I(H; U_k)$ (bits) and Expected Value of Sample Information (EVSI) across **1,000 Dirichlet prior-simplex draws and `±25%` conditional likelihood perturbations**, exposing a sharp, prior-invariant decoupling:

- **Problem A (Offender Motive / Line-of-Inquiry):** **`U3` CCTV/ANPR pre-recon (`0.381 bits`, Top-3 `90%`)**, **`U6` forensic DNA/footwear cross-hit (`0.369 bits`, Top-3 `90%`)**, and **`U2` room/item selectivity (`0.368 bits`, Top-3 `84%`)** dominate `U1/U7/U5/U4` in `86%–100%` of joint draws (`U3 + U6 = 0.837 bits`; `U4` serial match gives `0.002 bits`).
- **Problem B (Asset-Recovery Allocation):** Complete inversion — **`U5` disposal sighting (`0.700 bits`, `EVSI 0.198`, dominates `98%–100%`)** and **`U4` serial/hallmark provenance lock (`0.261 bits`, `74%–96%`)** dominate, with **`U6` DNA/footwear cross-hit (`0.148 bits`)** serving as the **sole cross-problem bridge**.

### 2.5 Foundational Phase 2 Zero-Leakage Baselines Retained & Verified
All Phase 2 peer-reviewed baselines remain intact and reproducible alongside Phase 4:
- **Multi-Scale Space-Time Null & Ascertainment Confounding** ([`fig_knox_spacetime_heatmap.png`](figures/fig_knox_spacetime_heatmap.png), [`docs/SPATIOTEMPORAL_FORENSICS.md`](docs/SPATIOTEMPORAL_FORENSICS.md)): Exact town-proxy Haversine shifts strict `30 km / 90 d` pairs `15 → 16` Primary (`p = 0.430`) and `17 → 18` Broad (`p = 0.411`); `(county, year)`-stratified Knox yields `0/42` FDR cells (`Diggle p = 0.299`, Partial Mantel `r = -0.009`), null highway contrasts (`p = 0.853`), and null regional Hawkes self-excitation (`p = 0.479`).
- **Zero-Leakage Incident-Disjoint Case Linkage CV (`0.0%` Overlap)** ([`fig_cla_roc_validation.png`](figures/fig_cla_roc_validation.png), [`docs/CASE_LINKAGE_AND_ACH_AUDIT.md`](docs/CASE_LINKAGE_AND_ACH_AUDIT.md)): Inside `≤ 90 d` (`315` benchmark pairs, `7` links), `Time Only` drops to `AUC 0.699` (`0.00/7` Hits@10), `Space Only` achieves `AUC 0.870` (`4.00/7` Hits@10), `Combined Bayes LLR` achieves `AUC 0.879` (`2.03/7` Hits@10), and press `MO Only` is null (`AUC 0.476`).
- **Descriptive Solstice Twilight & 36-Month Police.uk NB2 Sensitivity** ([`fig_circadian_twilight.png`](figures/fig_circadian_twilight.png), [`fig_seasonality_hawkes.png`](figures/fig_seasonality_hawkes.png)): Poole 22 Dec sunset `16:05 GMT` / civil dusk `16:45 GMT`; Primary Homes post-dusk `p = 0.422` (NS); like-for-like Jun–Oct Poole totals `249 (2024) → 151 (2025) → 209 (2026)` (`+38.4%` YoY vs 2025 trough, `−16.1%` vs 2024); NB2 December interaction collapses `p = 0.0403 → 0.1165` under area-specific cycles (`LODO p = 0.065–0.127`).

---

## 3. Forensic Identification Summary & Public Trade-Registry Priorities

*(Strictly separating directly photographed / official Gazette facts from provisional conventions; official officer service number is withheld from this public repository for Law-Enforcement / Private Trade-Registry use only. Full reference: [`docs/ARTIFACT_IDENTIFICATION_GUIDE.md`](docs/ARTIFACT_IDENTIFICATION_GUIDE.md).)*

- **11-Medal Court-Mounted Rack (5 Newly Catalogued From Appeal Photos):**
  1. **King Charles III (`CIIIR`, Tudor Crown) DSO** (`Gazette 64608/N42`, 31 Dec 2024) — directly photographed split **`20 24`** date on the reverse of the standard lower suspension fitting (**NOT a second-award gold bar** per MOD guidance) in a black **`Worcestershire Medal Service Ltd, Bromsgrove`** case. **Only publicly gazetted `CIIIR` DSO in the reign to date** (corroborated by Forces News; noting public Gazette counts cannot exclude undisclosed awards, unissued stock, or replicas) — **immediate priority escalation trigger**.
  2. **Military OBE (2022)** — directly photographed Elizabeth II dipped-arch **St Edward's Crown** (officially unnamed).
  3. **Military Cross (2011)** — expected reverse naming per MOD `JSP 761 Annex D` (*provisional — reverse not photographed*).
  4. **GSM 1962 *(newly catalogued)*** — dual clasps **`NORTHERN IRELAND`** + **`AIR OPERATIONS IRAQ`**, mounted **INVERTED** on the post-DSO remount (`AIR OPERATIONS IRAQ` bottom, `NORTHERN IRELAND` top — unique physical fingerprint).
  5. **OSM Afghanistan** — `AFGHANISTAN` clasp + **Silver Oak Leaf** (Mention in Despatches, 2007).
  6. **GSM 2008** — `GLOBAL OPERATIONS` clasp (black issue box photographed).
  7–9. **Diamond Jubilee (2012)** *(newly catalogued)*, **Platinum Jubilee (2022)** *(newly catalogued)*, **King's Coronation (2023)** (red box photographed; all officially unnamed nickel-silver).
  10. **ACSM 2011 *(newly catalogued)*** — twin central gold ribbon stripes.
  11. **Naval LS&GC Medal *(newly catalogued)*** (`Gazette 62947/5502`, Mar 2020).
- **Standard-Spec Material Reference *(Zero Physical Assays Measured)*:** **0 g solid gold** (`< 0.07 g` micron plating); **~221–252 g** estimated standard fine silver across 8 medals (illustrative Dec 2026 spot `£240–£273`; illustrative 65–80% scrap `£159–£217`); 0 g precious metal in the 3 Royal medals and 2 steel watches.
- **Two Engraved SBS Watches:**
  - **Omega Seamaster Diver 300M Co-Axial GMT (`Ref. 2539.80.00` corroborated via Noonans Lot 316; include commercial `2535.80` for discovery):** 41 mm steel, blue wave dial, red GMT hand, opaque white enamel caseback with red/brown dagger over two blue waves & **`BY STRENGTH AND GUILE`**. Individual edition/serial number is redacted in public photos and remains unverified.
  - **Bremont Military & Special Projects Supermarine S500-Case GMT:** 43 mm brushed steel, **offset crown at 2 o'clock**, black 60-min dive bezel, **green arrow GMT hand**, bronze rotor **`BY STRENGTH [emblem] AND GUILE`**, and steel perimeter rim engraved with **all five Operation Frankton (1942) canoe names**: **`CUTTLEFISH`, `CONGER`, `COALFISH`, `CRAYFISH`, `CATFISH`** (calibre family `BE-93-2AE`/`BE-93-2AV`, faint stealth dial date, and obscured 3 o'clock rim sector marked *provisional*).
- **12 Public Trade & Stolen-Property Registries:** The Watch Register, Enquirus, Omega / Swatch Group UK (Southampton `SO15 0JA`) & Swiss Time Services, Bremont Military & Special Projects Division (Henley `RG9 4GE`), Art Loss Register, BNTA, Noonans Mayfair, Spink & Son, Morton & Eden, OMRS / Medal News (`Medal Tracker`), National Pawnbrokers Association (NPA / NAJ), and regional/London watch dealers.

---

## 4. Repository Map & One-Command Reproducibility

```text
.
├── README.md                                  # Flagship geographic, statistical & forensic overview
├── LICENSE                                    # MIT (code) / CC BY 4.0 (docs/figures) / OGL v3.0 notices
├── requirements.txt                           # Python 3.10+ scientific stack dependencies
├── data/
│   ├── baseline/                              # Frozen 115-record five-county register, forces & towns
│   ├── stalbridge/                            # Stalbridge & Poole baseline sensitivity data & results
│   └── deep_analysis/                         # WGS84 geocodes, Police.uk 36m API, 80 matched controls,
│                                              # 19 convicted series, 67 survival cases & 76x76 OSRM cache
├── scripts/
│   ├── README.md                              # Script execution & reproducibility guide
│   ├── baseline/                              # Frozen five-county baseline pipeline & verifier
│   ├── stalbridge/                            # Stalbridge & Poole exact conditional & benchmark scripts
│   └── deep_analysis/
│       ├── spatial_temporal.py                # Core spatiotemporal, twilight, Hawkes & Police.uk NB2 GLMs
│       ├── case_linkage.py                    # Core baseline audit, zero-leakage CLA & ACH sensitivity
│       ├── advanced_spatial_temporal.py       # Phase 4: Matched controls, 8 MCMC models, aoristic & networks
│       ├── advanced_linkage_voi.py            # Phase 4: 120-spec curve, Reich-Porter, 19-series, PU & VoI
│       ├── recovery_survival.py               # Phase 4: KM, Aalen-Johansen CIFs, hazard MLE & UK distances
│       └── public_audit.py                    # Standalone OPSEC, link, 16-PNG & Tier-3 raw-data audit gate
├── results/                                   # Deterministic JSON outputs & public_verification_log.json
├── figures/                                   # 16 standalone-regenerated 300-DPI PNG statistical figures
├── monitoring/
│   └── public_search_spec.json                # Public-safe 3-hour monitoring & matcher gap specification
└── docs/
    ├── PHASE4_ADVANCED_STATS_SUMMARY.md       # Consolidated Phase 4 statistical & operational synthesis
    ├── PHASE4_CORPUS_PROVENANCE.md            # Matched controls, ONS C2 fix, Police.uk & 19-series provenance
    ├── ADVANCED_SPATIAL_TEMPORAL.md           # Matched case-control, hierarchical MCMC, aoristic & networks
    ├── ADVANCED_LINKAGE_SPEC_CURVE_PU_VOI.md  # 120-spec curve, Reich-Porter, prospective validation, PU & VoI
    ├── RECOVERY_SURVIVAL_COMPETING_RISKS.md   # Right-censored survival, competing risks & reporting-bias audit
    ├── EXECUTIVE_SUMMARY.md                   # Phase 2 peer-reviewed unified synthesis
    ├── ARTIFACT_IDENTIFICATION_GUIDE.md       # Complete 11-medal & 2-watch visual/Gazette guide
    ├── REGIONAL_BURGLARY_OSINT.md             # Regional parallels, corridors, Police.uk & anonymized court annex
    ├── SPATIOTEMPORAL_FORENSICS.md            # Core spatiotemporal, twilight, Hawkes & NB2 report
    ├── CASE_LINKAGE_AND_ACH_AUDIT.md          # Core baseline audit, zero-leakage CLA & ACH report
    ├── RECOVERY_TYPOLOGY_AND_MONITORING_SPEC.md # 28-case typology, aggregate audit & matcher engineering
    ├── PEER_REVIEW_CHANGELOG.md               # Transparent Phase 1 -> Phase 2 peer-review remediation log
    └── PRIVACY_AND_ETHICS.md                  # Clean-room withholding disclosure & ethical guardrails
```

### Reproduce Every Result & Figure Locally (100% Offline)
```bash
python3 -m pip install -r requirements.txt

# 1. Verify frozen baseline & Stalbridge datasets
python3 scripts/baseline/verify.py
python3 scripts/stalbridge/verify.py

# 2. Regenerate core Phase 2 deep-analysis JSON outputs & 8 figures (seed 20261224)
python3 scripts/deep_analysis/spatial_temporal.py
python3 scripts/deep_analysis/case_linkage.py

# 3. Regenerate Phase 4 advanced statistics, survival & VoI JSON outputs & 8 figures (seed 20261224)
python3 scripts/deep_analysis/advanced_spatial_temporal.py
python3 scripts/deep_analysis/advanced_linkage_voi.py
python3 scripts/deep_analysis/recovery_survival.py

# 4. Run standalone OPSEC, relative-link, 16-PNG & Tier-3 raw-data statistical replication gate
python3 scripts/deep_analysis/public_audit.py
```
