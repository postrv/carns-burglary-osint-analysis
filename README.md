# Open-Source Geographic, Forensic & Statistical Analysis — Poole Burglary Investigation (`DOR-20261223-0165`)

> **Official Lawful Reporting Channels ONLY**  
> If you have information regarding the stolen military medals or engraved Special Boat Service (SBS) watches of Colonel Alistair Scott Carns MP (Poole area residential burglary, **22–23 December 2026**, 16:00–10:15 UTC):
> - **Dorset Police:** Call **`101`** quoting crime reference **`DOR-20261223-0165`** (or submit via the [Dorset Police Existing Case Report portal](https://www.dorset.police.uk/tua/tell-us-about/cor/tell-us-about-existing-case-report/)).
> - **Crimestoppers UK (100% Anonymous):** Call **`0800 555 111`** or submit via the [Crimestoppers Anonymous Online Form](https://crimestoppers-uk.org/give-information/forms/give-information-anonymously). Crimestoppers has announced a reward of **up to £50,000** funded by Lord Ashcroft, **subject to Crimestoppers conditions** (information must be passed directly to Crimestoppers with a reward code to qualify).
> - **Official Public Photo Reference Guide:** [find-carns-medals.pages.dev](https://find-carns-medals.pages.dev/)
>
> **Strict Ethical & Statistical Guardrails:** Do **not** contact sellers, place bids, handle potentially discarded items bare-handed, or conduct vigilante inquiries. Statistical proximity, similarity scores, and spatial models summarize comparative patterns in public records **only** — they **never** prove common authorship, linkage, or offender identity. See [`docs/PRIVACY_AND_ETHICS.md`](docs/PRIVACY_AND_ETHICS.md) for what was intentionally withheld from this open repository.

---

## Why This Repository Exists

This clean-room open-source repository preserves the reproducible code, verified public datasets, 300-DPI figures, and peer-reviewed methodology from an independent open-source intelligence (OSINT) and forensic-statistical review supporting lawful recovery efforts for burglary **`DOR-20261223-0165`** (`DOR-15`). It expands upon an initial frozen 115-record five-county public burglary register (`25 Dec 2021 – 24 Dec 2026`) by integrating exact town-centre WGS84 geodesics, OSRM road-network corridors, 36 months of official UK Police.uk API data, a quarantined 20-record regional expansion, primary *London Gazette* / MOD *JSP 761* forensic checks, zero-leakage case-linkage cross-validation, and an independent code & statistical peer review ([`docs/PEER_REVIEW_CHANGELOG.md`](docs/PEER_REVIEW_CHANGELOG.md)).

---

## 1. Priority Geographic Leads & Corridor Lines of Inquiry

![Five-County Geodesic Distribution, 10 km Grid Audit & Trunk-Road Proximity](figures/fig_spatial_corridors.png)

### 1.1 Exact Road-Network Geometry & Trunk Corridors Radiating From Poole
Auditing the initial baseline register's rounded 10 km grid against verified town-centre WGS84 coordinates across **99 localities** ([`data/deep_analysis/geocoded_towns.json`](data/deep_analysis/geocoded_towns.json)) revealed a **3.41 km MAE** (RMSE `4.19 km`, max `11.90 km`) and a **`−2.07 km` systematic downward compression around Poole** (collapsing Bournemouth `7.28 km → 0.0 km` and misclassifying 11.4%–15.8% of pairs near 20/30/50 km boundaries). Across Southern England, verified OSRM driving routes exceed straight-line geodesics by a median factor of **`1.29×`** (IQR `1.23–1.39×`).

- **Immediate Trunk-Road Access:** Poole (`DOR-15`) sits **`1.26 km`** from the **A35**, **`8.20 km`** from the **A338**, and **`8.87 km`** from the **A31**. Across the five counties, **`87.3%`** of Primary burglary appeals occur within 10 km of the 10-highway Southern England trunk network (`A31, A35, A338, A350, A38, M27, M3, A303, M4, M5`).
- **Four Primary Egress & Investigative Corridors:**
  1. **Eastbound `A31 → M27 → M3 / A3`:** West Moors (`18.11 km`), Ferndown (`15.72 km`), Southampton (`59.82 km` / ~48 min), Basingstoke–Aldershot (`102.49 km` / ~75 min), Surrey / Heathrow (`162.15 km` / ~100 min).
  2. **Northbound `A350 → A357 / A303 → M4`:** Blandford Forum (`20.1 km` geodesic), Stalbridge (`47.85 km` OSRM road / `51.6 min`; `38.71 km` geodesic), Sherborne (`58 km`), Chippenham (`97 km`).
  3. **Northeastbound `A338 / A354 → A303`:** Salisbury (`47 km`), Swindon (`115 km`), Broadwell, Oxfordshire (`177.95 km` road).
  4. **Westbound `A35 → A30 / M5 / A38`:** Bridport (`65 km`), Exeter (`126 km`), Plymouth (`192 km`), East Cornwall (`203 km`).

### 1.2 Critical Physical Recovery & Manufacturer Service-Centre Geography
1. **Swatch Group UK Service Hub — Southampton (`SO15 0JA`, ~30 miles / ~50 min east via A31/M27):** The official UK Omega servicing centre lies immediately along Poole's primary eastbound corridor. Even if the distinctive white SBS caseback of the stolen **Omega Seamaster Diver 300M Co-Axial GMT (`Ref. 2539.80.00`)** is swapped onto a commercial `Ref. 2535.80.00` back, the **8-digit factory serial persists permanently on the 7 o'clock lug underside and Calibre `2628` movement**.
2. **Bremont Military & Special Projects Division — Henley-on-Thames (`RG9 4GE`):** Maintains direct owner-to-serial allocation records for bespoke unit commissions; the stealth dial, bronze SBS rotor, and 5-canoe perimeter rim make every major component independently traceable at servicing.
3. **Local Physical Discard Awareness (`Poole / BCP / A35 / A31 / A338 / A350`):** Historical UK stolen-medal recoveries include high-publicity groups discarded near transport corridors, hedgerows, waterways, and railway embankments. Public appeals to local walkers, litter-pickers, and groundskeepers should highlight the **black `D.S.O.` box, red Coronation box, black GSM box, and court-mounted rack**, advising finders **not to handle items bare-handed** and to call Dorset Police `101`.

### 1.3 Open Regional Parallels vs. Documented Pre-Dec 2026 Sentenced Series *(Unlinked Context Only)*

No confirmed investigative link exists between `DOR-15` and any prior record below. Public sentencing reports are strictly separated from open parallels and **cannot establish individual whereabouts or custodial status on 22–23 Dec 2026** (appeals, remand credit, early release, licence conditions, or uncharged co-offenders remain strictly for Dorset Police PNC verification).

| Case / Group | Locality & Distance From Poole | Dates & Reported Features | Status & Operational Context |
|---|---|---|---|
| **`DOR-H11`** *(Frozen Primary)* | Winterborne Houghton, Dorset (`24.7 km` geo) | Aug 2023 — **Breitling SAS 138 Seawolf** military special-forces watch | **Open / Unsolved.** Ranks **`#1`** on fine-grained watch/medal specificity (`S4`) among frozen records (3.4-yr lag). |
| **`DOR-08 / DOR-14`** *(Group `ST`)* | Stalbridge, Dorset (`47.85 km` road / `51.6 min`) | Aug & 3 Nov 2026 — safes + jewellery; `DOR-14` notes evening window damage + suspicious van (`18:00–20:30`) | **Open / Unsolved.** Closest recent Dorset safe/window parallel (`#1` Combined LLR `+1.45`; with `EXP-DOR-04`, 4 Stalbridge burglaries in 11 months). |
| **`DOR-H18`** *(Frozen Primary)* | Stalbridge, Dorset (`47.85 km` road) | 11–14 Dec 2025 — **3 solid gold harp-shaped (non-military) medals** + 4 watches incl. Omega | **Open / Unsolved.** Demoted `#1 → #11` once non-military harp medals are distinguished from British military awards. |
| **`DOR-10..13`** *(Group `WM`)* | West Moors, Dorset (`18.11 km` road on A31) | 30 Sep – 11 Oct 2026 — 4 absent-occupant homes (safe, watches, jewellery, cash, graded Pokémon cards) | **Open / Unsolved.** Closest active A31 corridor residential cluster under Dorset CID appeal. |
| **`EXP-OXF-01`** *(Quarantined Tier-2)* | Broadwell, Oxfordshire (`177.95 km` road) | 11 Nov 2025 (Remembrance Day) — smashed rear window while veteran away + **modern operational medals** (NI, Afghanistan, Iraq, Kosovo, ACSM, Jubilees, LSGC) | **Open / Unsolved.** Closest bordering-county MO analogue (`fine IDF = 0.308`): calendar absence + rear window smash + modern veteran medals. |
| **`EXP-DOR-01`** *(Quarantined Tier-1A)* | Ferndown, Dorset (`15.72 km` road on A31) | 23–30 Jun 2026 — WWI medals, Victorian coins & stamps from home loft | **Open Appeal.** Closest local medal theft (non-forced theft in dwelling; unlinked). |
| **`EXP-HAM-02 / 03`** *(Quarantined Tier-1B)* | Aldershot / Basingstoke / Hook / Farnborough (`102.5 km` M3) | 18 & 30 Nov 2026 — 5 linked **early-evening post-dusk (`16:00–21:00`)** gold/jewellery/cash burglaries | **Open / Unsolved.** Demonstrates active travelling dusk burglary crews along M3 J4–J6 weeks before `DOR-15`. |
| **`EXP-SUR-01`** *(Court Precedent)* | Esher & Epsom, Surrey (`162.15 km` M3/A3) | Nov–Dec 2024 — 11+ pre-Christmas dusk affluent-home raids (>£80k watches/jewellery); **DNA on broken cordless angle-grinder blade** | **Sentenced (2025, Guildford Crown Court).** Empirically proves travelling residential watch crews carry cordless angle grinders into affluent homes. |
| **`HAM-01`, `PY`, `PL`, `TS`** *(Frozen Series)* | Southampton/Exeter, Plymouth, Poole, Torquay/Southampton | 2025–2026 watch & medal series (`DEV-H08/09` [PY] officially linked by police release) | **Documented Pre-Dec 2026 Custodial Sentences** (Aug 2026 4y 2m; May 2026 7y 6m; Nov 2026 5y 6m; Jul 2026 6 defendants 49y combined). *PNC verification required.* |

Full geocoding, corridor, and court-citation documentation: [`docs/REGIONAL_BURGLARY_OSINT.md`](docs/REGIONAL_BURGLARY_OSINT.md).

---

## 2. Statistical Methodology, Zero-Leakage Validation & What Survives Peer Review

A core contribution of this repository is separating **robust statistical findings** from **artifacts of spatial quantization, reporting-wave confounding, validation leakage, and small-sample overfitting**. Every model was independently audited and recalibrated in Phase 2 ([`docs/PEER_REVIEW_CHANGELOG.md`](docs/PEER_REVIEW_CHANGELOG.md)).

### 2.1 Multi-Scale Space-Time Clustering, Ascertainment Skew & Null Self-Excitation
![Multi-Scale Knox Matrices, Diggle D0 & Near-Repeat Rings](figures/fig_knox_spacetime_heatmap.png)

- **Exact Town-Proxy Haversine Audit (`analysis.py` 30 km / 90 d Strict Screen):** Replacing the 10 km grid with exact town-centre WGS84 distances shifts observed strict pairs from **`15 → 16` Primary** ($p = 0.628 \to 0.430$) and **`17 → 18` Broad** ($p = 0.581 \to 0.411$) — confirming the baseline null result is robust to grid quantization.
- **Why Naive Pooled Clustering Collapses (County × Year Ascertainment Waves):** Relative to five-year official police-force burglary volumes ([`data/baseline/forces.json`](data/baseline/forces.json)), appeal capture varies **`14.1×`** across forces ($p = 1.73 \times 10^{-7}$) and **`26.3×` in 2026 alone** (Dorset `3.43` vs. Avon & Somerset `0.13` per 1,000 burglaries), with **81.3%** of Hampshire appeals in 2022–2024 vs. **57.1%** of Dorset appeals in 2025–2026. Across 42 Knox cutoffs (`5–75 km × 7–180 d`, 10,000 permutations), an unstratified pooled test flags **5–7 BH-FDR cells** and Diggle $p = 0.006$, whereas **stratifying within `(county, year)` yields `0 / 42` FDR/Holm cells** (omnibus $p = 0.106$–$0.638$, Diggle $p = 0.299$, Partial Mantel $r = -0.009, p = 0.791$). One-per-source deduplication (`n = 77`) halves `0–5 km × 0–14 d` near-repeat from `2.49×` to `1.25×`.
- **Null Highway Contrasts & Null Regional Hawkes Process:** Once the missing **A38, A350, and M4** corridors are included, within-corpus highway proximity contrasts vanish completely (Medal vs. non-Medal $p = 0.853$, Kruskal-Wallis $p = 0.943$). Continuous-time Hawkes modeling finds **zero regional self-excitation** ($\hat{\eta} = 0.018$, parametric bootstrap LRT $p = 0.479$; Homogeneous Poisson wins AIC/BIC).

### 2.2 Zero-Leakage Incident-Disjoint Case Linkage Triage (`0.0%` Overlap)
![Zero-Leakage Incident-Disjoint Case Linkage Validation](figures/fig_cla_roc_validation.png)

Rebuilding Module 2 with **strict Zero-Leakage Incident-Disjoint Cross-Validation** (`K=3` Benchmark / `K=4` Extended × 50 repeated splits; holding out complete series **and** background incidents so `0.0%` of evaluation pairs touch any training/calibration incident; renaming `"same site"` → `"same premises type"`) exposes severe **operational-window compression**:

| Cohort & Comparison Window | Pairs | Time Only AUC | Space Only AUC (`Hits@10`) | Combined Bayes LLR AUC (`50-Rep`) | `PR-AUC` | Combined `Hits@10` (`P@10`) | Press MO Only AUC |
|---|---:|---:|---|---:|---:|---:|---:|
| **Benchmark · All Pairs** (`7` links) | 3,403 | 0.9727 | 0.8915 (`0.80`) | **0.9866** | 0.1851 | `1.89 / 7` (`18.9%`) | 0.4791 |
| **Benchmark · `≤ 180 d`** (`7` links) | 604 | 0.8447 | 0.8789 (`2.86`) | **0.9289** | 0.1870 | `1.89 / 7` (`18.9%`) | 0.4816 |
| **Benchmark · `≤ 90 d`** (`7` links) | 315 | **0.6990** | **0.8697 (`4.00 / 7`)** | **0.8785** | 0.1972 | **`2.03 / 7` (`20.3%`)** | **0.4756** |
| **Extended · All Pairs** (`8` links, +`TS`) | 5,356 | 0.9740 | 0.7942 (`0.53`) | **0.9890** | 0.1533 | `1.43 / 8` (`14.3%`) | 0.4776 |
| **Extended · `≤ 180 d`** (`8` links) | 1,001 | 0.8601 | 0.7881 (`1.90`) | **0.9413** | 0.1537 | `1.43 / 8` (`14.3%`) | 0.4809 |
| **Extended · `≤ 90 d`** (`8` links) | 526 | **0.7319** | **0.7860 (`3.33 / 8`)** | **0.8977** | 0.1583 | **`1.43 / 8` (`14.3%`)** | **0.4778** |

**Key Methodological Findings:**
- Inside a realistic `≤ 90 d` triage window, **Time Only drops to `AUC 0.699` (`0.00/7` Hits@10)**, **Space Only achieves the highest top-10 local hit rate (`4.00/7`, `P@10 = 40%`, `PR-AUC = 0.297`)**, and **press-reported MO carries zero positive linkage signal (`AUC = 0.476`, `0/8` overlap)** because brief public appeals systematically omit entry tools and MO details. With only 7–8 labelled links across 3–4 series, CLA scores support **exploratory triage ranking only**, never calibrated linkage probabilities.
- **Hybrid Archetype & Baseline Coding Audits:** Across Primary (`N = 79`), `watch / taken` and `safe / taken` are strongly mutually exclusive (`OR = 0.04, q < 0.0001`), and `0/54` Primary Homes mention an `angle grinder`, making `DOR-15` a structural boundary hybrid under EM Latent Class Analysis (`K=3`, entropy `0.962`) and MCA (`96.4%` Benzécri Dim 1–2). Meanwhile, baseline audit confirmed that `prepare.py` lines 73–75 wrongly suppressed reported `forced entry` on `DOR-07` (whereas `HAM-H30`'s `"jewellery box"` alone does not establish confirmed jewellery theft), and Stalbridge tests (`0.0143` fixed Dorset; `0.2143` single-bundle `SJ`; `0.4551` 17 non-ubiquitous pairs; `0.9390` all 18 pairs) represent distinct statistical questions showing `DOR-08`/`DOR-14`'s shared traits are compatible with chance co-occurrence.

### 2.3 Descriptive Solstice Twilight & Official 36-Month Police.uk NB2 Volume Sensitivity
![Circadian Polar Clock, Sunset Alignment & Primary Homes Contrast](figures/fig_circadian_twilight.png)
![Monthly Appeals, Null Hawkes & Police.uk 36-Month NB2 Sensitivity](figures/fig_seasonality_hawkes.png)

- **Descriptive Solstice Twilight (`Poole, 22 Dec 2026`):** Exact NOAA ephemeris gives sunset **`16:05 GMT`** and civil dusk **`16:45 GMT`** (`DOR-15`'s 18 h 15 m overnight window `16:00–10:15` spans `88.0%` astronomical darkness). While all-premises clock windows show post-dusk enrichment (`Primary n = 40`: `RR = 1.66×`, $p = 0.055$; `Broad n = 52`: `RR = 1.74×`, $p = 0.014$), **Primary Homes Only (`n = 26`) is non-significant (`RR = 1.42×, p = 0.422`)**. An 18 h 15 m overnight window starting near sunset is **purely descriptive and cannot establish actual entry hour or offender intent**.
- **Official 36-Month Police.uk NB2 GLMs (`2023-11` to `2026-10` — `6,753` Dorset, `4,411` BCP, `1,402` Poole; Stalbridge 1-mi exact `3 vs 6`):**
  - Multi-year trends decline (`−12.7%/yr` Dorset, $p < 0.0001$; `−9.1%/yr` Poole, $p = 0.010$); `70.8%` of Poole burglaries and `79.8%` of North Dorset Rural burglaries closed with *"No suspect identified"*.
  - **Like-for-Like June–October Poole Totals:** **`249` (2024) → `151` (2025) → `209` (2026)** (`+38.4%` YoY vs. the low 2025 trough, yet **`−16.1%` below 2024**).
  - **Fragile December Interaction (Only 3 Decembers Observed):** Poole vs. North Dorset NB2 gives `p = 0.0403` under a shared annual harmonic, **but collapses to `p = 0.1165` (NS) with area-specific seasonal cycles** and **`p = 0.0654–0.1273` (NS)** across all three Leave-One-December-Out fits — **not an established regional December effect**.

### 2.4 Non-Probabilistic Scene-Fact Matrix, Assumption Sensitivity & Qualitative Priorities
![Non-Probabilistic ACH Matrix, Assumption-Sensitivity Audit & Qualitative Priorities](figures/fig_bayesian_ach_search_allocation.png)

Speculative offender-motive percentages and hand-assigned search-budget shares were removed following peer review because omitting a single unestimable term (`0/54` grinder press mentions) or halving overlapping weights shifts hypothetical `H2` weights by **25.5–39.2 percentage points** (`93.7% → 72.4% / 75.4% / 54.5%`). Instead, [`docs/CASE_LINKAGE_AND_ACH_AUDIT.md`](docs/CASE_LINKAGE_AND_ACH_AUDIT.md) provides:
1. **Five Police-Only Scene Discriminators (`U1–U5`):** (1) whether comparable non-medal valuables were bypassed, (2) exact angle-grinder target (heavy safe vs. entry security vs. none), (3) CCTV/ANPR direct single-house approach vs. multi-property prowling, (4) concealed storage breach vs. open display, and (5) same-night neighbouring Poole offences.
2. **Qualitative Time-Phased Priority Tiers (`P0–P3`):** Continuous **`P0`** stolen-property & trade registry coverage (supported by Watch Register 2025 telemetry: `35%` located in 0–6m, `15%` 6–12m, `50%` >12m across 1,375 located watches), continuous **3-hour** marketplace monitoring (`eBay UK` priority + verified matcher/change-tracking upgrades in [`monitoring/public_search_spec.json`](monitoring/public_search_spec.json)), local corridor discard awareness, and longer-horizon auction/international watch coverage.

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
├── requirements.txt                           # Python 3.10+ dependencies
├── data/
│   ├── baseline/                              # Frozen 115-record five-county register, forces & towns
│   ├── stalbridge/                            # Stalbridge & Poole baseline sensitivity data & results
│   └── deep_analysis/                         # Verified WGS84 geocodes, Police.uk 36m API, sanitized OSINT JSONs
├── scripts/
│   ├── README.md                              # Script execution & reproducibility guide
│   ├── baseline/                              # Frozen five-county baseline pipeline & verifier
│   ├── stalbridge/                            # Stalbridge & Poole exact conditional & benchmark scripts
│   └── deep_analysis/
│       ├── spatial_temporal.py                # Pillars 1–4 spatiotemporal, twilight, Hawkes & Police.uk NB2 GLMs
│       ├── case_linkage.py                    # Modules 1–5 baseline audit, zero-leakage CLA & ACH sensitivity
│       └── public_audit.py                    # Standalone OPSEC, link integrity & Tier-3 raw-data replication gate
├── results/
│   ├── spatial_temporal_results.json          # Deterministic spatiotemporal & NB2 GLM outputs
│   ├── case_linkage_results.json              # Deterministic zero-leakage CLA & ACH outputs
│   └── public_verification_log.json           # Pre-publish OPSEC, link & Tier-3 replication ledger
├── figures/                                   # 8 standalone-regenerated 300-DPI PNG statistical figures
├── monitoring/
│   └── public_search_spec.json                # Public-safe 3-hour monitoring & matcher gap specification
└── docs/
    ├── EXECUTIVE_SUMMARY.md                   # Unified peer-reviewed synthesis
    ├── ARTIFACT_IDENTIFICATION_GUIDE.md       # Complete 11-medal & 2-watch visual/Gazette guide
    ├── REGIONAL_BURGLARY_OSINT.md             # Regional parallels, corridors, Police.uk & anonymized court annex
    ├── SPATIOTEMPORAL_FORENSICS.md            # Full spatiotemporal, twilight, Hawkes & NB2 report
    ├── CASE_LINKAGE_AND_ACH_AUDIT.md          # Full baseline audit, zero-leakage CLA & ACH report
    ├── RECOVERY_TYPOLOGY_AND_MONITORING_SPEC.md # 28-case typology, aggregate audit & matcher engineering
    ├── PEER_REVIEW_CHANGELOG.md               # Transparent Phase 1 -> Phase 2 peer-review remediation log
    └── PRIVACY_AND_ETHICS.md                  # Clean-room withholding disclosure & ethical guardrails
```

### Reproduce Every Result & Figure Locally
```bash
python3 -m pip install -r requirements.txt

# 1. Verify frozen baseline & Stalbridge datasets
python3 scripts/baseline/verify.py
python3 scripts/stalbridge/verify.py

# 2. Regenerate all deep-analysis JSON outputs & 8 300-DPI figures (deterministic seed 20261224)
python3 scripts/deep_analysis/spatial_temporal.py
python3 scripts/deep_analysis/case_linkage.py

# 3. Run standalone OPSEC, relative-link & Tier-3 raw-data statistical replication gate
python3 scripts/deep_analysis/public_audit.py
```
