# Phase 4 Corpus Provenance & Methodology Audit

**Generated:** `2026-12-24T21:05:00Z`  
**Owner:** Regional Crime Corpus & Open-Data OSINT Researcher (`@corpus-osint`)  
**Scope:** Independent evidence-base inputs for Phase 4 confirmatory analyses (Matched Case-Control, 5-Force Hierarchical Ascertainment, Aoristic Temporal Signature, Multilayer Network Analysis, and Independent Prospective Linkage Validation) addressing the structural biases identified in the independent 16-configuration ranking sensitivity audit.

> **OPSEC & Integrity Guardrails:** All Phase 4 files reside strictly inside `data/deep_analysis/` and `deep_analysis/osint/`. All 79 baseline files tracked in `SHA256SUMS`, plus `monitoring/` and `public_release/`, remain completely untouched. Every locality is geocoded strictly to **town-centre WGS84 coordinates only**; zero residential street names, house numbers, full residential BH postcodes, private victim names, defendant/offender names (in analytical fields), or personal military service numbers are stored. Zero Google grounding redirect URLs appear in any file.

---

## 1. Deliverable Inventory

| Deliverable | Path | Size / Records | Key Consumers |
|---|---|---|---|
| **Matched Property-Blind Controls + 5-Force Denominators** | [matched_controls_southern_england.json](../data/deep_analysis/matched_controls_southern_england.json) | `80` residential (`Home`) controls + `5`-force ONS (`YE Jun 2026`) & `36`-month Police.uk (`2023-11`–`2026-10`) exposure tables | `@spatial-stats` (Methods 1, 2, 4, 6), `@linkage-stats` (background negatives) |
| **Independent Linked UK Residential Burglary Series** | [independent_linked_series.json](../data/deep_analysis/independent_linked_series.json) | `19` court-convicted series, `72` residential incidents, `118` linked pairs (`6` strictly prospective, `37` exact-day retrospective, `75` window retrospective) | `@linkage-stats` (Method 3 independent validation) |
| **Phase 4 Corpus Provenance Report** | [phase4_corpus_provenance.md](PHASE4_CORPUS_PROVENANCE.md) | Methodology, boundary adjustments, data-quality flags, and prospective audit log | `@synthesizer`, `@coordinator` |

---

## 2. Matched Property-Blind Residential Controls (`n = 80`)

### 2.1 Property-Blind Sampling Protocol
To remove the property-selection bias inherent in the frozen 115-row corpus (which was constructed by searching specifically for watches, medals, safes, and angle grinders), all `80` matched controls (`CTL-01` through `CTL-80`) were sampled **strictly without property keywords** (`watch`, `medal`, `safe`, `grinder`, `Omega`, `Rolex`, `Bremont` excluded from every query):

1. **Dorset (`n = 24`, 100% official `police_press_release`):** Full chronological crawl of Dorset Police's official Appeals portal (`https://news.dorset.police.uk/filtered-search/?pgNum=1..42&sub=DPAppeals`), filtering solely for `"burglar"` in headline/card text, retaining every non-duplicate residential (`Home`) burglary or attempted residential burglary appeal and extracting exact Orlo `Release date:` publication timestamps (`80/80` exact ISO publication dates across the full file).
2. **Somerset (`n = 15`, 100% official `police_press_release`):** Chronological crawl of Avon & Somerset Police's official Appeals archive (`https://www.avonandsomerset.police.uk/news/category/appeals/?s=burglary`, pages 1–3), strictly restricted to ceremonial Somerset (`Somerset` unitary, `Bath and North East Somerset`, and `North Somerset`) and explicitly excluding `Bristol` and `South Gloucestershire`.
3. **Devon (`n = 12`, `9` official `police_press_release` + `3` `local_news`):** Chronological crawl of Devon & Cornwall Police's official Appeals portal (`https://news.devon-cornwall.police.uk/filtered-search/?pgNum=1..34&sub=DCAppeals`) supplemented by property-blind Devon regional press appeals, strictly excluding Cornwall and any record duplicating frozen `observations.json` (`DEV-05` Dawlish Nov 5 and `DEV-06` Uffculme Nov 14–16 were detected and excluded).
4. **Hampshire (`n = 18`, `6` official `police_press_release` / Hampshire Alert + `12` `local_news`) & Wiltshire (`n = 11`, `2` official `police_press_release` + `9` `local_news`):** Because `hampshire.police.uk` and `wiltshire.police.uk` restrict automated HTTP requests via WAF, residential burglary appeals across matched 2025–2026 months were sampled property-blind from public search indices, official Neighbourhood Alert notices, and regional Newsquest/Tindle press (`Daily Echo`, `Hampshire Chronicle`, `Basingstoke Gazette`, `Alton Herald`, `Wiltshire Times`, `Gazette & Herald`, `Swindon Advertiser`, `Salisbury Journal`). One Wiltshire candidate (`Brinkworth`, Jul 26, 2026) matched frozen `WIL-02` by `(county, town, date)` and was excluded.

### 2.2 Sample Composition & Deduplication Verification
- **Zero overlap with frozen `observations.json`:** Asserted programmatically by canonical URL, numeric crime reference, and `(county, town, incident_start)`.
- **Coverage:** `57` official `police_press_release` (`71.3%`) and `23` `local_news` (`28.8%`); `36/80` (`45.0%`) in matched October–December months (`2025` & `2026`); `8` multi-incident `bundle_id` bulletins (`24` bundled rows, `56` single-incident appeals) enabling bulletin-clustered permutation tests.
- **Aoristic temporal resolution:** `61/80` (`76.3%`) carry exact start/end clock hours converted to **both UTC (`start_hour_utc` / `end_hour_utc`, properly shifting UK BST `UTC+1` dates) and local wall-clock hours (`start_hour_local` / `end_hour_local`)**.

### 2.3 Empirical Proof of Property-Blind Selection Contrast
Comparing the property-blind controls (`n = 80`) against the frozen `observations.json` residential baseline (`site == "Home"`, `n = 76`) quantitatively confirms the magnitude of property ascertainment in the baseline corpus:

| Property / MO Tag | Property-Blind Controls (`n = 80`) | Frozen Baseline Homes (`n = 76`) | Contrast |
|---|---:|---:|---|
| `watch` | **3.8%** (`3/80`) | **68.4%** (`52/76`) | `18.0×` enriched in frozen corpus |
| `medal` | **0.0%** (`0/80`) | **9.2%** (`7/76`) | Exclusive to targeted selection |
| `safe` | **1.2%** (`1/80`) | **22.4%** (`17/76`) | `18.7×` enriched in frozen corpus |
| `grinder` | **0.0%** (`0/80`) | **2.6%** (`2/76`) | Exclusive to targeted selection |
| `jewellery` | **35.0%** (`28/80`) | — | Dominant ordinary target |
| `cash` | **32.5%** (`26/80`) | — | Dominant ordinary target |
| `vehicle` or `car_keys` | **18.8%** (`15/80`) | — | High-frequency ordinary MO |
| `nothing_stolen` (incl. disturbed/attempted) | **13.8%** (`11/80`) | — | Underrepresented in property-targeted corpora |

---

## 3. Official 5-Force & 5-Study-County Exposure Denominators

### 3.1 Official ONS Recorded Crime (Year Ending June 2026) & Boundary Adjustment
Official Police Force Area (PFA) and Community Safety Partnership (CSP) figures were extracted directly from the Office for National Statistics workbook `pfatablesyejune2026.xlsx` (`Table P1–P4` and `Table C2`, covering July 2025 – June 2026). All five PFA burglary totals match `forces.json` (`monthsToJune26`) to the exact integer (`0` discrepancy).

**Critical Boundary Finding for Hierarchical Ascertainment:** Three of the five study counties are strict geographic subsets of their Police Force Areas. Using unadjusted PFA totals dramatically inflates exposure denominators—most severely for **Somerset**, where **Bristol + South Gloucestershire account for 53.7% of Avon & Somerset PFA burglaries** (`>2.2×` denominator inflation if unadjusted):

| Police Force Area (PFA) | ONS PFA Total (`Res` / `Non-Res`) | Exact Study-County Subset | Study-County Total (`Res` / `Non-Res`) | Excluded Out-of-County PFA Share |
|---|---:|---|---:|---|
| **Dorset** | `2,333` (`1,477` / `856`) | Dorset (`Dorset` + `Bournemouth` + `Poole` + unassigned) | `2,333` (`1,477` / `856`) | `0.0%` |
| **Wiltshire** | `1,693` (`1,146` / `547`) | Wiltshire (`Wiltshire` + `Swindon` + unassigned) | `1,693` (`1,146` / `547`) | `0.0%` |
| **Hampshire & IoW** | `5,663` (`3,785` / `1,878`) | Mainland Hampshire (excl. Isle of Wight) | `5,399` (`3,630` / `1,769`) | `4.7%` (`Isle of Wight`: `264` total / `155` res) |
| **Devon & Cornwall** | `3,547` (`2,240` / `1,307`) | Devon (`Plymouth`, `Torbay`, `Exeter`, `East & Mid`, `North`, `South Devon & Dartmoor`) | `2,608` (`1,622` / `986`) | `26.5%` (`Cornwall` + `Scilly`: `939` total / `618` res) |
| **Avon & Somerset** | `7,672` (`4,836` / `2,836`) | Ceremonial Somerset (`Somerset` + `B&NES` + `North Somerset`) | `3,396` (`2,186` / `1,210`) | `53.7%` (`Bristol` `2,931` + `South Glos` `1,186`; `Somerset` unitary alone = `1,834` / `1,173` res) |

### 3.2 Police.uk 36-Month Monthly Series (`2023-11` – `2026-10`) & Data-Quality Flags
All `36` available months (`2023-11` through `2026-10`) were pulled from `POST https://data.police.uk/api/crimes-street/burglary` (passing `date` inside the POST body with strict response-month assertions across three non-capped regional tiles, deduplicated by crime `id`) and spatially classified via ray-casting against official ONS Open Geography Portal `PFA23` (Dec 2023) and `CTYUA23` (May 2023) BGC GeoJSON polygons.

Cross-validation of `2025-07` through `2026-06` Police.uk sums against ONS `Table P1` (`Devon & Cornwall` `97.2%`, `Wiltshire` `95.5%`, `Avon & Somerset` `93.2%`, `Hampshire` `92.4%`, `Dorset` `87.4%`) uncovered **two Police.uk upload anomalies** explicitly flagged in `five_force_exposure.data_quality_flags`:
1. **`Hampshire 2025-08` (Missing Upload Anomaly):** Police.uk returns only `87` burglaries inside Hampshire PFA in `2025-08` (`0` in Southampton, `0` in Portsmouth, `0` in Basingstoke) compared with `475–506/month` in adjacent months. This single missing upload explains the entire `431`-crime shortfall between Hampshire's 12-month Police.uk sum (`5,232`) and ONS `Table P1` (`5,663`). Analysts must use ONS Table P1/C2 for annual denominators and mask/impute `2025-08` in Hampshire monthly time-series models.
2. **`Devon & Cornwall 2023-11` (Partial Upload Anomaly):** Police.uk returns `158` burglaries in `2023-11` vs `254–388/month` across the remaining 35 months; exclude or mask `2023-11` in seasonal D&C baselines.

---

## 4. Independent Linked UK Residential Burglary Series (`n = 19` Series, `118` Pairs)

### 4.1 Construction & Strict Disjointness
To enable out-of-sample evaluation of crime-linkage models without training/testing leakage from the frozen benchmark pairs (`PL`, `BH`, `FA`), we compiled **`19` completely independent, officially convicted UK residential (`Home`) burglary series** (`IND-S01` through `IND-S19`), spanning **`72` residential incidents** and **`118` officially linked same-offender pairs**:
- **Geographic distribution:** `11` series inside the 5-county core / bordering SW–SE corridor (`Dorset`, `Hampshire`, `Dorset & Wiltshire`, `Avon & Somerset`, `Surrey & Hampshire`) and `8` wider England series (`Sussex`, `Sussex & Surrey`, `Oxfordshire`, `Gloucestershire / West Mercia`, `Midlands`, `Cheshire`).
- **Strict disjointness:** Zero overlap with any of the `115` frozen rows in `observations.json`. During screening, candidate convictions matching frozen groups `PL` (Poole Jan–Apr 2026), `FA` (Farnborough Oct 2025), `TS` (Swindon/Torquay Jan 2026), and `PY` (Plymouth Nov 2025) were identified and strictly excluded.
- **Strict evidential linkage:** Only incidents officially confirmed in court convictions or charge notices were encoded. Where an unlinked regional appeal resembled an OCG's MO (e.g., an Alderley Edge ladder-entry appeal on 2024-11-15 vs. Operation Ambler `IND-S17`), it was **not** assumed linked without official police confirmation.

### 4.2 Prospective vs. Retrospective Audit (Astra §4.1)
Every incident across all `19` series was actively audited against police newsrooms and local news archives for an **independent public appeal published strictly prior to a subsequent crime in the same series** (`pre_linkage_publication_date < later_incident_start`).

| Audit Stratum | Series | Incidents | Linked Pairs | Notes |
|---|---:|---:|---:|---|
| **Strictly Prospective (`is_truly_prospective = true`)** | **2** (`10.5%`) | 7 | **6** (`5.1%`) | Verified `pre_linkage_appeal_url` dated `24`–`241` days strictly before later crime; `decision_date_public_facts` contains strictly decision-date-only public facts |
| **Retrospective — Exact Incident Dates** | **7** (+2 partial in `IND-S01/S02`) | 29 | **37** (`31.4%`) | Exact day-level dates & town coordinates verified from Crown Court reporting; no prior public appeal found |
| **Retrospective — Series Window** | **10** | 36 | **75** (`63.6%`) | Exact towns & MO verified from Crown Court reporting within a documented multi-week/month offending window |
| **Total Independent Dataset** | **19** | **72** | **118** | `100%` court-convicted residential (`Home`) burglary series |

#### Verified Truly Prospective Pairs (`n = 6` across `IND-S01` & `IND-S02`)
| Series | Earlier Incident -> Later Incident | Pre-Linkage Appeal Date | Later Crime Date | Lead Time | Inter-Crime Gap | Distance | Pre-Linkage Source |
|---|---|---|---|---:|---:|---:|---|
| `IND-S01` (Dorset) | `IND-S01-02` -> `IND-S01-03` | `2024-11-29` | `2024-12-23` | `24 d` | `28 d` | `0.00 km` | Bournemouth Echo / Dorset Police CCTV appeal |
| `IND-S02` (Cheshire) | `IND-S02-01` -> `IND-S02-02` | `2024-09-20` | `2024-11-02` | `43 d` | `77 d` | `3.53 km` | Silk 106.9 / Cheshire Police CCTV appeal (`24000714416`) |
| `IND-S02` (Cheshire) | `IND-S02-01` -> `IND-S02-03` | `2024-09-20` | `2024-11-02` | `43 d` | `77 d` | `3.53 km` | Silk 106.9 / Cheshire Police CCTV appeal (`24000714416`) |
| `IND-S02` (Cheshire) | `IND-S02-01` -> `IND-S02-04` | `2024-09-20` | `2025-05-19` | `241 d` | `275 d` | `4.09 km` | Silk 106.9 / Cheshire Police CCTV appeal (`24000714416`) |
| `IND-S02` (Cheshire) | `IND-S02-02` -> `IND-S02-04` | `2024-11-05` | `2025-05-19` | `195 d` | `198 d` | `7.35 km` | Cheshire Police renewed appeal (`IML 1954298`) |
| `IND-S02` (Cheshire) | `IND-S02-03` -> `IND-S02-04` | `2024-11-05` | `2025-05-19` | `195 d` | `198 d` | `7.35 km` | Cheshire Police renewed appeal (`IML 1954298`) |

#### Structural Finding on Prospective Observability
Only **2 of 19 (`10.5%`)** real UK convicted serial residential burglary series—and **6 of 118 (`5.1%`)** linked pairs—yielded a verifiable pre-linkage public appeal published strictly prior to a subsequent burglary. The remaining `17/19` (`89.5%`) fell into two structural failure modes for open-source prospective linkage:
1. **Sub-appeal-latency bursts:** Rapid multi-home sprees lasting `1 hour` to `15 days` (`IND-S03` 16h, `IND-S04` 15d, `IND-S05` 7d, `IND-S08` 1h, `IND-S13` 13d, `IND-S14` 24h, `IND-S16` few days) conclude before police typically issue a public media appeal.
2. **Covert forensic/ANPR linkage of multi-month OCGs:** Multi-month travelling networks (`IND-S09`, `IND-S10`, `IND-S17` Operation Ambler, `IND-S18`, `IND-S19`) are routinely linked internally via ANPR, footwear marks, blood DNA, and CCTV without issuing public pre-arrest appeals on early offences. Even mid-series bail arrests (`IND-S12`, `IND-S15`) rarely generate public pre-linkage appeals.

This empirical finding directly reinforces Astra §4.1: retrospective conviction-based linkage benchmarks systematically overstate real-world prospective utility unless paired with strict decision-date auditing.

---

## 5. Summary of All 19 Independent Linked Series

| Series ID | Region / Force | Core 5-Co? | Incidents | Pairs | Prospective Pairs | Date Span | Court & Outcome (Anonymized) |
|---|---|---|---:|---:|---:|---|---|
| `IND-S01` | Dorset (`Dorset Police`) | Yes | 3 | 3 | **1** | `2024-11-21`..`2024-12-23` | Bournemouth CC (`2026-02-13`), 6 yrs |
| `IND-S02` | Cheshire (`Cheshire Constabulary`) | No | 4 | 6 | **5** | `2024-08-17`..`2025-05-19` | Chester CC (`2025-11-11`), 8 yrs |
| `IND-S03` | Dorset (`Dorset Police`) | Yes | 3 | 3 | 0 | `2025-03-12`..`2025-03-13` | Bournemouth CC (`2025-07-30`), 4y 6m |
| `IND-S04` | Dorset & Wiltshire (`Dorset / Wiltshire`) | Yes | 4 | 6 | 0 | `2025-08-26`..`2025-09-09` | Winchester CC (`2025-11-20`), 4y 8m |
| `IND-S05` | Dorset (`Dorset Police`) | Yes | 3 | 3 | 0 | `2025-08-19`..`2025-08-26` | Bournemouth CC (`2025-10-09`), 4 yrs |
| `IND-S06` | Hampshire (`Hampshire & IoW`) | Yes | 2 | 1 | 0 | `2025-03-11`..`2025-06-02` | Winchester CC (`2025-07-04`), 4 yrs |
| `IND-S07` | Hampshire (`Hampshire & IoW`) | Yes | 2 | 1 | 0 | `2025-07-17`..`2025-12-29` | Southampton CC (`2026-03-05`), custodial |
| `IND-S08` | Hampshire (`Hampshire & IoW`) | Yes | 2 | 1 | 0 | `2025-08-05` | Southampton CC (`2026-02-23`), 8y 9m comb. |
| `IND-S09` | Avon & Somerset (`Avon & Somerset`) | Yes | 5 | 10 | 0 | `2026-03-01`..`2026-04-07` | Bristol CC (`2026-10-07`), 10y 5m comb. |
| `IND-S10` | Avon & Somerset / Glos (`Avon & Somerset`) | Yes | 4 | 6 | 0 | `2026-06-15`..`2026-08-09` | Bristol CC (`2026-11-12`), 4y 2m YOI |
| `IND-S11` | Somerset (`Avon & Somerset`) | Yes | 4 | 6 | 0 | `2024-10-19`..`2025-02-28` | Taunton CC (`2025-05-23`), 2y 7m |
| `IND-S12` | Oxfordshire (`Thames Valley`) | No | 3 | 3 | 0 | `2023-12-16`..`2024-03-21` | Oxford CC (`2024-06-17`), 3y 5m |
| `IND-S13` | Sussex (`Sussex Police`) | No | 4 | 6 | 0 | `2022-12-10`..`2022-12-23` | Lewes CC (`2023-09-08`), 5y 9m |
| `IND-S14` | Sussex & Surrey (`Sussex / Surrey`) | No | 5 | 10 | 0 | `2022-03-29` | Lewes CC (`2022-08-30`), 6 yrs |
| `IND-S15` | Sussex (`Sussex Police`) | No | 2 | 1 | 0 | `2025-07-10`..`2025-08-10` | Lewes/Brighton (`2025-10-14`), custodial |
| `IND-S16` | Oxfordshire (`Thames Valley`) | No | 7 | 21 | 0 | `2026-06-01`..`2026-06-30` | Oxford CC (`2026-09-04`), 29 mos |
| `IND-S17` | West Midlands / Worcs / Staffs (`Cheshire / W. Mercia / Staffs`) | No | 6 | 15 | 0 | `2023-12-01`..`2025-02-14` | Chester CC (`2026-04-15`), ~50y comb. |
| `IND-S18` | Surrey & Hampshire (`Surrey / Hampshire`) | Yes | 4 | 6 | 0 | `2024-12-12`..`2025-01-31` | Guildford CC (`2026-06-26`), 16y comb. |
| `IND-S19` | Glos / Herefordshire / Worcs (`West Mercia / Glos`) | No | 5 | 10 | 0 | `2025-10-01`..`2026-01-31` | Worcester CC (`2026-03-20`), 3 yrs |

---

## 6. QA, OPSEC & Workspace Integrity Verification

All automated checks passed on `2026-12-24`:
- **Baseline immutability:** `/usr/bin/shasum -a 256 -c SHA256SUMS` -> **79/79 OK** (`public_release/` and `monitoring/` untouched).
- **JSON schema & referential integrity:** Both JSON deliverables parse cleanly; all `56` control towns and `51` series towns pass WGS84 county/England coordinate validation.
- **Disjointness:** `0` URL, crime-ref, or `(county, town, date)` overlaps with frozen 115-row `observations.json`.
- **Canonical URLs:** `0` Google grounding redirect links across all three deliverables.
- **OPSEC hygiene:** `0` residential street names, `0` BH full postcodes, `0` victim names, `0` defendant names in analytical JSON fields or provenance prose, and `0` occurrences of personal military service numbers.
