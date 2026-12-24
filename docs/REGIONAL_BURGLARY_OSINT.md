# Regional Crime Corpus & Open-Data OSINT Synthesis

**Case Reference:** `DOR-20261223-0165` (`DOR-15` — Poole area residential burglary, 22–23 December 2026)  
**Snapshot Date:** 24 December 2026 (Sanitized Public-Release Edition)  
**Scope & Guardrails:** Strictly lawful public OSINT and official UK open data. The frozen 115-record baseline ([`data/baseline/observations.json`](../data/baseline/observations.json)) is strictly separated from all newly compiled records ([`data/deep_analysis/corpus_expansion_public.json`](../data/deep_analysis/corpus_expansion_public.json)). Zero residential street addresses, zero private victim names, zero unconvicted suspect names, and zero individual defendant names appear in this open release (official Crown Court sentencing citations in **Annex A** are anonymized to court name, month/year, sentence term, and official police/press URL). Public sentencing reports are **never** treated as proof of an individual's whereabouts or custodial status on 22–23 December 2026. All coordinates are town-centre or suburb-centroid WGS84 proxies only.

---

## 1. Executive Summary & Data Inventory

| Public Data File | Relative Path | Key Coverage & Validation |
|---|---|---|
| Exact Geocoding & Corridor Map | [`data/deep_analysis/geocoded_towns.json`](../data/deep_analysis/geocoded_towns.json) | **99 verified localities** covering **77/77** unique `(county, town)` labels (**115/115** frozen IDs, incl. component splits for multi-place series `DEV-03`, `HAM-01`, `SOM-01`) + 22 component/exclusion/expansion localities. Town-centre WGS84 coordinates, OSRM road distances & free-flow drive times from Poole, arterial road corridors, and 10 km grid quantization audit. |
| Regional Corpus Expansion & Audits | [`data/deep_analysis/corpus_expansion_public.json`](../data/deep_analysis/corpus_expansion_public.json) | **12 structured audits** on open/high-similarity frozen records & exclusions (`documented_pre_dec2026_custodial_sentence` + PNC caveat; defendant names anonymized); `prepare.py` lines 73–75 coding-audit note; **20 newly compiled verified records** across 3 quarantined tiers (4 Tier-1A, 12 Tier-1B, 4 Tier-2 bordering-county); **10 verified UK travelling-burglary OCG court convictions** (2023–2026). |
| Official Crime Volume & Open Data | [`data/deep_analysis/police_uk_context.json`](../data/deep_analysis/police_uk_context.json) | **36-month official Police.uk API series (`2023-11` to `2026-10`)** across all 21 Dorset Police neighbourhoods (6,753 Dorset burglaries; 1,402 Poole; 4,411 BCP; 253 North Dorset Rural; 16 Stalbridge 1-mile radius), calendar-matched like-for-like June–October totals (`2024`/`2025`/`2026`), 36-month outcomes, ONS Year-to-June-2026 PFA context, and verified **Wiltshire Police FOI 2025/796** watch-theft tables. |

### Headline Analytical Takeaways

1. **Documented Pre-December 2026 Custodial Sentences Across Frozen Watch/Medal Series (Subject to Police PNC Verification):** Live public court-record audits document substantial custodial sentences imposed prior to December 2026 across **all four** of the most prominent 2025–2026 regional watch/medal burglary series in the frozen corpus (`HAM-01`: 4y 2m, Aug 2026; `DEV-H08`/`DEV-H09` [Group `PY` confirmed linked]: 7y 6m, May 2026; `DOR-01/03/04` [Group `PL`]: 5y 6m, Nov 2026; `DEV-01`/`HAM-04` [Group `TS`]: 49y combined across 6 co-defendants, Jul 2026). **Critical Evidential Caveat:** Public sentencing press releases document the court outcome and sentence term imposed only; they do **not** establish an individual's exact whereabouts or custodial status on 22–23 December 2026 (appeals, remand credit, early release, licence conditions, or uncharged associates remain strictly for Dorset Police PNC verification).
2. **Open Public Appeals in Dorset & Bordering Counties (No Public Arrest Update as of 24 Dec 2026):** Four local/regional clusters remain open in public police appeals:
   - **Stalbridge, Dorset (`DOR-H18`, `EXP-DOR-04`, `DOR-08`, `DOR-14`; `47.85 km` road / `51.6 min` from Poole):** Four residential burglaries in 11 months (Dec 2025 harp-shaped gold medals + 4 watches incl. Omega; Mar–Apr 2026 jewellery/cash; Aug 2026 safe + jewellery; Nov 3 2026 evening window-damage safe + jewellery + suspicious van enquiry 18:00–20:30).
   - **West Moors, Dorset (`DOR-10..13`, 30 Sep – 11 Oct 2026; `18.11 km` road / `21.6 min` from Poole on A31):** Four absent-occupant residential burglaries (safe, watches, jewellery, cash, ~£10,000 graded Pokémon cards).
   - **North Hampshire M3 Dusk Series (`EXP-HAM-02` & `EXP-HAM-03`, 18 & 30 Nov 2026; `102.49–124.17 km` road from Poole):** Five early-evening (16:00–21:00) residential gold/jewellery/cash burglaries spanning Aldershot, Basingstoke, Hook, and Farnborough under active Hampshire Police Dec 2026 appeal.
   - **Callington & St Ann's Chapel, East Cornwall (`EXP-COR-01`, Sep 2026, ref `50260251873`; `215.14 km` road from Poole):** Six unoccupied-home burglaries involving war medals, cash, jewellery, and significant damage.
3. **Calendar-Matched Poole Volume Trajectory (`2024` → `2025` → `2026`):** Official Police.uk monthly burglary counts (`2023-11` to `2026-10`; 1,402 Poole burglaries) show exact calendar-matched **June–October** Poole totals of **249** (2024) → **151** (2025) → **209** (2026) — a **`+38.4%` year-on-year partial recovery** relative to the low 2025 baseline, while still **`−16.1%` below June–October 2024** (aligned with Dorset's multi-year downward trend). Across 36 months, **70.8%** of Poole burglaries and **79.8%** of North Dorset Rural burglaries closed with *"Investigation complete; no suspect identified"*.
4. **Angle Grinders in Residential Luxury-Watch Burglaries Are Documented in UK Court Records:** While angle grinders in the frozen 5-county baseline mostly involved commercial/garage targets (and Christchurch Santander `EXP-DOR-02`, Feb 2024), a 2025 Guildford Crown Court conviction of a four-defendant travelling burglary crew (`EXP-SUR-01` / `OCG-01`, 11+ Surrey/West London raids in Nov–Dec 2024) documents that organised residential crews targeting affluent commuter-belt homes in Nov–Dec can bring cordless angle grinders to residential scenes (DNA on a broken angle-grinder blade at Esher broke the case).
5. **High-Value Watch Theft Volume & FOI Scope (`Wiltshire Police FOI 2025/796`):** Direct extraction of **Wiltshire Police FOI 2025/796** (`Jan 2022–Jul 2025`, watches ≥ £3,000 across top-10 luxury brands) records **20 distinct occurrences** (Rolex 14, Cartier 5, Breitling 3, **Omega 2**; some occurrences involved multiple watches) and **3 recoveries** (2 returned to owners) across mixed offence classifications (only **3** residential burglaries; **8** non-forced thefts in a dwelling; **6** other/NCE thefts; **1** robbery; **1** theft from person; **1** Action Fraud), with open/civil unknown outcomes. It demonstrates low recorded volume of confirmed ≥ £3,000 Omega thefts in a neighbouring rural force, **not** an organised-burglary watch recovery rate.

---

## 2. Audit of High-Priority Open Frozen Records, Exclusions & Coding Nuances

Full machine-readable citations reside in [`data/deep_analysis/corpus_expansion_public.json`](../data/deep_analysis/corpus_expansion_public.json) and **Annex A**:

| Frozen ID(s) | Locality & Dates | Frozen Status | Live Audit Finding (24 Dec 2026) | Documented Sentencing Status (PNC Required for Dec 2026 Whereabouts) |
|---|---|---|---|---|
| `HAM-01` | Southampton & Exeter, Jan–Jun 2026 | Series, `Index only`, no MO/outcome detail | **Court Report Verified:** Southampton Crown Court (Aug 2026) imposed **4y 2m** imprisonment on one adult defendant (4 dwelling burglaries + 2 burglaries & 2 fraud offences TIC). Smashed windows while residents away; stole military medals, watches, >£24k at one address. | `documented_pre_dec2026_custodial_sentence` (4y 2m, Aug 2026; Annex A) |
| `DEV-H08` / `DEV-H09` (`PY`) | Plymouth, Nov 2025 | `Possible overlap` (unproven link) | **Confirmed Linked Series & Court Report Verified:** Official Devon & Cornwall Police release (`19c531e7`) explicitly links `DEV-H08` (4 Nov 2025 Elburton/Plymstock: naval long service medal + gold Omega) to the 8-burglary (+7 TIC) series (`DEV-H09`). Plymouth Crown Court (14 May 2026) imposed **7y 6m**. Daytime forced entry; white van on CCTV; bleach sprayed to hinder forensics. | `documented_pre_dec2026_custodial_sentence` (7y 6m, May 2026; Annex A) |
| `DOR-01` / `03` / `04` (`PL`) | Poole, Jan–Apr 2026 | Court outcome (summary only) | **Court Report Verified:** Bournemouth Crown Court (12 Nov 2026) imposed **5y 6m** on one adult defendant (arrested 16 Apr 2026) convicted of all three Poole burglaries (jewellery + watch). | `documented_pre_dec2026_custodial_sentence` (5y 6m, Nov 2026; Annex A) |
| `DEV-01` / `HAM-04` (`TS`) | Southampton & Torquay, Jan 2026 | Police link; sentenced Jul 2026 | **Court Report Verified:** Exeter Crown Court (14 Jul 2026) imposed **49 years combined** across six Swindon co-defendants (up to 11y 10m) for Instagram-targeted watch burglary & kidnap conspiracy. | `documented_pre_dec2026_custodial_sentence` (49y combined across 6, Jul 2026; Annex A) |
| `DOR-H18` | Stalbridge, 11–14 Dec 2025 (`55250184158`) | Open police appeal | **Open Appeal:** Confirmed non-military medals (3 solid gold harp-shaped medals) + 4 watches (Omega, Seiko, gold-plated pocket watch, vintage gold-rim) + lion-crested silverware + jewellery. | Open public appeal (no public arrest/charge update) |
| `DOR-08` / `DOR-14` (`ST`) | Stalbridge, Aug & Nov 2026 (`55260133445`, `55260172857`) | Similarity only; open | **Open Appeals:** Both fronted by the same North Dorset officer, though police did not publicly assert an established link. `DOR-14` (3 Nov evening) specifies window damage + safe + jewellery + suspicious van enquiry 18:00–20:30 (post-dusk). Alongside `EXP-DOR-04` (Mar–Apr 2026), Stalbridge had 4 residential jewellery burglaries in 11 months. | Open public appeals (no public arrest/charge update) |
| `DOR-10..13` (`WM`) | West Moors, 30 Sep – 11 Oct 2026 (`55260160703`) | Open CID linkage enquiry | **Open Appeal:** Confirmed all four homes targeted while occupants were away (`18.11 km` road from Poole on A31); `DOR-10` lost safe + ~£10,000 graded Japanese 20th-anniversary Charizard Pokémon cards; `DOR-11` lost watches, jewellery, cash. | Open public appeal (no public arrest/charge update) |
| `WIL-H02` | Chippenham, 25 May 2022 | Individual (>£100k safe + watches) | **Partial Court Outcome (May 2023):** Wiltshire Fortitude Team secured Swindon Crown Court sentences of 6y and 3y for smashing rear patio doors and taking safe + >£100k sentimental watches/jewellery (unrecovered; 3rd suspect wanted at sentencing). | Partial May 2023 sentences (3y term ordinarily eligible for release pre-2026; zero Dorset link; Annex A) |
| **Excl. 1** | Kingsclere, Oct 2026 | Excluded (stolen tool) | **Exclusion Confirmed:** Angle grinders were stolen tools (parallel to Canford Cliffs `EXP-DOR-03` & Branksome West Aug 2026 renovation tool thefts). | Open (context only) |
| **Excl. 2** | Bournemouth, Jul 2026 | Excluded (street robbery) | **Exclusion Confirmed:** Watch taken in street robbery, not burglary. | N/A |
| **Excl. 3** | Callington & St Ann's Chapel, Sep 2026 | Excluded (Cornwall) | **Official Appeal Verified (`50260251873`):** 6 residential burglaries from 19 Sep 2026 (4 Callington, 2 St Ann's Chapel) targeting unoccupied homes with significant damage; war medals, cash, jewellery stolen. Promoted to `EXP-COR-01` (bordering-county tier). | Open public appeal (no public arrest/charge update) |
| **Excl. 4** | Chandler's Ford, 2022 appeal | Excluded (date/weekday conflict) | **Date Resolved (`44220397097`):** Hampshire crime ref prefix `4422` establishes **year = 2022** ("Thursday 30 September" was a 1-day weekday typo for 29/30 Sep 2022). Rare 1860 Taku Forts military medal + gold Favre-Leuba watch stolen 20:00–20:30. Promoted to `EXP-HAM-01` (five-county recovered exclusion). | Open historical appeal |

### Baseline Coding Audit Note ([`scripts/baseline/prepare.py`](../scripts/baseline/prepare.py), lines 73–75)
Read-only code review of the frozen baseline script identified a shared negative lookahead regex applied across multiple extracted traits while preserving the frozen baseline untouched:
- **`DOR-07` (Poole · Penn Hill, garage burglary):** Reported `"Garage entry forced."` was inadvertently suppressed because `detail` contained `"No report of a safe or jewellery"`.
- **`HAM-H30` (Southampton):** Mention of a `"jewellery box"` alone does **not** establish confirmed jewellery theft; excluding `\bjewellery box\b` for `HAM-H30` is appropriate and must remain distinct from confirmed jewellery omissions (`DEV-05`, `DOR-H01`).

---

## 3. Exact Geocoding & Arterial Road Corridor Analysis

Audit of [`observations.json`](../data/baseline/observations.json) against [`towns.txt`](../data/baseline/towns.txt) identified **77** unique `(county, town)` labels across the 115 frozen records, of which **6** were absent as exact keys from `towns.txt` (`Poole area`, `Poole · Canford Heath East`, `Poole · Penn Hill`, and multi-place Series `DEV-03`, `HAM-01`, `SOM-01`).

- **10 km Grid Quantization Offset:** Across the 71 `towns.txt` localities, the frozen 10 km integer grid averages **3.73 km** offset from verified town-centre WGS84 coordinates (max **6.90 km** at `Boscombe (near Amesbury)`, followed by `Clevedon` 5.96 km, `Purton` 5.95 km, `Paignton area` 5.89 km, and `Horton Heath` 5.74 km). Note: town-centre proxies cannot locate exact incidents.
- **Exact OSRM Road Distances from Poole Town Centre (`50.71667, -1.98333`):**
  1. **Eastbound A31 → M27 → M3 / A3:** Wimborne (**11.83 km / 17.6 min**), Ferndown (**15.72 km / 20.1 min**), West Moors (**18.11 km / 21.6 min**), Christchurch (**18.05 km / 26.7 min**), Southampton (**59.82 km / 54.0 min**), Chandler's Ford (**61.48 km / 52.4 min**), Basingstoke (**102.49 km / 78.9 min**), Aldershot (**124.17 km / 98.7 min**), Esher, Surrey (**162.15 km / 119.9 min**).
  2. **Northbound A350 → A357 / A303 → M4:** Stalbridge (**47.85 km road / 51.6 min**; `38.71 km` geodesic), Sherborne (**62.97 km / 57.1 min**), Westbury (**73.86 km / 72.7 min**), Chippenham (**99.85 km / 98.7 min**).
  3. **Northeastbound A338 / A354 → A303 → A419 / M4:** Salisbury (**53.43 km / 55.0 min**), Swindon (**152.83 km / 119.2 min**), Broadwell, Oxfordshire (**177.95 km / 138.7 min**).
  4. **Westbound A35 → A30 / M5 / A38:** Bridport (**64.04 km / 55.8 min**), Exeter (**127.05 km / 111.8 min**), Plymouth (**195.45 km / 157.9 min**), Callington, Cornwall (**215.14 km / 170.4 min**).

---

## 4. Official Open-Data Volume, Seasonality & FOI Context

Every geolocated Dorset burglary published in the UK Police.uk API (`2023-11` through `2026-10`; ~2-month publication lag) was assigned via exact full-resolution ray-casting point-in-polygon across all 21 official Dorset Police neighbourhoods ([`data/deep_analysis/police_uk_context.json`](../data/deep_analysis/police_uk_context.json)):

- **Validation:** Stalbridge 1-mile radius (`50.9594, -2.3784`) yields **3** (Sep 2024–Aug 2025) vs **6** (Sep 2025–Aug 2026), an exact 100% match to `stalbridge/analysis.py`. Poole (`55.CP3001` + `55.CR3001`) yields **472 vs 404 (−14.4%)**, closely tracking `stalbridge/poole.py` (463 vs 383, −17.3%). Force-wide Jul 2025–Jun 2026 geolocated total is **2,041** vs **2,333** in ONS/`forces.json` (−12.5% non-geocoded/revision delta).

| Geography | 36-Mo Total | Monthly Mean (SD) | Dispersion (Var/Mean) | Like-for-Like Jun–Oct (`2024 → 2025 → 2026`) | Jun–Oct `2026` vs `2025` / vs `2024` | Descriptive Dec/Rest Ratio (3 Decs only)* | 36-Mo "No Suspect Identified" % | 36-Mo Charge / Court / Positive % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Dorset Police (All 21 hoods)** | 6,753 | 187.6 (28.2) | **4.236** | 1,092 → 903 → 862 | −4.5% / −21.1% | 1.057 | **69.1%** | **8.3%** |
| **BCP Unitary Authority (9 hoods)** | 4,411 | 122.5 (23.3) | **4.427** | 750 → 532 → 597 | +12.2% / −20.4% | 0.951 | 68.5% | 8.9% |
| **Poole (South + North)** | 1,402 | 38.9 (8.1) | **1.665** | **249 → 151 → 209** | **+38.4% / −16.1%** | 0.937 | **70.8%** | **8.0%** |
| — *Poole South (`55.CP3001`)* | 813 | 22.6 (6.3) | 1.744 | 150 → 85 → 128 | +50.6% / −14.7% | 0.908 | — | — |
| — *Poole North (`55.CR3001`)* | 589 | 16.4 (3.6) | 0.806 | 99 → 66 → 81 | +22.7% / −18.2% | 0.977 | — | — |
| **Dorset Council (12 hoods)** | 2,342 | 65.1 (14.4) | 3.175 | 342 → 371 → 265 | −28.6% / −22.5% | 1.258 | — | — |
| **East Dorset (Wimborne/Ferndown/West Moors)** | 573 | 15.9 (5.5) | 1.922 | 76 → 103 → 74 | −28.2% / −2.6% | 1.006 | — | — |
| **North Dorset Rural (`55.DU3001`)** | 253 | 7.0 (3.4) | 1.687 | 28 → 40 → 33 | −17.5% / +17.9% | 1.424* | **79.8%** | **3.6%** |
| **Stalbridge (1-mile radius)** | 16 | 0.44 (0.65) | 0.957 | 2 → 2 → 4 | Small counts | 0.733 | — | — |

*\*Seasonality Fragility Caveat:* Only **three Decembers** (`2023-12`, `2024-12`, `2025-12`) exist in the 36-month series. NB2 sensitivity checks ([`SPATIOTEMPORAL_FORENSICS.md`](SPATIOTEMPORAL_FORENSICS.md)) confirm that the Poole vs. North Dorset December interaction loses statistical significance under area-specific seasonal cycles (`p = 0.1165`) and every leave-one-December-out check (`p = 0.065–0.127`). **Do not treat North Dorset Rural's descriptive December ratio as an established regional December spike.**

- **Wiltshire Police FOI 2025/796 (20 Aug 2025; watches ≥ £3,000, Jan 2022–Jul 2025):** Records **20 distinct occurrences** (Rolex 14, Cartier 5, Breitling 3, **Omega 2**) and **3 recoveries** (2 returned) across heterogeneous offence types (**3** residential burglaries, **8** non-forced thefts in a dwelling, **6** other/NCE thefts, **1** robbery, **1** theft from person, **1** Action Fraud) with multiple watches per incident and open/civil unknown outcomes. It documents low confirmed ≥ £3,000 Omega volume in a neighbouring force, **not** an organised-burglary watch recovery rate.

---

## 5. Regional Corpus Expansion & Bordering-County Analogues

Twenty verified public records are catalogued in [`corpus_expansion_public.json`](../data/deep_analysis/corpus_expansion_public.json) across three strictly quarantined tiers:

- **Tier 1A — Five-County Missing or Recovered Core-Trait Records (4 records):** `EXP-HAM-01` (Chandler's Ford, 29/30 Sep 2022, ref `44220397097`: 1860 Taku Forts medal + gold Favre-Leuba watch, Primary-eligible); `EXP-DOR-02` (Christchurch Santander, 26 Feb 2024, ref `55240029069`: angle grinders + crowbars commercial break-in, Primary-eligible); `EXP-DOR-01` (Ferndown, 23–30 Jun 2026, ref `55260124766`: WWI medals "E J Mayne" + coins/stamps stolen from loft while another man present, Broad-only); `EXP-WIL-01` (Westbury & South West, Jan–Apr 2023, sentenced Feb 2026: WWI medals + pocket watch recovered in stolen campervan, Series context).
- **Tier 1B — Late-2025 & 2026 Five-County Context (12 records):** Dorset/Poole context (`EXP-DOR-03..10`, incl. Canford Cliffs 1 Sep 2026 disc-cutter/angle-grinder renovation theft `55260136718`, Stalbridge Mar–Apr 2026 jewellery/cash `EXP-DOR-04`, Canford Cliffs/Sandbanks unoccupied-home break-ins, Bridport A35 car-key Audi S3 `55260186789`, Wimborne RBL 12 Dec & Sherborne Co-op 18 Dec commercial raids), Hampshire M3 dusk series (`EXP-HAM-02` & `EXP-HAM-03`: 5 early-evening 16:00–21:00 residential gold/jewellery burglaries on 18 & 30 Nov 2026 across Aldershot, Basingstoke, Hook, Farnborough), Horndean (`EXP-HAM-04`), and Somerset/Devon cross-force dwelling conspiracy (`EXP-SOM-01`, sub judice).
- **Tier 2 — Bordering-County Corridor Expansions (4 records):**
  1. **`EXP-OXF-01` (Broadwell, Oxfordshire, 11 Nov 2025, 11:30–16:00; `177.95 km` road):** Closest bordering-county descriptive analogue to `DOR-15` — Remembrance Day rear-window smash while veteran was away, stealing WWI family medals **plus modern Afghanistan, Iraq with Bar, GSM Northern Ireland, Kosovo, ACSM, Jubilee, and LSGC medals**.
  2. **`EXP-SUR-01` (Esher & Epsom, Surrey & West London, 3 Nov – 11 Dec 2024; `162.15 km` road):** 11+ targeted affluent-home Nov–Dec burglaries taking >£80k watches/jewellery/designer goods; broken **angle-grinder blade** yielded DNA at Esher.
  3. **`EXP-COR-01` (Callington & St Ann's Chapel, East Cornwall, 19–25 Sep 2026, ref `50260251873`; `215.14 km` road):** Six unoccupied-home burglaries with significant damage taking cash, jewellery, and war medals (open appeal).
  4. **`EXP-WSX-01` (East Grinstead, West Sussex, 24 Apr 2025, ~02:00; `200.23 km` road):** Five-offender aggravated burglary stealing tens of thousands in watches, jewellery, coins, and WWI medals.

---

## 6. Verified UK Travelling-Burglary OCG Court-Record MO Patterns (2023–2026)

Synthesis of the 10 verified public court convictions (`OCG-01`–`OCG-10`) in [`corpus_expansion_public.json`](../data/deep_analysis/corpus_expansion_public.json):

1. **Corridor Mobility (50–250 km):** Convicted crews operate far outside home force boundaries along motorway/trunk corridors (A31–M27–M3–A303–A350–M4–M5).
2. **Darkness, Dusk & Calendar-Absence Targeting:** High-value crews exploit predictable occupancy gaps (Nov–Dec early post-dusk darkness `16:00–21:00`, holiday travel, or calendar events such as Remembrance Day). Note: `DOR-15`'s 18 h 15 m overnight window starting near sunset is purely descriptive and cannot establish exact entry time or intent.
3. **Digital Reconnaissance:** `OCG-01` (pre-pinned target maps on dropped phone) and `OCG-02` (Instagram watch targeting) document open-source target selection.
4. **Entry Tools & Cordless Angle Grinders:** Smashed rear windows/patio doors dominate residential entries, while `OCG-01` documents travelling residential watch crews carrying cordless angle grinders to affluent homes.
5. **Vehicle Logistics & Investigative Breakthroughs:** Stolen, hired, or cloned-plate cars/vans (`OCG-01`, `OCG-05`, `OCG-10`, `DEV-H08`, `DOR-14` van enquiry) and occasional anti-forensics (`OCG-04` bleach) recur; ANPR corridor hits, neighbouring CCTV/dashcam of staging vehicles, dropped electronics, and tool-blade trace DNA repeatedly broke cross-border cases.
6. **Watch vs. Named Military Medal Disposal Divergence:** Luxury watches and solid gold move quickly toward London/regional handlers or air export (`OCG-01`, `OCG-09`), whereas Carns' stolen 11-medal rack includes the **only publicly gazetted King Charles III (`CIIIR`, Tudor Crown) DSO in the reign to date** (Forces News; split `20 24` date; public Gazette caveat applies) and standard-specification silver-gilt/sterling/nickel-silver/steel construction (0 g solid gold by standard spec; no physical assays of Carns' specimens exist; Crimestoppers offers up to £50,000 subject to conditions).

---

## Annex A: Anonymized Official Public Court Conviction Citations

*All individual defendant names are intentionally omitted from this open-release annex; refer to the linked primary official police or public court press reports for full court records. Public sentencing reports document court outcomes imposed only and do **not** verify any individual's custodial status or whereabouts on 22–23 December 2026.*

| Ref ID | Court & Reported Date | Convicted Defendants & Sentence Imposed | Official / Primary Source URL |
|---|---|---|---|
| `HAM-01` / `OCG-03` | Southampton Crown Court, 21 Aug 2026 | 1 adult defendant — 4 years 2 months (4 dwelling burglaries + 2 burglaries & 2 fraud TIC) | [Daily Echo (21 Aug 2026)](https://www.dailyecho.co.uk/news/26484845.harry-potter-thief-jailed-years-stealing-dobby-statue/) |
| `DEV-H08` / `DEV-H09` (`PY`) / `OCG-04` | Plymouth Crown Court, 14 May 2026 | 1 adult defendant — 7 years 6 months (8 burglaries + 7 TIC) | [Devon & Cornwall Police](https://news.devon-cornwall.police.uk/news-article/19c531e7-864f-f111-9d96-6045bdd24049) |
| `DOR-01/03/04` (`PL`) | Bournemouth Crown Court, 12 Nov 2026 | 1 adult defendant — 5 years 6 months (3 Poole residential burglaries) | [Dorset Gazette (13 Nov 2026)](https://dorsetgazette.co.uk/story/383/burglar-jailed-following-investigation-by-forces-neighbourhood-crime-team) |
| `DEV-01` / `HAM-04` (`TS`) / `OCG-02` | Exeter Crown Court, 14 Jul 2026 | 6 Swindon co-defendants — 49 years combined (individual terms up to 11y 10m) | [Devon & Cornwall Police](https://news.devon-cornwall.police.uk/news-article/65ffe397-3980-f111-9d99-6045bdd24049) |
| `WIL-H02` | Swindon Crown Court, May 2023 | 2 defendants — 6 years and 3 years (3rd suspect wanted at sentencing) | [Wiltshire Police](https://www.wiltshire.police.uk/news/wiltshire/news/2023/may-2023/two-men-jailed-and-a-third-wanted-following-chippenham-burglary/) |
| `EXP-WIL-01` | Swindon Crown Court, 12 Feb 2026 | 1 adult defendant — 4 years 2 months (burglary/theft + 4 handling stolen goods) | [White Horse News (25 Feb 2026)](https://whitehorsenews.co.uk/man-jailed-over-westbury-burglaries/) |
| `EXP-SUR-01` / `OCG-01` | Guildford Crown Court, Sep 2025 | 4 co-defendants — 17 years 6 months combined (6y 9m, 5y 3m, 2y 9m, 2y 9m) | [The Independent (22 Sep 2025)](https://www.independent.co.uk/news/uk/crime/surrey-burglary-tourists-london-chile-b2831383.html) |
| `OCG-05` | Winchester Crown Court, Nov 2025 | 6 co-defendants — 28 years combined (25-county £600k smash-and-grab conspiracy) | [Hampshire Constabulary](https://www.hampshire.police.uk/news/hampshire/news/news/2025/november/wild-and-feral-gang-jailed-for-600k-burglary-conspiracy-spanning-25-counties-in-england-and-wales/) |
| `OCG-06` | Southampton Crown Court, Oct 2025 | 12 OCG defendants (key principals 51–64 months; £2m tri-county vehicle OCG) | [Hampshire Constabulary](https://www.hampshire.police.uk/news/hampshire/news/news/2025/october-2025/organised-crime-gang-sentenced-for-stealing-more-than-2million-worth-of-vehicles/) |
| `OCG-07` | Southampton Crown Court, Nov 2026 | 3 defendants — 9 years, 8 years, and 1 suspended sentence (New Forest / Dorset border) | [Neighbourhood Alert](https://www.neighbourhoodalert.co.uk/Alerts/A/530310/Two-men-jailed-for-theft-and-burglary-series-in-the-New-Forest-and-beyond) |
| `OCG-08` | Newport Crown Court, Apr 2024 | 5 co-defendants — 45 years combined (South Wales → Taunton aggravated burglary) | [South Wales Police](https://www.south-wales.police.uk/news/south-wales/news/2024/april/criminal-gang-locked-up-for-a-total-of-45-years/) |
| `OCG-09` | Snaresbrook Crown Court, 11 Jul 2025 | 4 co-defendants — 18 years 6 months combined (£1m London/Home Counties gold OCG) | [Metropolitan Police](https://news.met.police.uk/news/successful-operation-disrupts-organised-crime-network-as-four-sentenced-to-17-years-499368) |
| `OCG-10` | Southampton Crown Court, Jun/Aug 2023 | 6 co-defendants — custodial terms up to 4.5 years each (6-county £418k convoy OCG) | [Hampshire Constabulary](https://www.hampshire.police.uk/news/hampshire/news/news/2023/june/gang-convicted-of-burglary-conspiracy-worth-418000-across-hampshire-and-five-other-counties/) |
