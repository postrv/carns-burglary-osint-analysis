# Recovery Typology, Aggregate Marketplace Audit Methodology & Public Monitoring Specification

**Reference Case:** Dorset Police `DOR-20261223-0165` (`DOR-15`, Poole area burglary, 22–23 December 2026)  
**Machine-Readable Public Search Spec:** [`monitoring/public_search_spec.json`](../monitoring/public_search_spec.json)  
**Artifact Reference:** [`ARTIFACT_IDENTIFICATION_GUIDE.md`](ARTIFACT_IDENTIFICATION_GUIDE.md)

> **Public-Release Privacy & Methodological Notice:** All individual third-party marketplace listing IDs, item URLs, seller handles, personal service numbers, and private Worker configurations are **intentionally withheld** from this open repository (see [`PRIVACY_AND_ETHICS.md`](PRIVACY_AND_ETHICS.md)). Historical press-reported medal recoveries suffer from survivorship bias and include only **`n = 10` timed recoveries** (several estimated); accordingly, this document presents **qualitative operational disposal scenarios** and **engineering specifications** rather than invented disposal probabilities or hand-coded search-budget percentages.

---

## 1. Two-Asset Disposal Bifurcation

The stolen property splits into **two operationally distinct criminal-disposal regimes**:

| Property Class | Physical & Forensic Profile | Scrap / Intrinsic Value Context | Secondary-Market Liquidity & Friction | Primary Lawful Recovery Channels |
|---|---|---|---|---|
| **Asset Class A: 11 Full-Size Military Medals** (`CIIIR` DSO `20 24`, 2022 Military OBE, 2011 MC, GSM 1962 w/ inverted NI + Air Ops Iraq clasps, OSM Afghanistan + MiD oak leaf, GSM 2008 Global Operations, 3 Royal Jubilee/Coronation medals, ACSM 2011, Naval LS&GC) | **Standard-specification estimates only** (no physical weights or assays of Carns' specific specimens exist): 0 g solid gold; 8 silver/silver-gilt medals ≈ ~221–252 g fine Ag (~£159–£217 illustrative dealer scrap) vs. Crimestoppers reward of **up to £50,000 subject to conditions** (not guaranteed; not a behavioral predictor). 7 awards carry naming/distinctive combinations; 4 (OBE + 3 Royal medals) are officially unnamed. | Low intrinsic metal value relative to legitimate collector value or conditional reward ceiling (though panic destruction or uninformed scrap handling cannot be excluded). | **High trade friction:** UK specialist medal dealers and auction houses (Noonans, Spink, Morton & Eden, BNTA, OMRS) are tightly networked and alert. Unnamed pieces and empty presentation boxes carry higher split-sale risk than named gallantry awards. | Local discard awareness (hedgerows, verges, waterways, bins); Crimestoppers anonymous tips / drop-off; linked police search warrants; permanent trade registries & multi-year auction/marketplace monitoring. |
| **Asset Class B: 2 Engraved SBS Watches** (Omega Seamaster 300M GMT `Ref. 2539.80.00` [2535.80 architecture] & Bremont bespoke 2-o'clock-crown S500-case SBS GMT w/ green arrow hand, `BY STRENGTH AND GUILE` rotor, and 5 Operation Frankton canoe names) | Both stainless steel. Omega shares commercial `2535.80.00` case/dial (making a caseback swap technically feasible, while an 8-digit lug & Calibre `2628` movement serial persists); Bremont is bespoke across dial, rotor, and caseback rim. Carns' individual edition/serial numbers remain unverified publicly. | Negligible metal scrap value. | **Substantial illicit liquidity** via watch receivers, off-platform cash sales, or overseas grey markets (Dubai, Hong Kong, Antwerp, Turkey, Eastern Europe), particularly if an Omega caseback is swapped. | **The Watch Register**, **Enquirus**, **Omega / Swatch Group UK** (Southampton `SO15 0JA` servicing hub), **Bremont Military Division**, dealer alerts (Burlington Arcade, Hatton Garden, regional pawnbrokers), and ongoing Chrono24 / WatchCharts / WatchRecon / eBay monitoring. |

---

## 2. Empirical Historical Precedents (28 Documented Cases, 2005–2026)

### 2.1 Stolen UK & Commonwealth Military Medals (21 Cases)
Across **21 documented cases** partitioned into Core 2005–2025 thefts/burglaries (**Cohort A**, `n = 17`), multi-decade cold-case resurfacing exemplars (**Cohort B**, `n = 3`), and a non-burglary Crimestoppers reward loss control (**Cohort C**, `n = 1`):

- **Small-Sample & Survivorship Boundaries:** Cohort A records 9 full recoveries, 3 partial recoveries, and 5 unrecovered thefts in public press archives. Because routine unrecovered burglaries rarely generate follow-up national coverage, **press counts cannot establish a true baseline recovery probability**.
- **Timing Distribution (`n = 10` timed recoveries only — No Fitted Mode):** The 10 timed recoveries in Cohort A span `[2.0, 2.5, 6*, 9*, 18*, 18*, 32, 59, 60, 60]` months (`*` = mid-range estimate from court reporting; **median = 18.0 months**):
  - *Short-horizon illustrative precedents:* National Army Museum Waiouru NZ$300k Lord Ashcroft reward (2007, 96 medals incl. 9 VCs — returned via defence solicitor intermediary in **~65–77 days**); Chelmsford City Museum (2024, 2 VCs — returned anonymously in **~60 days**).
  - *Long-tail & cold-case precedents:* Col. Alex Johnson MBE + 12 WWII medals (Gateshead 2012 — found dumped in a hedge behind Tesco after **32 months**); Bath family war medals (2015 — traced via auction records after **59 months**); Hertfordshire D-Day DSM (2009 — surfaced via second-hand shop → collector → eBay after **60 months**); Plymouth veteran service medals (2019 — found dumped in pillowcase near former railway depot after **60 months**); plus multi-decade auction/online recoveries after **10, 39, and 56 years** (Naik Kirpa Ram GC at London auction; Keith Eamer Falklands medals online; Accrington WWII medals at London auction).
  - *Statistical discipline:* Ten heterogeneous observations (several estimated) **cannot establish a statistically fitted "bimodal peak"**. The robust operational takeaway is qualitative: recovery can occur either rapidly under acute publicity/reward pressure **or** years later via delayed resurfacing, so registries and monitoring must cover both immediate and multi-year horizons.
- **Observed Recovery Channels (15 Recovered / Partially Recovered Medal Cases):** Online marketplaces/eBay (3), local physical discard (3 — hedge, River Loddon cash box, railway depot), specialist auction houses (3), antiques/medal dealers (2 — incl. Cricklade Wiltshire dealer handling stolen Elgar awards), anonymous/solicitor intermediary (2), and police seizure/search (2).

### 2.2 High-Profile UK Luxury-Watch OCG Burglaries (7 Cases, 2017–2026) & Registry Telemetry
- **High-Profile OCG Watch Burglaries (`W01–W07`):** Across seven major UK luxury-watch burglary/robbery OCG cases (2017–2024: John Terry, Tamara Ecclestone/Frank Lampard, Ashley Cole, Mark Cavendish, London "Rolex Rippers"/Amir Khan, Raheem Sterling/Jack Grealish, Alexander Isak/247 Kettles), physical watch recovery remained very rare even following multi-year prison convictions — demonstrating rapid watch fencing and cross-border dispersion.
- **The Watch Register (2025/2026 Global Telemetry):** >114,000 lost/stolen watches registered (>£1.7bn); **1,375 watches located in 2025** (+21% YoY). *Conditional on a watch being located via serial lookup:* **35%** are located within **0–6 months**, **50%** within **0–12 months**, and **50% after 12 months**.
- **Wiltshire Police FOI 2025/796 (Strict Qualification):** Official [FOI 2025/796](https://www.wiltshire.police.uk/SysSiteAssets/foi-media/wiltshire/2025/08-august-2025/foi-2025-796_high-value-watch-theft---refined.pdf) (Jan 2022–Jul 2025, luxury watches ≥ £3,000) reports **20 distinct occurrences** (only 3 residential burglaries) and **3 recoveries** across mixed offence types, multiple watches per incident, and unknown open/civil outcomes — providing **no statistically valid organised-burglary watch recovery rate**.

---

## 3. Qualitative Post-Theft Disposal Scenarios & Operational Horizons

Rather than assigning unsupported subjective probabilities or invented effort percentages, lawful search activities address **five qualitative scenarios**:

1. **Local Discard / Stash Due to Acute Publicity ("Heat"):** Offenders alarmed by rapid national coverage discard boxes/medals in hedgerows, ditches, verges, bins, or waterways along Poole / BCP / A31–A35–A338–A350 escape corridors (*Action:* local community, groundsmen, litter-picker, and metal-detecting awareness preserving forensic traces -> Dorset Police `101` ref `DOR-20261223-0165`).
2. **Anonymous / Intermediary Return or Linked Police Seizure:** Associate or handler uses **Crimestoppers `0800 555 111`** (up to £50,000 conditional reward) or anonymous drop-off, or police recover items during linked warrants.
3. **Long-Term Cold Hold (Months to Years):** Items hidden until publicity subsides before entering estate sales, regional antiques shops, auctions, or online marketplaces (*Action:* permanent, non-expiring stolen-property registry entries + low-overhead multi-year monitoring).
4. **Domestic Split-Piece Fencing:** Higher risk on the **4 unnamed medals** (OBE + 3 Royal commemoratives), empty presentation boxes (`Worcestershire Medal Service` DSO case, red Coronation box, black GSM box), and bare-text watch listings (*Action:* continuous 3-hour monitoring of eBay UK [Browse API], Gumtree, Vinted, auction aggregators, and regional pawnbroker/dealer circulars).
5. **Overseas Watch Export / Caseback Swap (plus Residual Panic Destruction Risk):** Omega `2539.80.00` swapped onto a commercial `2535.80.00` back or exported to international grey markets (*Action:* immediate serial registration at The Watch Register, Enquirus, Omega / Swatch Group UK [Southampton `SO15 0JA`], and Bremont Military Division).

**Qualitative Time Horizons:**
- **Immediate (Days 1–14):** Complete all 12 trade-registry/manufacturer alerts; maintain local Dorset corridor discard awareness; retain continuous 3-hourly marketplace monitoring with eBay UK priority.
- **Medium-Term (Weeks 2–12):** Sustain Crimestoppers anonymous-channel visibility; monitor Spring 2027 regional/London auction catalogues (Noonans, Spink, Morton & Eden, The-Saleroom) and South Coast / Wiltshire / Hampshire trade channels.
- **Long-Tail (Months 3–60+):** Keep all watch and medal registry entries permanently active alongside continuous automated keyword and change-tracking surveillance.

---

## 4. Aggregate 24 December 2026 Public Marketplace Sweep Summary

On `2026-12-24` (`16:09Z–16:26Z`), a lawful public OSINT sweep audited **83 distinct platform endpoints** across UK marketplaces, watch aggregators/dealers, auction houses, and militaria venues (`51` numeric endpoint queries returning **`644` gross search results** — *note: gross returned results across overlapping queries, NOT deduplicated distinct listings*; `92` individual item records preserved internally; `HTTP 200` verifies text/snippet accessibility only, not photograph review):

- **Outcome:** **0 plausible matches** warranting police referral (`0` escalations). Official status checks (`news.dorset.police.uk`, `find-carns-medals.pages.dev`, UK press) confirmed the burglary remained active and unrecovered as of 24 December 2026.
- **Access Transparency:** Open `HTTP 200` venues included **The-Saleroom**, **WatchRecon** (legally aggregating Reddit `r/Watchexchange`, WatchUSeek, OmegaForums, and RolexForums), **Liverpool Medals**, **Noonans Mayfair**, **Spink**, **Morton & Eden**, **Preloved**, **Shpock**, **British Medal Forum**, throttled **Gumtree UK**, and UK specialist watch/medal dealer RSS feeds. Endpoints returning WAF/bot/login blocks (`eBay direct HTML 403`, `Chrono24 403`, `WatchCharts 403`, `Watchfinder 202`, `Austin Kaye 403`, `GMIC 403`, `Cash Converters JS SPA`, `Facebook login`) were strictly logged as **`blocked_unverified`** — never equated with sold, withdrawn, or cleared.
- **Zero Permanent Automatic Exclusions Policy:** Every reviewed listing was held as **`low_priority_hold_quiet`** (`reopen_on_material_change: true`) across three explicit states (**`blocked_unverified`**, **`unmatched_low_priority`**, **`positively_contradicted`**) — never permanently auto-excluded, because missing SBS wording in an indexed text snippet never proves what appears on a watch caseback, and any listing could later be edited or have photographs replaced.

---

## 5. Generic Monitoring & Matcher Engineering Specifications

See [`monitoring/public_search_spec.json`](../monitoring/public_search_spec.json) for the complete public-safe JSON template. Key verified engineering principles for automated monitoring systems:

1. **Retain Consistent 3-Hourly Cadence (`RRULE:FREQ=HOURLY;INTERVAL=3`) & eBay UK Priority:** Avoid embedding conflicting daily/weekly rules inside a 3-hour prompt; enable official eBay Browse API access rather than scraping direct HTML (`HTTP 403`); check `news.dorset.police.uk` and `find-carns-medals.pages.dev` alongside Crimestoppers for official recovery/closure status.
2. **Five Verified Keyword-Matcher Gaps to Cover (Reproduced via Unit Testing):**
   - **Split DSO Date:** Match `/\b20\s*24\b/` (`"DSO 20 24"` as well as `"DSO 2024"` and `"DSO Charles III"`) — do **not** require `"bar"`.
   - **Bremont Visual Descriptions:** Match `/\bgreen (?:gmt )?(?:arrow|hand|pointer)\b/` (`"Bremont GMT"` + `"black bezel"` + `"green GMT hand"` / `"offset crown"` / `"2 o'clock crown"`).
   - **All Five Operation Frankton Canoe Names:** Match `cuttlefish|conger|coalfish|crayfish|catfish` plus `by strength and guile` and `s500|s502|s302`.
   - **GSM 1962 Dual Clasps & Additional Medals:** Match `"GSM Northern Ireland Air Operations Iraq"`, `"Air Operations Iraq"`, `"ACSM 2011"`, and `"Naval Long Service"` + `"Royal Marines"` / `"Carns"`.
   - **Commercial Omega Discovery Queue:** Track commercial `"2535.80"` / `"Calibre 2628"` in a separate low-noise review queue alongside SBS `"2539.80"` to catch generic descriptions or swapped casebacks (test ambiguous cases/parts separately before promoting to immediate alerts).
3. **Content & Photograph Change-Tracking Architecture:** Deduplicating alerts purely on canonical URL and match reason allows a silently swapped photograph or edited description to pass unnoticed. Store per-listing `listing_id`, `canonical_url`, `access_level`, `observation_utc`, `dated_evidence`, `content_hash_sha256` (title + description + price), and `photo_hash_sha256` (image hash), reopening any `low_priority_hold_quiet` record automatically on hash change or newly gained access.
4. **Structured Availability Parsing:** On platforms such as Vinted UK, verify listing availability via structured JSON-LD fields (`availability: InStock`, `is_closed: false`) rather than raw text substring searches that can match hidden screen-reader accessibility labels.
