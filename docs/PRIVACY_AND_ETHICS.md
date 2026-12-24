# Privacy, Ethics, OPSEC & Lawful Reporting Policy

This repository publishes strictly lawful public-source open-data research and reproducible statistical code supporting public understanding and lawful investigative awareness regarding the 22–23 December 2026 Poole-area burglary (`DOR-20261223-0165`).

---

## 1. Intentional Clean-Room Redactions & Withholdings

To protect individual privacy, avoid harming innocent third parties, and preserve operational security, the following categories of material were **intentionally excluded or redacted** prior to open publication:

1. **Personal Military Service Numbers & Private Serials:** Although published in historical *London Gazette* notices, the victim's Royal Marines officer service number is withheld from this public repository and reserved strictly for Dorset Police (`DOR-20261223-0165`), Crimestoppers, and private stolen-property trade registries. Any owner-held individual watch serial or edition numbers remain strictly private.
2. **Third-Party Marketplace Listings, Item URLs & Seller Handles:** Individual third-party marketplace listings audited during routine sweeps (including eBay UK, Vinted UK, and Gumtree UK item IDs, seller watermarks/handles, and private listing photographs) are **not published** here. Zero audited listings met any threshold for escalation, and publishing third-party seller details alongside an active criminal investigation risks unfair harm to innocent sellers.
3. **Individual Defendant Names & Sub Judice Suspects:** All individual names of convicted defendants from historical regional court cases have been removed from this open repository (retained strictly as anonymized court name, sentencing date, sentence term, and official police/press URL in [`REGIONAL_BURGLARY_OSINT.md`](REGIONAL_BURGLARY_OSINT.md) and [`corpus_expansion_public.json`](../data/deep_analysis/corpus_expansion_public.json)). Suspects charged in ongoing/sub judice proceedings are strictly anonymized everywhere.
4. **Residential Street Addresses & Postcodes:** Zero residential street names, house numbers, or residential postcodes appear anywhere in this repository. All geographic coordinates in [`geocoded_towns.json`](../data/deep_analysis/geocoded_towns.json) are strictly town-centre or suburb-centroid WGS84 proxies.
5. **Private Monitoring Deployments & Law-Enforcement Handover Materials:** Private scheduled-worker configurations, internal API secrets, local photographic archives, and private Dorset Police / Crimestoppers handover packs are excluded. Public appeal photographs are linked directly at [https://find-carns-medals.pages.dev/](https://find-carns-medals.pages.dev/).
6. **Offline Computer-Vision Prototyping & Third-Party Reference Imagery:** Local visual-matching scripts, model indices, and external reference image galleries remain offline outside this statistical release so the repository stays focused on reproducible tabular/spatial/survival code and strictly clear of third-party visual media licensing issues.
7. **Phase 4 External Control, Court-Linked Series & Recovery Datasets:** All newly added Phase 4 open datasets ([`matched_controls_southern_england.json`](../data/deep_analysis/matched_controls_southern_england.json), [`independent_linked_series.json`](../data/deep_analysis/independent_linked_series.json), and [`recovery_survival_cases.json`](../data/deep_analysis/recovery_survival_cases.json)) use strictly town-centre/suburb WGS84 proxies, anonymous series/case IDs (`CTL-*`, `IND-S*`, `SURV-*`), zero residential street addresses or full BH postcodes, zero private seller handles, and direct official police/court/news citation URLs only.

---

## 2. Analytical & Evidentiary Discipline

- **No Offender Attribution or Speculation:** Neither statistical similarity, spatiotemporal proximity, cluster membership, nor shared press URLs establish that any two incidents share an offender. Never infer offender residence, identity, or custodial status from open statistical models or public press summaries.
- **Public Sentencing Reports ≠ Verified Whereabouts:** Public Crown Court sentencing articles document the sentence imposed on a given date only; they cannot establish an individual's whereabouts on 22–23 December 2026 (appeals, remand credit, early release, licence conditions, or uncharged co-offenders require official Police National Computer verification).
- **Strict Separation of Frozen Baseline vs. Expansion Data:** The 115-record frozen five-county baseline (`data/baseline/observations.json`) is kept strictly separate from quarantined regional OSINT expansions (`data/deep_analysis/corpus_expansion_public.json`) so every statistical model is reproducible on the exact baseline first.
- **No Unlawful Scraping or Access Bypass:** All open-data pulls used solely unauthenticated public endpoints (`data.police.uk`, OpenStreetMap/OSRM, public official police/ONS/FOI releases, and public web search). Logins, paywalls, CAPTCHAs, and WAF gates were never bypassed.

---

## 3. Lawful Public Reporting Protocol

If you believe you have seen Al Carns' stolen medals or either engraved SBS watch (online, at a dealer, at a pawnbroker, at auction, or discarded locally):

- **DO NOT** contact any seller, place bids, arrange a meet-up, disturb potential physical/forensic evidence, investigate private individuals, or post unverified accusations publicly.
- **Preserve objective evidence:** direct URL, item/lot number, date/time observed (UTC), screenshots, and objective visual details.
- **Report privately through official channels ONLY:**
  - **Dorset Police:** Call **101** quoting **`DOR-20261223-0165`** (or `999` if a crime is in progress), or submit online at [Dorset Police Existing Case Report](https://www.dorset.police.uk/tua/tell-us-about/cor/tell-us-about-existing-case-report/).
  - **Crimestoppers UK (100% Anonymous & Reward-Eligible):** Call **0800 555 111** (free, 24/7) or submit online at [Crimestoppers Anonymous Form](https://crimestoppers-uk.org/give-information/forms/give-information-anonymously). *Note: Lord Ashcroft's reward of up to £50,000 is strictly subject to Crimestoppers terms and conditions — information must be provided directly to Crimestoppers (not directly to police) with a reward code requested at first contact.*
