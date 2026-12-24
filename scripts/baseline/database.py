import sqlite3
from analysis import *
notes=[
('Purpose','Public reports of incidents in Dorset, Hampshire, Devon, Somerset and Wiltshire. Checked 24 Dec 2026. No person or residential inference. The source URL is the audit trail, and a link may lead to a later version.'),
('Scope','Includes the 35 records of the original year and an 80-record retrospective sample covering the preceding four years. Reports were sought by occurrence from 25 Dec 2021. The earliest dated event included is 9 Feb 2022. No report in a period does not establish absence of crime.'),
('Search','Force newsrooms, community alerts, public court reports, news archives and Crimestoppers. County and locality names were searched with burglary, stolen, safe, watches and brands, medals, angle grinder and related terms. Coverage varies by archive. An unverified extract stays marked Index. Multi-home inventories are held out.'),
('Primary','Use v_analysis_register. Primary contains dated single burglary reports before the reference with a reviewed primary page, span at most 14 days, no conflicting date or report-only window, and no feature marked suspected, possibly stolen, believed stolen, found outside, seized without attribution or apparent. Year inferences are labelled where known. Broad adds other individual rows.'),
('Features','Roles distinguish the thing taken, its contents, attempted access and tool use. Traits also code selected explicit mentions of jewellery, window damage, force, cash and bags in the register summaries. Unknown information is left out. Jaccard is the number of shared traits divided by their union. A high score with few recorded fields can be misleading.'),
('Grid','Approximate town positions assigned by hand, collapsed to a 10 km grid. Generalised east and north offsets are for comparing reports. Coarse geography makes borderline pairs unstable. Zero separation means the same cell. Neither event-level coordinates nor address predictions are included.'),
('Pairs','Use v_primary_trial for the default comparison. A qualifying pair shares a known premises type and at least one identical feature with its role. The widest possible date separation must be at most 90 days and approximate separation at most 30 km. Stability counts passes across the nine combinations of 20, 30, 50 km and 30, 90, 180 days. The thresholds were chosen for exploration.'),
('Clusters','DBSCAN with distance max(grid distance / spatial scale, absolute midpoint-day gap / time scale) and epsilon 1. Minimum membership includes the incident. Chains may span longer distances. HDBSCAN uses the 30 km and 90 day metric and leaf selection with minimum cluster size and minimum samples both 3. It has no hard gap limit. Neither algorithm uses the property evidence.'),
('Reported density','In the viewer the 15 km and 30 km Gaussian kernels use town cells. The equal-county layer uses weights of one divided by records from each county and 15 km bandwidth. Each layer is scaled to its own maximum. Edge effects and source coverage remain.'),
('Chance comparison','Within each primary county and start year, shuffle whole date windows among reports. Keep locations, property bundles and premises types together. Use 9,999 permutations with seed 241226. A shared window is never split. The one-sided tail adds one to both the exceedance count and denominator. No inference about individual offenders follows.'),
('Checks','Homes and Reviewed police restrict Primary. One per source retains only the earliest incident per primary source URL. Broad includes uncertain records. Cases from one appeal can still be dependent. The reference case is excluded from all five cohorts.'),
('Uncertainty','Each pair of the four topic flags has a separate beta-binomial estimate of its share of Primary, with Jeffreys Beta(0.5,0.5) prior. Intervals describe a model for selected reports. The model assumes independent exchangeable observations, which may fail. Neither the estimates nor force-wide rates give linkage probabilities.'),
('Coverage','Force-wide fiscal-year burglary rates per 1,000 residents and combined burglary counts to June 2026 have separate time bases. Some forces extend beyond the named counties. Never scale the individual records up to a total. Annual rates are reproduced from Where Your Money Goes and the year to June counts from CrimeLedger, drawing on published UK police statistics.'),
('Usage','v_register retains the original core columns. v_analysis_register adds sample and grid. v_all_sources lists all citations. comparison_groups distinguishes source-based links from exploratory checks. pairs contains the 4,851 possible historical pairs and 99 separate reference comparisons. See metadata in this table for interpretation.')]
db=out/'burglary-study.sqlite'
if db.exists():db.unlink()
c=sqlite3.connect(db)
c.executescript("""
PRAGMA foreign_keys=ON;
PRAGMA user_version=2;
CREATE TABLE methodology(topic TEXT PRIMARY KEY, explanation TEXT NOT NULL);
CREATE TABLE snapshot(start_date TEXT NOT NULL, end_date TEXT NOT NULL,checked_date TEXT NOT NULL, region TEXT);
CREATE TABLE incidents(
 id TEXT PRIMARY KEY, primary_county TEXT NOT NULL, locality TEXT NOT NULL,
 window_start TEXT NOT NULL, window_end TEXT NOT NULL CHECK(window_end>=window_start),date_basis TEXT NOT NULL,time_detail TEXT,
 premises TEXT NOT NULL, event TEXT NOT NULL,record_type TEXT NOT NULL,
 entry_detail TEXT,property_detail TEXT NOT NULL, police_reference TEXT, outcome TEXT, primary_evidence TEXT NOT NULL);
CREATE TABLE incident_counties(incident_id TEXT REFERENCES incidents,county TEXT NOT NULL, PRIMARY KEY(incident_id,county));
CREATE TABLE incident_features(incident_id TEXT REFERENCES incidents,feature TEXT NOT NULL CHECK (feature IN ('grinder','safe','medal','watch')),role TEXT NOT NULL, PRIMARY KEY(incident_id,feature));
CREATE TABLE sources(source_id INTEGER PRIMARY KEY,publisher TEXT NOT NULL,publication_date TEXT,url TEXT UNIQUE NOT NULL,access TEXT NOT NULL, checked_date TEXT NOT NULL);
CREATE TABLE incident_sources(incident_id TEXT REFERENCES incidents,source_id INTEGER REFERENCES sources,position INTEGER NOT NULL,PRIMARY KEY(incident_id,source_id),UNIQUE(incident_id,position));
CREATE TABLE comparison_groups(group_id TEXT PRIMARY KEY,label TEXT NOT NULL,evidence TEXT NOT NULL,explanation TEXT NOT NULL);
CREATE TABLE comparison_members(group_id TEXT REFERENCES comparison_groups,incident_id TEXT REFERENCES incidents,PRIMARY KEY(group_id,incident_id));
CREATE TABLE screening_examples(report TEXT PRIMARY KEY,reason_excluded TEXT NOT NULL,url TEXT NOT NULL);
CREATE INDEX incident_period ON incidents(window_start,window_end);
CREATE INDEX police_ref ON incidents(police_reference);
CREATE INDEX feature_lookup ON incident_features(feature,role);
CREATE INDEX county_lookup ON incident_counties(county);
CREATE VIEW v_register AS
SELECT i.*, (SELECT group_concat(county,', ') FROM incident_counties WHERE incident_id=i.id) AS counties,
 (SELECT role FROM incident_features WHERE incident_id=i.id AND feature='grinder') AS angle_grinder,
 (SELECT role FROM incident_features WHERE incident_id=i.id AND feature='safe') AS safe,
 (SELECT role FROM incident_features WHERE incident_id=i.id AND feature='watch') AS watches,
 (SELECT role FROM incident_features WHERE incident_id=i.id AND feature='medal') AS medals,
 s.publisher,s.publication_date,s.url,s.access
FROM incidents i JOIN incident_sources j ON i.id=j.incident_id AND j.position=1 JOIN sources s ON j.source_id=s.source_id;
CREATE VIEW v_feature_summary AS SELECT f.feature,COUNT(*) AS records,
 SUM(i.record_type='Reference') AS reference_count,SUM(i.record_type='Individual') AS individuals,
 SUM(i.record_type='Series') AS series,SUM(i.primary_evidence IN ('Index','Secondary')) AS limited
 FROM incident_features f JOIN incidents i ON f.incident_id=i.id GROUP BY f.feature;
CREATE VIEW v_reference_overlap AS
 SELECT i.id,i.locality,i.record_type,i.window_start,i.window_end,
 (SELECT group_concat(f.feature,', ') FROM incident_features f WHERE f.incident_id=i.id
 AND f.feature IN (SELECT feature FROM incident_features JOIN incidents ON id=incident_id WHERE record_type='Reference')) AS shared_features,
 i.property_detail,i.primary_evidence
 FROM incidents i WHERE i.record_type!='Reference';
CREATE VIEW v_comparisons AS SELECT a.incident_id AS first_id,b.incident_id AS second_id,g.*
 FROM comparison_members a JOIN comparison_members b ON a.group_id=b.group_id AND a.incident_id<b.incident_id
 JOIN comparison_groups g ON g.group_id=a.group_id;
CREATE VIEW v_all_sources AS SELECT j.incident_id,j.position,s.* FROM incident_sources j JOIN sources s ON j.source_id=s.source_id;
""")
c.execute('INSERT INTO snapshot VALUES (?,?,?,?)',(start,asof,asof,'Dorset, Devon, Hampshire, Somerset, Wiltshire'))
c.executemany('INSERT INTO methodology VALUES (?,?)',notes)
c.executemany('INSERT INTO screening_examples VALUES (?,?,?)',exclusions)
sources={}
for r in items:
    c.execute('INSERT INTO incidents VALUES ('+','.join(['?']*15)+')',[r[x] or None for x in 'id county town start end date_basis time site event kind entry detail ref outcome level'.split()])
    for county in r['counties']:c.execute('INSERT INTO incident_counties VALUES (?,?)',(r['id'],county))
    for f,status in r['features'].items(): c.execute('INSERT INTO incident_features VALUES (?,?,?)',(r['id'],f,status))
    for pos,src in enumerate(r['sources'],1):
        url=src['url']
        if url not in sources:
            sources[url]=len(sources)+1
            c.execute('INSERT INTO sources VALUES (?,?,?,?,?,?)',(sources[url],src['name'],src['pub'],url,src['access'],asof))
        c.execute('INSERT INTO incident_sources VALUES (?,?,?)',(r['id'],sources[url],pos))
for g in groups:
    c.execute('INSERT INTO comparison_groups VALUES (?,?,?,?)',[g[k] for k in ['id','name','status','note']])
    c.executemany('INSERT INTO comparison_members VALUES (?,?)',[(g['id'],s) for s in g['ids']])
c.commit()
assert c.execute("PRAGMA integrity_check").fetchall()==[('ok',)]
assert not c.execute("PRAGMA foreign_key_check").fetchall()
assert c.execute('SELECT count(*) FROM v_register').fetchone()[0]==len(items)

c.executescript("""
CREATE TABLE selection(incident_id TEXT PRIMARY KEY REFERENCES incidents,cohort TEXT,exclusion_notes TEXT,east_km INTEGER,north_km INTEGER,span_days INTEGER);
CREATE TABLE traits(incident_id TEXT REFERENCES incidents,trait TEXT,PRIMARY KEY(incident_id,trait));
CREATE TABLE cohort_members(cohort TEXT,incident_id TEXT REFERENCES incidents,PRIMARY KEY(cohort,incident_id));
CREATE TABLE pairs(first_id TEXT REFERENCES incidents,second_id TEXT REFERENCES incidents,with_reference INTEGER,grid_km REAL,min_days INTEGER,max_days INTEGER,jaccard REAL,shared_traits TEXT,shared_flags TEXT,same_role INTEGER,same_known_premises INTEGER,comparison_id TEXT REFERENCES comparison_groups,passes_of_nine INTEGER,PRIMARY KEY(first_id,second_id));
CREATE TABLE runs(cohort TEXT PRIMARY KEY,records INTEGER,movable INTEGER,observed INTEGER,minimum_gap_count INTEGER,midpoint_count INTEGER,mean_permuted REAL,low INTEGER,high INTEGER,tail REAL);
CREATE TABLE null_distribution(cohort TEXT REFERENCES runs,pairs INTEGER,draws INTEGER,PRIMARY KEY(cohort,pairs));
CREATE TABLE cell_sensitivity(cohort TEXT PRIMARY KEY REFERENCES runs,p025 INTEGER,median INTEGER,p975 INTEGER);
CREATE TABLE clusters(cohort TEXT REFERENCES runs,model TEXT,setting TEXT,group_number INTEGER,incident_id TEXT REFERENCES incidents,PRIMARY KEY(cohort,model,setting,incident_id));
CREATE TABLE feature_combinations(first_feature TEXT,second_feature TEXT,primary_count INTEGER,broad_count INTEGER,low_pct REAL,median_pct REAL,high_pct REAL);
CREATE TABLE benchmark_rates(force TEXT,financial_year TEXT,burglary_per_1000 REAL,england_wales_per_1000 REAL,source TEXT,PRIMARY KEY(force,financial_year));
CREATE TABLE benchmark_counts(force TEXT PRIMARY KEY,year_to TEXT,burglaries INTEGER,source TEXT);
CREATE TABLE further_reading(topic TEXT PRIMARY KEY,url TEXT);
CREATE VIEW v_analysis_register AS SELECT v.*,s.cohort,s.exclusion_notes,s.east_km,s.north_km,s.span_days FROM v_register v JOIN selection s ON s.incident_id=v.id;
CREATE VIEW v_primary_trial AS SELECT p.*,a.locality AS place1,b.locality AS place2 FROM pairs p JOIN v_analysis_register a ON a.id=p.first_id JOIN v_analysis_register b ON b.id=p.second_id WHERE a.cohort='Primary' AND b.cohort='Primary' AND same_role AND same_known_premises AND grid_km<=30 AND max_days<=90;
""")
for r in items:
    c.execute('INSERT INTO selection VALUES (?,?,?,?,?,?)',(r['id'],r['scope'],', '.join(r['omit']),*(r['grid'] or [None,None]),r['window']))
    c.executemany('INSERT INTO traits VALUES (?,?)',[(r['id'],t) for t in r['traits']])
for name,ids in D['cohorts'].items():
    run=D['runs'][name]
    c.executemany('INSERT INTO cohort_members VALUES (?,?)',[(name,i) for i in ids])
    m=run['permutation']
    c.execute('INSERT INTO runs VALUES (?,?,?,?,?,?,?,?,?,?)',(name,m['n'],m['shuffle'],m['obs'],m['minGap'],m['midGap'],m['mean'],*m['band'],m['upper']))
    c.executemany('INSERT INTO null_distribution VALUES (?,?,?)',[(name,i,n) for i,n in enumerate(m['hist'])])
    c.execute('INSERT INTO cell_sensitivity VALUES (?,?,?,?)',(name,*run['cell']))
    for k,cls in {**run['groups'],'HDBSCAN':run['hier'],'max gap':run['narrow'],'min gap':run['wide']}.items():
        for n,grp in enumerate(cls,1):
            c.executemany('INSERT INTO clusters VALUES (?,?,?,?,?)',[(name,'HDBSCAN' if k=='HDBSCAN' else 'DBSCAN',k,n,i) for i in grp])
for p in pairs+refpairs:
    c.execute('INSERT INTO pairs VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)',(p['x'],p['y'],p['x']==REF['id'],p['km'],p['lo'],p['hi'],p['j'],', '.join(p['common']),', '.join(p['tags']),p['role'],p['site'],p['group'] or None,p['hits']))
for x in D['overlaps']:c.execute('INSERT INTO feature_combinations VALUES (?,?,?,?,?,?,?)',(x['left'],x['right'],x['n'],x['broad'],*x['ci']))
for f in D['forces']:
    for j,(rate,ew) in enumerate(zip(f['rates'],f['englandWales'])):
        c.execute('INSERT INTO benchmark_rates VALUES (?,?,?,?,?)',(f['name'],f'{2021+j}/{22+j}',rate,ew,f['url']))
    c.execute('INSERT INTO benchmark_counts VALUES (?,?,?,?)',(f['name'],'2026-06-30',f['monthsToJune26'],f['urlJune']))
c.executemany('INSERT INTO further_reading VALUES (?,?)',[(k,D['refs'][k]) for k in ('wilts','dorset','ons')])
c.commit()
assert c.execute("PRAGMA integrity_check").fetchall()==[('ok',)] and not c.execute("PRAGMA foreign_key_check").fetchall()
assert c.execute('select count(*) from v_primary_trial').fetchone()[0]==15
assert c.execute('select count(*) from pairs').fetchone()[0]==4950
assert c.execute('select count(*) from sources').fetchone()[0]==D['nSources']
c.close()
D['notes']=notes
Path('model.json').write_text(json.dumps(D,ensure_ascii=False,separators=(',',':')))
