import json,re,collections,math,datetime as dt
from pathlib import Path
root=Path('.')
snapshot=json.loads(re.search(r'<script id="payload" type="application/json">(.*?)</script>',(root/'upload/incident-register.html').read_text(),re.S).group(1))
rows=snapshot['rows']
groups=snapshot['groups']
exclusions=[r for r in snapshot['exclusions'] if not r[0].startswith(('Stalbridge','Combe Martin','Exeter','Southampton'))]
exclusions.append(['Chandler’s Ford · 2022 appeal','A Taku Forts medal and a watch were reported taken. The appeal gives Thursday 30 September. In 2022 that date fell on a Friday, and the prior year would be outside the window. No event date was assigned.','https://www.hampshire.police.uk/news/hampshire/news/appeals/20222/november/appeal-after-medal-stolen-in-burglary/'])
counts=collections.Counter()
for file in ['dor','ham','wil','sw']:
 for i,r in enumerate(json.loads(Path('historical_'+file+'.json').read_text())):
    cat=r['county'][:3].upper()
    counts[cat]+=1
    r.update(id=cat+'-H'+str(counts[cat]).zfill(2),key='historical_'+file+str(i),focus=False,counties=[r['county']],cluster=r.get('cluster',''))
    r['kind']='Series' if r['event']=='Series' else 'Context' if not r['tags'] else 'Individual'
    r['features']={f:r.get('roles',{}).get(f,'Reported stolen') for f in r['tags']}
    if r['kind']=='Series':r['features']={f:'Combined inventory' for f in r['tags']}
    if r['town']=='Farnborough' and '2025-10' in r['start']:r['cluster']='FA'
    if r['town']=='Havant' and '2022' in r['start']:r['cluster']='HA'
    if r['town']=='Plymouth' and '2025-11' in r['start']:r['cluster']='PY'
    if file=='wil' and i in [0,6]:
        r.update(source2=('Wiltshire Police' if i==0 else 'Swindon Link'),pub2='',url2='https://www.wiltshire.police.uk/news/wiltshire/news/2022/march-2022/two-arrested-following-distraction-burglary-in-calne/' if i==0 else 'https://swindonlink.com/news/burglary-arrests/')
    r['date_basis']=r.get('date_basis') or ('Year inferred' if re.search('year (from|infer|is|of)',r['detail'],re.I) else 'Incident window')
    r['sources']=[]
    for j in ['','2','3']:
        if r.get('url'+j):
           r['sources'].append({'url':r.pop('url'+j),'pub':r.pop('pub'+j,None) or None,'name':r.pop('source'+j),'access':'Index only' if r['level']=='Index' else 'Page reviewed'})
    r.pop('roles',None)
    rows.append(r)
for code,label,status,exp in [
 ('FA','Farnborough · October 2025','Court outcome','The police account reports guilty pleas covering two watch burglaries six days apart. This is a check on what the grouping method can detect.'),
 ('HA','Havant · June and November 2022','Same premises','Two reports concern the same public house, a safe and early morning entry. One theft was included in a conviction. The reports do not establish common involvement. A short time window misses this repeat.'),
 ('BH','Dorset and Hampshire · April and May 2024','Court outcome','One court account connects these three selected incidents. Only the Hampshire home was specifically reported to have lost watches. A watch-only search misses the wider series.'),
 ('PY','Plymouth · November 2025','Possible overlap','A November police case summary links three burglaries. A dated appeal is consistent with the first location and month. No shared reference proves that the medal report is that first incident. The recovery inventory combines two other homes. This is a source check only.')]:
    members=[r['id'] for r in rows if r['cluster']==code]
    assert len(members)>1
    groups.append(dict(id=code,name=label,status=status,note=exp,ids=members))
towns={}
for line in Path('towns.txt').read_text().splitlines():
    name,lat,lon=line.rsplit(' ',2)
    towns[name]=[round((float(lon)+4.5)*70/10)*10,round((float(lat)-50.2)*111/10)*10]
for r in rows:
    if r['town'].startswith('Poole'): place='Poole'
    else:place=r['town']
    if r['kind'] not in ('Series','Context'):assert place in towns, place
    r['grid']=towns.get(place) if r['kind']!='Series' else None
    r['limited']=r['level'] in ('Index','Secondary')
    for f,value in r['features'].items():
        if value=='Contents stolen':r['features'][f]='Contents taken'
    r['window']=(dt.date.fromisoformat(r['end'])-dt.date.fromisoformat(r['start'])).days
    assert '2021-12-25'<=r['start']<=r['end']<='2026-12-24'
    for s in r['sources']:
        assert s['url'].startswith('https://'),s
        if s['pub']:assert dt.date.fromisoformat(s['pub'])<=dt.date(2026,12,24)
    reasons=[]
    if r['kind'] not in ('Individual','Reference'):reasons.append('Pooled or context record')
    if r['event'] not in ['Burglary','Aggravated burglary']:reasons.append('Different or uncertain offence')
    if r['limited']:reasons.append('Limited source')
    if r['window']>14 or r['date_basis'] in ('Conflicting date','Report window'):reasons.append('Wide or uncertain date')
    if any(re.search('unconfirmed|possibly|suspected|believed|found outside|apparent',s,re.I) for s in r['features'].values()):reasons.append('Uncertain feature')
    r['omit']=reasons
    # A second feature set distinguishes certain roles. Unknowns remain unencoded.
    roles={}
    for tag,status in r['features'].items():
        if status=='Reported stolen':role='taken'
        elif status=='Contents taken':role='contents'
        elif status in ('Attempt only','Access demanded','Apparent attempted theft'):role='attempt'
        else:role=status.lower()
        roles[tag]=tag+' / '+role
    r['traits']=list(roles.values())
    if r['id']=='HAM-H10':r['traits'].append('handbag')
    if r['focus']:r['traits']=[a.replace('use reported by carns','use reported, purpose unclear') for a in r['traits']]
    for trait,pattern in [('jewellery',r'\bjewellery\b|\bwedding ring|\bearrings?\b'),('window damage',r'window.{0,20}(?:forced|smash|damage|broken)|smash.{0,8}window'),('forced entry',r'forced|force(d)? entry'),('cash',r'\bcash\b'),('handbag',r'handbag[s]?\b')]:
        string=r['detail']+' '+r['entry']
        if re.search(pattern,string,re.I) and not re.search(r'no report of|nothing taken|no .*?jewellery|\bjewellery box\b',string,re.I): r['traits'].append(trait)
    r['traits']=[t.replace('handbag','bags') for t in r['traits']]
rows.sort(key=lambda r:r['start'],reverse=True)
assert len(rows)==len(set(r['id'] for r in rows))
refs=collections.defaultdict(list)
for r in rows:
    if r['ref']: refs[r['ref']].append(r['id'])
print('ref overlaps',[(k,v) for k,v in refs.items() if len(v)>1])
print('records',len(rows),collections.Counter(r['kind'] for r in rows),collections.Counter(r['county'] for r in rows))
print('features',collections.Counter(t for r in rows for t in r['tags']))
print('excluded',collections.Counter(x for r in rows for x in r['omit']))
print('multi',[(r['id'],r['town'],r['tags']) for r in rows if len(r['tags'])>1])
print('min max',min(r['start'] for r in rows),max(r['end'] for r in rows))
data=dict(rows=rows,groups=groups,exclusions=exclusions,forces=json.load(open('forces.json')))
Path('observations.json').write_text(json.dumps(data,ensure_ascii=False,indent=1))
