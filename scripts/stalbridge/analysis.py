"""Stalbridge public-report sensitivity study. Python standard library, no networking."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import combinations,product
from math import comb,prod,log,isclose
from datetime import date
import json,csv
_script_dir=Path(__file__).resolve().parent
root=_script_dir if (_script_dir/'sample.json').exists() else _script_dir.parents[1]/'data'/'stalbridge'
rows=json.loads((root/'sample.json').read_text(encoding='utf8'))
patch={'DEV-05':'Chain, diamond ring and brooch','DEV-H08':'Pearl necklace in the inventory',
       'HAM-H25':'Gemstone ring','SOM-H01':'Two rings','WIL-H02':'Police mention jewellery in the victim’s property',
       'SOM-H06':'Two gold chains','DOR-H01':'Necklaces and rings in a box'}
J='jewellery'
S='safe / taken'
W='watch / taken'
M='medal / taken'
for r in rows:
    r['a'],r['b']=[date.fromisoformat(r[k]).toordinal() for k in ('start','end')]
    r['old']=set(r['traits'])
    r['x']=r['old']|({J} if r['id'] in patch else set())
    r['year']=int(r['start'][:4])
    r['s']=r['features'].get('safe')=='Reported stolen'
    r['j']=J in r['x']
    r['sj']=r['s'] and r['j']
    assert r['s']==(S in r['x'])
byid={r['id']:r for r in rows}
D,A,N=[byid[i] for i in ('DOR-H18','DOR-08','DOR-14')]
C={'id':'Context','town':'Stalbridge','county':'Dorset','year':2026,'s':False,'j':True,'sj':False,
   'a':date(2026,3,27).toordinal(),'b':date(2026,4,1).toordinal(),'x':{J,'cash'},
   'urls':['https://news.dorset.police.uk/news-article/b7978214-442f-f111-9d90-6045bdd24049']}
primary=[r for r in rows if r['scope']=='Primary']
local=[r for r in primary if r['county']=='Dorset']
yr=[r for r in local if r['year']==2026]
sj=[r for r in primary if r['sj']]
safe=[r for r in primary if r['s']]
homes=[r for r in primary if r['site']=='Home']
def one_source(rs):
    seen=set()
    for r in sorted(rs,key=lambda r:(r['a'],r['id'])):
        u=r['urls'][0]
        if u not in seen:
            yield r
            seen.add(u)
def counts(rs,legacy=False):
    key='old' if legacy else 'x'
    return [len(rs),sum(J in r[key] for r in rs),sum(r['s'] for r in rs),sum(r['s'] and J in r[key] for r in rs)]
cohorts={'Main register, original coding':counts(primary,True),'Main register, reviewed coding':counts(primary),
         'Main, excluding Stalbridge':counts([r for r in primary if r['town']!='Stalbridge']),
         'Main, one row per first source URL':counts(list(one_source(primary))),
         'Main, original Home labels':counts(homes),'Main, Home excluding both uncertain premises':counts([r for r in homes if r not in [A,N]]),
         'Main, Dorset only':counts(local),'Main, Dorset in 2026':counts(yr),
         'Wider register, including lower certainty':counts(rows)}
def gaps(r,t):
    return (max(0,r['a']-t['b'],t['a']-r['b']), max(r['b']-t['a'],t['b']-r['a']))
def sim(x,y):
    return F(len(x&y),len(x|y)) if x|y else F(0)
def timed(rs):
    dates=list(product(*(range(r['a'],r['b']+1) for r in rs)))
    spans=list(zip(*[[b-a for a,b in zip(t,t[1:])] for t in dates]))
    return dict(choices=len(dates),gaps=[[min(x),max(x)] for x in spans],
        shared_weekday=sum(len(set(date.fromordinal(t).weekday() for t in ts))==1 for ts in dates),
        even_spacing=sum(len(set(b-a for a,b in zip(ts,ts[1:])))==1 for ts in dates))
timing=[timed([D,A,N]),timed([D,C,A,N])]
pairinfo=[]
for u,v in combinations([D,C,A,N],2):
    pairinfo.append(dict(ids=[u['id'],v['id']],days=gaps(u,v),shared=sorted(u['x']&v['x']),
                 jaccard=str(sim(u['x'],v['x'])),drop_j=str(sim(u['x']-{J},v['x']-{J}))))
freq=Counter(t for r in primary for t in r['x'])
def sw(x,y):
    weights=lambda z: sum(log((len(primary)+1)/(freq[t]+1)) for t in sorted(z))
    return weights(x&y)/weights(x|y)
def fit(r,mode='base'):
    def features(t):
        if mode=='original':return t['old']
        if mode=='without jewellery':return t['x']-{J}
        if mode=='property only':return t['x']&{J,S,W,M,'cash','bags'}
        return t['x']
    score=sw if mode=='rarity weighted' else sim
    return sum(score(features(r),features(t)) for t in (A,N))/2
def compare(rs,mode='base'):
    obs=fit(D,mode)
    values=[fit(t,mode) for t in rs]
    eq=sum(isclose(v,obs,abs_tol=1e-12) for v in values)
    hi=sum(v>obs+1e-12 for v in values)
    return dict(n=len(rs),observed=float(obs),higher=hi,equal=eq,at_least=hi+eq)
others=[r for r in primary if r!=D and r['b']<A['a']]
tests={
'All earlier records':(others,'base'),
'Dorset only':([r for r in others if r['county']=='Dorset'],'base'),
'Same number of features as December':([r for r in others if len(r['x'])==len(D['x'])],'base'),
'Earlier, no reported safe theft':([r for r in others if not r['s']],'base'),
'Previous 365 days before August':([r for r in others if A['a']-r['a']<=365],'base'),
'Original jewellery coding':(others,'original'),
'Rare features given more weight':(others,'rarity weighted'),
'Property categories only':(others,'property only'),
'Jewellery omitted':(others,'without jewellery')}
replacements={k:compare(*args) for k,args in tests.items()}
def pair_comp(rs):
    q=sim(A['x'],N['x'])
    others=[r for r in rs if r not in [A,N]]
    values=[sim(r['x'],t['x']) for r,t in combinations(others,2)]
    return dict(n=len(values),higher=sum(v>q for v in values),equal=sum(v==q for v in values),
                at_least=sum(v>=q for v in values))
pairtest={'All other primary rows':pair_comp(primary),'Other safe thefts':pair_comp(safe),
          'Other safe and jewellery thefts':pair_comp(sj)}
# Conditional randomisation. Each stratum keeps its total number of hits.
# Exact union over eligible pairs using inclusion-exclusion. Endpoints shared
# by pairs are counted once. Impossible subsets are pruned as soon as possible.
def edges(rs,days,how='max',apart=False):
    return [(a,b) for a,b in combinations(rs,2) if (a['county'],a['town'])==(b['county'],b['town'])
            and (not apart or a['urls'][0]!=b['urls'][0]) and gaps(a,b)[how=='max']<=days]
def scan(rs,days,how='max',by=('county','year'),apart=False):
    edges1=edges(rs,days,how,apart)
    strata={r['id']:tuple(r[c] for c in by) for r in rs}
    sizes=Counter(strata.values())
    marks=Counter(strata[r['id']] for r in rs if r['sj'])
    pairs=[{a['id'],b['id']} for a,b in edges1]
    def union(start,assigned):
        value=F(0)
        for i in range(start,len(pairs)):
            nodes=assigned|pairs[i]
            used=Counter(strata[v] for v in nodes)
            p=prod(F(comb(marks[k],n),comb(sizes[k],n)) for k,n in used.items())
            if p:value+=p-union(i+1,nodes)
        return value
    prob=union(0,set())
    return dict(pairs=len(pairs),hits=sum(a['sj'] and b['sj'] for a,b in edges1),
                value=float(prob),exact=str(prob),eligible=[sorted(p) for p in pairs])
cutoffs=(30,60,70,71,73,75,90,120,180,365)
timegrid={t:{how:scan(primary,t,how) for how in ('min','max')} for t in cutoffs}
variants={'Dorset 2026':scan(yr,90),'Dorset 2026 plus March context':scan(yr+[C],90),
          'Dorset 2026, safe thefts only':scan([r for r in yr if r['s']],90),
          'Dorset 2026, one row per first URL':scan(list(one_source(yr)),90),
          'Dorset 2026, separate first URLs':scan(yr,90,apart=True),
          'Five counties, all years pooled':scan(primary,90,by=()),
          'Five counties, within county':scan(primary,90,by=('county',)),
          'Five counties, within county and year':scan(primary,90),
          'Five counties, one row per first URL':scan(list(one_source(primary)),90),
          'Five counties, police source':scan([r for r in primary if r['level']=='Police'],90),
          'Wider sample, county and year':scan(rows,90)}
# Exact alternative using complete joint indicator vectors, sampled without
# replacement on the slots touching eligible pairs. Factorise across counties.
def bundle_scan(rs,categories):
    es=edges(rs,90)
    def label(r):
        if not r['j']:return 0
        return sum(1<<i for i,c in enumerate(categories) if c in r['x'])
    def any_in(county):
        e=[(x['id'],y['id']) for x,y in es if x['county']==county]
        slots=sorted(set().union(*e))
        if not slots:return F(0)
        pool=defaultdict(Counter)
        for r in rs:
            if r['county']==county:pool[r['year']][label(r)]+=1
        prior={v:[t for t in slots if t<v and ((t,v) in e or (v,t) in e)] for v in slots}
        def visit(assigned):
            if len(assigned)==len(slots):return F()
            v=slots[len(assigned)]
            bag=pool[byid[v]['year']]
            total=sum(bag.values())
            ans=F()
            for mask,n in list(bag.items()):
                if n<=0:continue
                if any(assigned[w]&mask for w in prior[v]):ans+=F(n,total)
                else:
                    bag[mask]-=1
                    ans+=F(n,total)*visit(dict(assigned,**{v:mask}))
                    bag[mask]+=1
            return ans
        return visit({})
    p=1-prod(1-any_in(k) for k in sorted(set(r['county'] for r in rs)))
    return dict(value=float(p),exact=str(p),observed=[[a['id'],b['id']] for a,b in es if label(a)&label(b)])
bundles={'+'.join(c):bundle_scan(primary,c) for c in [[S],[W],[M],[S,W,M]]}
assert bundles[S]['exact']==timegrid[90]['max']['exact']
def fixed(rs):
    return str(F(comb(sum(r['sj'] for r in rs),2),comb(len(rs),2)))
fixed_test={'Dorset 2026':fixed(yr),'Dorset + March':fixed(yr+[C]),'Dorset safe subset':fixed([r for r in yr if r['s']]),
            'Primary':fixed(primary),'All Dorset':fixed(local)}
# Independent check of the 2026 Dorset counts by complete enumeration.
def brute(rs):
    possible=list(combinations([t['id'] for t in rs],sum(r['sj'] for r in rs)))
    hits=[set(p) for p in variants['Dorset 2026']['eligible']]
    return F(sum(any(h<=set(p) for h in hits) for p in possible),len(possible))
assert str(brute(yr))==variants['Dorset 2026']['exact']
# Conditional equal-rate test for two equally long years of all burglaries.
# Invert the two binomial tails and transform p to p/(1-p).
def annual(current,previous):
    n=current+previous
    def tail(p,lower,upper):
        return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(lower,upper+1))
    def solve(f):
        a,b=0.,1.
        for _ in range(65):
            mid=(a+b)/2
            if f(mid)<0:a=mid
            else:b=mid
        return (a+b)/2
    lo=solve(lambda p:tail(p,current,n)-.025)
    hi=solve(lambda p:.025-tail(p,0,current))
    return {'new':current,'old':previous,'ratio':current/previous,'ci':[lo/(1-lo),hi/(1-hi)],
        'p_two_sided':min(1,2*min(tail(.5,0,current),tail(.5,current,n)))}
annual_test=annual(6,3)
# Pair held fixed, varying only the first record within its county and year.
# Indicators found only in the December slot identify it, not the pair.
dorset25=[r for r in local if r['year']==2025]
third={str(r['id']):sorted(r['x']&(A['x']&N['x'])) for r in dorset25}
windows=[]
for trio in combinations(sorted(primary,key=lambda t:t['a']),3):
    early,mid,late=trio
    if len(set((r['town'],r['county']) for r in trio))!=1:continue
    if late['b']-early['a']>365 or gaps(mid,late)[1]>90:continue
    if early['b']>=mid['a'] or mid['b']>=late['a']:continue
    windows.append(dict(ids=[t['id'] for t in trio],common=sorted(set.intersection(*(t['x'] for t in trio))),
                        later_pair=sorted(mid['x']&late['x'])))
def each_group(traits):
    return [r['id'] for r in primary if traits<=r['x']]
bridges={key:each_group(traits) for key,traits in [
    ('watch and medal',{M,W}),('watch and safe',{W,S}),('medal and safe',{M,S}),('watch and medal and safe',{W,M,S})]}
stress={'January renewal included':float(fit(D)),
        'December initial statement only':float(fit({'x':D['x']-{W}})),
        'March, if the suspected losses count':float(fit(C)),
        'Hypothetical addition of safe to December':float(fit({'x':D['x']|{S}}))}
results=dict(counts=cohorts,timing=timing,comparisons=pairinfo,replacements=replacements,
    pair_controls=pairtest,thresholds=timegrid,variants=variants,alternatives=bundles,
    fixed_pair=fixed_test,annual=annual_test,feature_counts=dict(freq),recode=patch,
    within_year=third,eligible_triples=windows,bridges=bridges,disclosure_sensitivity=stress)
if __name__=='__main__':
    (root/'results.json').write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    with (root/'controls.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f)
        w.writerow(['register_id','county','starts','ends','traits','mean_similarity','at_least_december','without_jewellery','weighted','first_url'])
        for r in [D]+others:
            w.writerow([r['id'],r['county'],r['start'],r['end'],' | '.join(sorted(r['x'])),float(fit(r)),
                        fit(r)>=fit(D),float(fit(r,'without jewellery')),fit(r,'rarity weighted'),r['urls'][0]])
    print('Wrote results.json and controls.csv')
