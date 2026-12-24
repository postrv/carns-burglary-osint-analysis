"""Offline analysis of the public event records. Reads no personal or network data."""
from pathlib import Path
import json,math,collections,itertools,datetime as dt
import numpy as np
from scipy.stats import beta
from scipy.spatial.distance import cdist
from sklearn.cluster import DBSCAN,HDBSCAN
from sklearn.neighbors import KernelDensity
out=Path('release')
out.mkdir(exist_ok=True)
D=json.load(open('observations.json'))
D['refs']=json.load(open('supplements.json'))
items=D['rows']
groups=D['groups']
exclusions=D['exclusions']
asof='2026-12-24'
start='2021-12-25'
for r in items:
    r['a'],r['b']=[(dt.date.fromisoformat(r[k])-dt.date(2022,1,1)).days for k in ('start','end')]
    r['mid']=(r['a']+r['b'])/2
    r['scope']='Reference' if r['focus'] else 'Primary' if not r['omit'] else 'Broad only' if r['kind']=='Individual' else r['kind']
A=[r for r in items if r['scope']=='Primary']
B=[r for r in items if r['kind']=='Individual']
REF=next(r for r in items if r['focus'])
def keepone(rows):
    seen=set()
    for r in sorted(rows,key=lambda a:a['start']):
        x=r['sources'][0]['url']
        if x not in seen:
            seen.add(x)
            yield r
U=list(keepone(A))
P=[r for r in A if r['level']=='Police']
R=[r for r in A if r['site']=='Home']
cohorts={'Primary':A,'Reviewed police':P,'One per source':U,'Homes':R,'Broad':B}
D['cohorts']={k:[r['id'] for r in v] for k,v in cohorts.items()}
D['nSources']=len(set(s['url'] for r in items for s in r['sources']))
D['overlaps']=[]
for i,j in itertools.combinations(['watch','medal','safe','grinder'],2):
    a=sum(i in r['tags'] and j in r['tags'] for r in A)
    b=sum(i in r['tags'] and j in r['tags'] for r in B)
    ci=beta.ppf([.025,.5,.975],a+.5,len(A)-a+.5)
    D['overlaps'].append(dict(left=i,right=j,n=a,broad=b,ci=[round(x*100,2) for x in ci]))
def get_grid(rows):return np.array([r['grid'] for r in rows],dtype=np.float64)
def distances(rows):
    xy=get_grid(rows)
    s=np.array([r['a'] for r in rows])
    e=np.array([r['b'] for r in rows])
    return cdist(xy,xy),np.maximum(np.maximum(s[:,None]-e,s-e[:,None]),0),np.abs((s+e)[:,None]-(s+e))/2,np.maximum(e[:,None]-s,e-s[:,None])
def components(rows,labels):
    return [[r['id'] for n,r in enumerate(rows) if labels[n]==x] for x in sorted(set(labels)) if x>=0]
def dbscan(rows,km,days,size,mode):
    d,lo,mid,hi=distances(rows)
    t={'min':lo,'mid':mid,'max':hi}[mode]
    arr=np.maximum(d/km,t/days)
    np.fill_diagonal(arr,0)
    return components(rows,DBSCAN(eps=1,min_samples=size,metric='precomputed').fit_predict(arr))
def hier(rows):
    d,_,t,_=distances(rows)
    return components(rows,HDBSCAN(min_cluster_size=3,min_samples=3,metric='precomputed',cluster_selection_method='leaf',n_jobs=1,copy=True).fit_predict(np.maximum(d/30,t/90)))
def common(a,b):
    return sorted(set(a['traits'])&set(b['traits']))
def overlap(a,b):
    return sorted(set(a['tags'])&set(b['tags']))
def pair(a,b):
    lo=max(0,a['a']-b['b'],b['a']-a['b'])
    hi=max(a['b']-b['a'],b['b']-a['a'])
    km=math.dist(a['grid'],b['grid'])
    same=a['site']==b['site'] and a['site']!='Unclear'
    mixed=common(a,b)
    share=[v for v in mixed if ' / ' in v]
    j=len(mixed)/len(set(a['traits'])|set(b['traits']))
    status=a['cluster'] if a['cluster'] and a['cluster']==b['cluster'] else ''
    strict=bool(share) and same
    stable=sum(km<=k and hi<=d for k in (20,30,50) for d in (30,90,180)) if strict else 0
    return dict(x=a['id'],y=b['id'],km=round(km,1),lo=lo,hi=hi,j=round(j,4),common=mixed,tags=overlap(a,b),role=bool(share),site=same,group=status,hits=stable)
pairs=[pair(a,b) for a,b in itertools.combinations(B,2)]
refpairs=[pair(REF,b) for b in B]
D['referencePairs']=refpairs
D['pairs']=[p for p in pairs if p['hits'] or p['group'] or (p['km']<=50 and p['lo']<=180 and p['tags'])]
D['pairs'].sort(key=lambda p:(-p['hits'],-p['j'],p['hi'],p['km']))
D['runs']={}
N=9999
def null(rows,seed=241226):
    # Date windows are permuted jointly, holding county, incident start year,
    # location, site and feature bundle fixed. No causal interpretation.
    rng=np.random.default_rng(seed)
    d,lo,md,hi=distances(rows)
    X,Y=np.triu_indices(len(rows),1)
    simple=np.array([rows[i]['site']==rows[j]['site']!='Unclear' and
            bool(set(rows[i]['features'].keys())&set(rows[j]['features'].keys())) and
            any(' / ' in w for w in common(rows[i],rows[j])) for i,j in zip(X,Y)])
    valid=simple & (d[X,Y]<=30)
    X,Y=X[valid],Y[valid]
    perm=np.tile(np.arange(len(rows)),(N,1))
    sub=collections.defaultdict(list)
    for i,r in enumerate(rows):sub[r['county'],r['start'][:4]].append(i)
    for indices in sub.values():
        if len(indices)>1:perm[:,indices]=rng.permuted(perm[:,indices],axis=1)
    sims=(hi[perm[:,X],perm[:,Y]]<=90).sum(axis=1)
    obs=int((hi[X,Y]<=90).sum())
    return dict(n=len(rows),shuffle=sum(len(v) for v in sub.values() if len(v)>1),obs=obs,minGap=int((lo[X,Y]<=90).sum()),midGap=int((md[X,Y]<=90).sum()),mean=round(float(sims.mean()),2),band=np.percentile(sims,[2.5,97.5]).astype(int).tolist(),upper=round((1+int((sims>=obs).sum()))/(N+1),4),hist=np.bincount(sims).tolist())
def cell_test(rows):
    # This is a precision stress test, not a distribution of possible addresses.
    rng=np.random.default_rng(1624)
    cells,inverse=np.unique(get_grid(rows),axis=0,return_inverse=True)
    point=cells[None,:,:]+rng.uniform(-5,5,(2000,len(cells),2))
    x,y=np.triu_indices(len(rows),1)
    keep=np.array([bool(rows[i]['site']==rows[j]['site']!='Unclear' and any(' / ' in t for t in common(rows[i],rows[j]))) for i,j in zip(x,y)])
    keep &= (distances(rows)[3][x,y]<=90)
    a,b=inverse[x[keep]],inverse[y[keep]]
    pairs_per_draw=(np.linalg.norm(point[:,a]-point[:,b],axis=2)<=30).sum(axis=1)
    return [int(n) for n in np.percentile(pairs_per_draw,[2.5,50,97.5])]
def density(rows):
    # fixed grid sampling in km. County-balanced layer is a sensitivity check.
    xy=get_grid(rows)
    grid=np.array([[x,y] for y in range(160,-1,-5) for x in range(0,281,5)])
    counts=collections.Counter(r['county'] for r in rows)
    layers={}
    for key,bw in [('15',15),('30',30),('equal',15)]:
        weights=[1/counts[r['county']] for r in rows] if key=='equal' else None
        kde=KernelDensity(bandwidth=bw,kernel='gaussian').fit(xy,sample_weight=weights)
        z=np.exp(kde.score_samples(grid))
        layers[key]=np.round(100*z/z.max()).astype(int).tolist()
    return layers
for name,rows in cohorts.items():
    run=D['runs'][name]=dict(groups={},hier=hier(rows),permutation=null(rows),density=density(rows),cell=cell_test(rows))
    for k,t,m in itertools.product([20,30,50],[30,90,180],[2,3,4]):
        run['groups'][f'{k}/{t}/{m}']=dbscan(rows,k,t,m,'mid')
    run['narrow']=dbscan(rows,30,90,3,'max')
    run['wide']=dbscan(rows,30,90,3,'min')
    print(name,[(k,v) for k,v in run['permutation'].items() if k!='hist'],len(run['groups']['30/90/3']),len(run['hier']))
    ids={r['id'] for r in rows}
    assert sum(p['x'] in ids and p['y'] in ids and p['hi']<=90 and p['km']<=30 and p['hits']>0 for p in pairs)==run['permutation']['obs']
print('primary groups',D['runs']['Primary']['groups']['30/90/3'])
print('ref',[(v['y'],v['tags']) for v in refpairs if len(v['tags'])>1], 'n sources',D['nSources'])
print('primary trials',[(p['x'],p['y'],p['hi'],p['hits'],p['group']) for p in D['pairs'] if p['hits'] and {p['x'],p['y']}<=set(D['cohorts']['Primary'])])
print('pairs',len(pairs),len(D['pairs']))
print(D['overlaps'])
Path('model.json').write_text(json.dumps(D,ensure_ascii=False,separators=(',',':')))
