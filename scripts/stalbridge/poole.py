"""Time and feature comparisons, and retrospective checks against three court series."""
from analysis import *
import re,statistics
tr=json.loads((root/'timing.json').read_text(encoding='utf-8'))
links=json.loads((root/'extra_links.json').read_text(encoding='utf-8'))
tmap={r['id']:r for r in tr}
ref=tmap['DOR-15']
lookup=[tmap[r['id']] for r in primary]
def clock(r):
    """Only incident times, never phone calls, witness requests or a guessed hour."""
    t=r['time']
    if r['id'] in ('DEV-H07','HAM-H15','HAM-H14','DEV-H06','HAM-H20','WIL-H04','WIL-H09'):return
    cells=[int(a)*60+int(b) for a,b in re.findall(r'(\d\d):(\d\d)',t)]
    if not cells:return
    start=cells[0]
    if len(cells)==1 or r['id']=='DOR-H08':return start,0
    assert len(cells)==2
    days=(date.fromisoformat(r['end'])-date.fromisoformat(r['start'])).days
    length=days*1440+cells[1]-start
    assert length>=0,(r['id'],length)
    return start,length
def clock_state(t,start=960,length=1095):
    # Inclusive endpoints on a clock, arc length in minutes.
    if t is None:return 'No single clock interval'
    s,w=t
    if w>=1440:return 'Full day or longer'
    pos=(s-start)%1440
    if pos+w<=length:return 'Inside'
    if pos<=length or pos+w>=1440:return 'Partial'
    return 'Outside'
assert clock(ref)==(960,1095)
comparisons=[('Main register',lookup),('Original Home labels',[r for r in lookup if r['site']=='Home']),
             ('Dorset main',[r for r in lookup if r['id'].startswith('DOR-')]),
             ('Poole main',[r for r in lookup if r['town']=='Poole']),
             ('Wider sample',[r for r in tr if r['kind']=='Individual'])]
def stats_clock(base):
    obs=Counter(clock_state(clock(r)) for r in base)
    short=[clock(r) for r in base if clock(r) and clock(r)[1]<=240]
    small=Counter(clock_state(t) for t in short)
    eligible=[clock(r) for r in base if clock(r) and clock(r)[1]<1440]
    ranks=[]
    for offset in range(1440):
        hits=Counter(clock_state(t,offset) for t in eligible)
        ranks.append(hits['Inside']+hits['Partial'])
    count=obs['Inside']+obs['Partial']
    return dict(all=len(base),clock=len(eligible),counts=obs,short=small,nshort=len(short),
                overlaps=count,rotation_mean=statistics.mean(ranks),rotation_min=min(ranks),
                rotation_max=max(ranks),at_least=sum(v>=count for v in ranks))
clocks={n:stats_clock(rs) for n,rs in comparisons}
def traits(r):
    return set(r['traits'])|({J} if r['id'] in patch else set())
def marks(r,mode='standard'):
    x=traits(r)
    has_grinder=any(t.startswith('grinder / ') for t in x)
    if mode!='loose' and any(i in x for i in ['grinder / suspected use','grinder / used as a weapon']):
        has_grinder=False
    glass=r['id'] in {'DOR-14','HAM-05','HAM-H07','DOR-15'}
    if mode=='forced':glass|=r['id'] in {'HAM-03','HAM-07','SOM-H01'}
    if mode=='loose':glass='window' in r['entry'].lower()
    return {m for m,flag in [('watch',W in x),('medal',M in x),('window',glass),('grinder',has_grinder)] if flag}
def refcompare(cases,mode='standard'):
    flags=[marks(r,mode) for r in cases]
    return dict(n=len(cases),frequency=Counter(t for q in flags for t in q),
                n1=sum(bool(x) for x in flags),n2=sum(len(x)>=2 for x in flags),
                n3=sum(len(x)>=3 for x in flags),
                both=[r['id'] for r,x in zip(cases,flags) if {'watch','medal'}<=x],
                property_method=[r['id'] for r,x in zip(cases,flags) if x&{'window','grinder'} and x&{'watch','medal'}],
                method_pair=[r['id'] for r,x in zip(cases,flags) if {'window','grinder'}<=x])
feature_sets={label:{mode:refcompare(rs,mode) for mode in ['standard','forced','loose']} for label,rs in comparisons}
# Positives from an independently reported court outcome, each group is one series.
positives={'Poole 2026':['DOR-01','DOR-03','DOR-04'],
           'Dorset and Hampshire 2024':['DOR-H13','DOR-H14','HAM-H01'],
           'Farnborough 2025':['HAM-H32','HAM-H33']}
lab={i:g for g,v in positives.items() for i in v}
bench=lookup+[tmap[k] for k in ('DOR-01','DOR-03','DOR-H13','DOR-H14')]
def days(a,b):
    return max((date.fromisoformat(a['end'])-date.fromisoformat(b['start'])).days,
               (date.fromisoformat(b['end'])-date.fromisoformat(a['start'])).days)
def same(a,b):
    return (a['id'][:3],a['town'])==(b['id'][:3],b['town'])
def check(a,b):
    return lab.get(a['id']) is not None and lab[a['id']]==lab.get(b['id'])
def common(a,b):
    return traits(a)&traits(b)&{W,M,J,S,'cash','bags'}
def shared_method(a,b):
    return bool((traits(a)&traits(b)) & {'forced entry','window damage','grinder / reported use on safe','grinder / reported use during entry'})
criteria={
    'Same town within 30 days':lambda a,b:same(a,b) and days(a,b)<=30,
    'Same town within 90 days':lambda a,b:same(a,b) and days(a,b)<=90,
    'Same town, 90 days and shared property':lambda a,b:same(a,b) and days(a,b)<=90 and common(a,b),
    'Same town, 90 days and two shared property types':lambda a,b:same(a,b) and days(a,b)<=90 and len(common(a,b))>=2,
    'Any town, 90 days and shared property':lambda a,b:days(a,b)<=90 and common(a,b),
    'Any town, 90 days, shared property and method':lambda a,b:days(a,b)<=90 and common(a,b) and shared_method(a,b),
    'Two routes combined':lambda a,b:(days(a,b)<=90 and same(a,b)) or (days(a,b)<=30 and common(a,b)),
    'Any town within 90 days':lambda a,b:days(a,b)<=90}
def summarise(cond):
    chosen=[(a,b) for a,b in combinations(bench,2) if cond(a,b)]
    confirmed=[(a,b) for a,b in chosen if check(a,b)]
    return dict(retrieved=len(confirmed),candidates=len(chosen),
                series={k:sum(lab[a['id']]==k for a,b in confirmed) for k in positives},
                pair_ids=[[a['id'],b['id']] for a,b in chosen])
checks={k:summarise(fn) for k,fn in criteria.items()}
tradeoff={}
for nearby in (30,60,90,120):
    for broader in (7,14,21,30,45):
        tradeoff[f'{nearby}/{broader}']=summarise(lambda a,b: (same(a,b) and days(a,b)<=nearby) or (days(a,b)<=broader and common(a,b)))
truth=[dict(group=lab[a['id']],ids=[a['id'],b['id']],days=days(a,b),shared=sorted(common(a,b)),time1=a['time'],time2=b['time'])
       for a,b in combinations(bench,2) if check(a,b)]
assert len(truth)==7 and len(bench)==83
casewindows={}
for n,cases in comparisons:
    casewindows[n]={}
    for threshold in [30,60,90,180,365]:
        subset=[t for t in cases if days(t,ref)<=threshold]
        casewindows[n][threshold]=refcompare(subset)
# Additional Poole cases are a context audit. No stable search denominator exists for these.
def extra(day,when,kind,obs,src,quality,refno=''):
    return dict(day=day,when=when,kind=kind,obs=obs,url=links.get(src,src),quality=quality,ref=refno)
context=[
extra('16 Feb 2025','Early hours','Home','Electronics and knives taken. Sleeping occupants discovered the theft later. Fingerprint evidence and a recovery featured in the court account.','feb','Police'),
extra('17–24 Feb 2025','Multiple days','Home','Car and key taken. A screwdriver yielded DNA. Its role in entry was not established.','dna','Court report'),
extra('21 Jun 2025','23:00–23:30','Two homes','Forced entry, no reported loss. Police believed the two incidents linked. One shared window.','june25','Police','55250090600'),
extra('25 Jul 2025¹','Night','Home','A report describes a hammer, door damage, a search and stolen jewellery. Police confirmed an investigation. The tool and prior knowledge were not confirmed by police.','jul25','Press'),
extra('25–26 Aug 2025','Overnight','Home','Bank cards among items taken. The follow-up reported a charge covering this case and charges in four others. Counted once here.','aug25','Police','55250127452'),
extra('1–7 Jun 2026','Multiple days','Home','Police considered a possible connection to suspicious access reported in September. That report date is not a second confirmed burglary date.','sep','Indexed police notice'),
extra('27–30 Jun 2026','14:00–08:30 across dates','Home and garage','Forced door and a reported extensive search. Sculpture, electronics, cycles and other items taken. No grinder mentioned.','jun','Indexed alert','55260096983'),
extra('13–14 Jul 2026','18:00–10:48','Renovation','A key box was forced. Hand and power tools were stolen. This is a different safe category from a removed valuables safe.','jul','Indexed alert','Alert 470849'),
extra('21 Aug 2026','14:38–14:58','Renovation','Forced door. Items carried away. This and the following entry have different references in the same bulletin.','aug','Indexed alert','55260133107'),
extra('21–22 Aug 2026','17:00–08:00','Development','Forced door. A grinder was on the list of tools stolen. No grinder use described.','aug','Indexed alert','55260133170'),
extra('15 Sep 2026','About 00:20','Business','A drive-through window was smashed. A till was stolen. Different setting and inventory.','com1','Police','55260144194'),
extra('19 Sep 2026','00:00–03:00','Garage','Damage to gates and lighting. A garage was entered. No particular tool identified.','https://www.dorsetalert.co.uk/Alerts/A/499006/Local-Crime-Update---Canford-Cliffs','Indexed alert','55260147039'),
extra('19 Nov 2026','Around 09:00','Property','Jewellery taken. Method and tool unspecified.','nov','Indexed alert','55260181617'),
extra('28 Nov 2026','About 20:10','Business','Shutter forced using a vehicle. Trading cards stolen.','com2','Police','55260186694'),
extra('3–4 Dec 2026','Overnight','Home','Damage to a window. Pressure washer and copper pipe among the items taken. Neither valuables from the reference nor a grinder specified.','dec','Police','55260191546')]
pool=sorted([r for r in tr if r['town']=='Poole'],key=lambda r:r['start'])
original=[
'Watches and jewellery. Court coverage records forensic evidence. No clock time given.',
'Door forced. Watches and jewellery reported stolen. The 22-hour window is too broad to specify an hour.',
'Jewellery taken from a safe. Removal of the safe itself was not established.',
'Safe with jewellery and cash reported stolen. Source gives conflicting dates in January. Kept outside the main sample.',
'Occupied home, forced entry and threats. A demand to open a safe is reported separately. No confirmed removal. The first police call was later than the incident.',
'Watches and jewellery. No specific method reported.',
'Linked case 1. Jewellery. Approximate value £3,000.',
'Linked case 2. Jewellery. Approximate value £10,000.',
'Linked case 3. Unspecified watch, cash and cards.',
'Axe damage to doors. A safe and its contents taken. The contents are unspecified. Indexed alert 55260110035.',
'Garage entry forced. A grinder was used on bicycle security. Bicycles and equipment stolen. Indexed alert 55260138318.']
assert [r['id'] for r in pool]==['DOR-H02','DOR-H04','DOR-H05','DOR-H07','DOR-H08','DOR-H12','DOR-01','DOR-03','DOR-04','DOR-06','DOR-07']
oldnotes=dict(zip((r['id'] for r in pool),original))
yrtest=annual(383,463)
def fisher_exact_towns():
    # Conditional test for a common change in the two town totals.
    p=[F(comb(389,k)*comb(466,9-k),comb(855,9)) for k in range(10)]
    assert sum(p)==1
    return {'rate_ratio_contrast':(6/3)/(383/463),'p_two_sided':float(sum(z for z in p if z<=p[6]))}
townchange=fisher_exact_towns()
def time_variation():
    res={}
    for shift in (0,30,60):
        times=[clock(r) for r in lookup if clock(r) and clock(r)[1]<1440]
        times=[((s-shift)%1440,2*shift) if not w else (s,w) for s,w in times]
        res[shift]=Counter(clock_state(t) for t in times)
    return res
variations=time_variation()
poresult=dict(clock=clocks,features=feature_sets,known=truth,screen=checks,prior=casewindows,context=context,notes=oldnotes,poole_annual=yrtest,two_towns=townchange,time_variation=variations,trial_grid=tradeoff)
if __name__=='__main__':
    (root/'poole-results.json').write_text(json.dumps(poresult,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    with (root/'timing-audit.csv').open('w',newline='',encoding='utf-8') as f:
        out=csv.writer(f)
        out.writerow(['id','scope','window','clock_start_minute','duration_minutes','state','reported_reference_categories','source'])
        for r in tr:
            span=clock(r)
            out.writerow([r['id'],r['scope'],r['time'],*(span or ['','']),clock_state(span),' | '.join(sorted(marks(r))),r['urls'][0]])
    print('Wrote Poole tables')
