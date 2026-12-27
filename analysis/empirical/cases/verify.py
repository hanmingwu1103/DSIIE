"""Check a local capture or compare a replay with that capture."""
from pathlib import Path
import csv,sys,math,statistics
from collections import Counter
if not __debug__: raise RuntimeError('Enable Python assertions.')
which=sys.argv[1] if len(sys.argv)>1 else 'record'
assert which in ('record','replayed')
record=Path('record')
dest=Path(which)
def rows(name):
    with (dest/(name+'.csv')).open(newline='',encoding='utf8') as h:return list(csv.DictReader(h))
def same(a,b,t=1e-8):
    return math.isclose(float(a),float(b),abs_tol=t,rel_tol=t)
def partition(name,n):
    a=rows(name)
    assert [int(z['row_id']) for z in a]==list(range(1,n+1))
    for r in range(1,11):
        assert all(sum(z[f'r{r}_k{k}']=='0' for k in range(1,11))==1 for z in a)
        for k in range(1,11):
            assert {z[f'r{r}_k{k}'] for z in a}==set("012345")
    return a
assert (record/'bases.rds').stat().st_size>0
p=partition('folds',308)
partition('mussels_splits',82)
cells=rows('cells')
assert len(cells)==3000 and len(rows('fits'))==600
counts=Counter()
for u,z in enumerate(cells,1):
    r,k,j,h=map(int,(z['r'],z['k'],z['j'],z['h']))
    assert int(z['u'])==u==(((r-1)*10+k-1)*6+j)*5+h
    assert (z['pat']=='TRUE')==(z['flag']=='1')
    if z['flag']=='1':
        counts[r,k,j]+=1
        m=int(z['m'])
        assert int(z['ncell'])==3*m-3 and int(z['missing_rank'])==3
        assert same(z['eval1'],m/(m-1)) and same(z['eval2'],m/(m-1))
        assert float(z['geom_error'])<1e-8
assert sum(counts.values())==477 and len(counts)==409 and sum(j==0 for r,k,j in counts)==11
for z in rows('fits'):
    r,k,j=map(int,(z['r'],z['k'],z['j']))
    assert counts[r,k,j]==int(z['tied'])
    assert int(z['n'])==sum(x[f'r{r}_k{k}'] not in ('0',str(j)) for x in p)
w=rows("widths")
assert [float(x['angle']) for x in w]==[0,22.5,45]
assert all(math.isfinite(float(x[k])) and float(x[k])>=0 for x in w for k in ('width1','width2'))
tune=rows('tuning')
assert len(tune)==300
for z in tune:
    losses=[(float(v),float(key.split('_')[1]),float(key.split('_')[3])) for key,v in z.items() if key.startswith("g_")]
    assert len(losses)==63
    for grid in ('primary','wide'):
        s=grid[0]
        subset=losses if s=='w' else [a for a in losses if a[1]>=.25 and a[2]<=1]
        a=min(subset,key=lambda t:t[0])
        assert a==(float(z['min_'+grid]),float(z['g'+s]),float(z['l'+s]))
oof=rows('oof')
assert len(oof)==len({(z['r'],z['angle'],z['row_id']) for z in oof})==9240
for z in oof:
    assert p[int(z['row_id'])-1]['r'+z['r']+'_k'+z['k']]=='0'
    assert math.isfinite(float(z['yp'])+float(z['yw']))
assert len(rows('fold_checks'))==300
for z in rows('fold_checks'):
    assert max(float(z[key] or 0) for key in ('primary_vs_case','wide_vs_case','max_vs_refit','max_vs_original'))<1e-6
scores=rows('nrmse')
for z,goal in zip(rows('summary'),[(0,.2824191915,.2759579084),(22.5,.2480285149,.2411227575),(45,.2938269473,.2741008143)],strict=True):
    for key,g in zip(('angle','primary','wide'),goal):
        a=[float(x[key]) for x in scores if x['angle']==z['angle']]
        assert len(a)==10 and same(statistics.mean(a),z[key]) and same(z[key],g)
m=rows('mussels_refits')
assert len(m)==12 and len(rows('mussels_folds'))==600
for z in m:
    assert float(z['max_sse_error'])<1e-6 and float(z['max_oof_error'])<1e-7
    if z['m']=='SIR_H':
        g,l=(.5,.0001) if z['grid']=='primary' else (1/64,.01)
        assert float(z['mult'])==g and float(z['lambda'])==l
        if z['grid']=='primary': assert float(z['share_fold_78'])>.97
assert len(rows("mussels_criteria"))==12*63
for z in rows('mussels_summary'):
    d={int(x['r']):float(x['SIR10'])-float(x['SIR5']) for x in rows('mussels_paired') if x['grid']==z['grid']}
    assert len(d)==10 and same(z['median'],statistics.median(d.values()))
    assert same(z['mean'],statistics.mean(d.values()))
    assert int(z['wins'])==sum(v<0 for v in d.values())
    assert same(z['delta_share45'],(d[4]+d[5])/sum(d.values()))
if which=='replayed':
    for f in sorted(record.glob('*.csv')):
        with f.open(newline='',encoding='utf8') as h:
            a=list(csv.DictReader(h))
        b=rows(f.stem)
        for x,y in zip(a,b,strict=True):
            assert x.keys()==y.keys()
            for field in x:
                if x[field]==y[field]:continue
                if field in ('max_sse_error','max_oof_error','geom_error','max_sse_vs_refit',
                             'primary_vs_case','wide_vs_case','max_vs_refit','max_vs_original'): continue
                assert same(x[field],y[field],1e-6),(f,field,x[field],y[field])
print(which,'PASS: 3000 frozen Yacht slices, 477 structural ties, 300 grid searches, 18480 predictions, 600 Mussels fold summaries and 12 targeted grid checks.')

