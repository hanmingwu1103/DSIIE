"""Verify all repetitions against archived rows and recompute tuning minima."""
from pathlib import Path
import numpy as np
import os, csv, collections
from krr import G,L,P
from run import jobs,release_root
root=release_root()/'integration_work/author_revision/realdata/results_v8'
key=lambda r:(r['method'],r['repeat_'],r['row_id'])
expected={k for mode in ('core','extra') for k in jobs(mode)}
for suffix in ['_oof.csv','_sse.csv']:
    assert {f.name[:-len(suffix)] for f in Path('result').glob('*'+suffix)}==expected, 'Missing or unexpected prediction/criterion files'
rows=[]
ids=sorted(set(k.split('_')[0]for k in jobs('core')))
for id in ids:
    files=sorted(Path("result").glob(id+'_*_oof.csv'))
    if not files:continue
    with open(root/('oof_'+id+'.csv'),newline='') as f:
        old={key(r):r for r in csv.DictReader(f) if r['method'] in ('DSIIE','SIIE','SIR','SAVE','DR','SIME')}
    n=max(int(k[-1]) for k in old)
    for f in files:
        with open(str(f).replace('_oof.csv','_sse.csv'),newline='') as z:
            reader=csv.reader(z);names=next(reader); assert len(names)==67
            tune={}
            for d,m,r,k,*loss in reader:
                assert d==id
                a=np.array(loss,dtype=float);assert np.isfinite(a).all() and (a>=0).all()
                ip=P[a[P].argmin()];iw=a.argmin()
                tune[(m,r,k)]=[G[ip//7],L[ip%7],G[iw//7],L[iw%7]]
        ms=collections.defaultdict(list)
        with open(f,newline='') as inp:
            for row in csv.DictReader(inp):
                assert row['dataset']==id
                ms[row['method']].append(row)
        for m,v in ms.items():
            assert len(v)==n and len(set(k['row_id'] for k in v))==n
            tr=np.array([[float(j[c])for c in ('gamma_mult_primary','lambda_primary','gamma_mult_wide','lambda_wide')] for j in v])
            assert np.max(abs(tr-np.array([tune[(m,j['repeat_'],j['fold'])]for j in v])))<1e-12
            orows=[old[('DSIIE',j['repeat_'],j['row_id'])]for j in v]
            assert all(x['fold']==y['fold']for x,y in zip(orows,v))
            y=np.array([float(j['yobs'])for j in v])
            assert max(abs(y-[float(j['yobs'])for j in orows]))<1e-7
            for g in ('primary','wide'):
                pred='yhat_'+g
                yh=np.array([float(j[pred])for j in v]);assert np.isfinite(yh).all()
                val=np.linalg.norm(yh-y)/np.linalg.norm(y-y.mean())
                err=None;change=None
                if m in ('DSIIE','SIIE','SIR','SAVE','DR','SIME'):
                    err=np.max(np.abs(yh-np.array([float(old[key(j)][pred])for j in v])))/y.std()
                    change=len(set(j['fold']for j in v if any(abs(float(j[k+g])-float(old[key(j)][k+g]))>1e-12 for k in ['gamma_mult_','lambda_'])))
                rows.append([id,m,v[0]['repeat_'],g,n,val,err,change])
if rows:
    print(len(rows),'scores,',len(set((r[0],r[2])for r in rows if r[1]=='DSIIE')),'core and',len(set((r[0],r[2])for r in rows if r[1]=='SIR_H')),'extra complete',flush=True)
    print('Maximum shift in prediction / response sd',max(r[-2] for r in rows if r[-2] is not None),
          'changes in tuning',sum(r[-1]for r in rows if r[-1] is not None),flush=True)
assert len(rows)==(171*3+20*8)*2
if rows:
    with open('independent_scores.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['dataset','method','repeat_','grid','n','nrmse','max_change_sd','tune_changes'])
        w.writerows(rows)
    if Path("repetition.csv").exists():
        with open('repetition.csv',newline='') as f:
            score={(r['dataset'],r['method'],r['repeat_'],r['grid']):r['nrmse']for r in csv.DictReader(f)}
        discrepancy=max(abs(float(score[tuple(r[:4])])-r[5])for r in rows)
        print('Max Python vs R NRMSE discrepancy',discrepancy)
        assert discrepancy<1e-11

