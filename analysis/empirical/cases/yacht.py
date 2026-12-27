"""Run both nested KRR grids from the captured or replayed training scores."""
from pathlib import Path
import sys,os,csv,math,platform
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
sys.dont_write_bytecode=True
base=Path(os.environ["DSIIE_BASE"])
cc=Path(os.environ["DSIIE_CURRENT"])
sys.path.insert(0,str((base/"empirical").resolve()))
from krr import solve_all, G, L, P, np
if not __debug__: raise SystemExit("Assertions must be enabled.")
def read(f):
    with open(f,encoding="utf-8-sig",newline="") as fh:
        return list(csv.DictReader(fh))
def save(f,data):
    with open(f,"w",encoding="utf8",newline="") as fh:
        w=csv.DictWriter(fh,list(data[0]))
        w.writeheader()
        w.writerows(data)
def nrmse(y,yp):
    y=np.asarray(y);yp=np.asarray(yp)
    return np.linalg.norm(yp-y)/np.linalg.norm(y-y.mean())
def dif(z,y):
    return max(abs(float(a)-float(b)) for a,b in zip(z,y,strict=True))
def check_grid(sse,g,l,grid):
    assert np.isfinite(sse).all()
    idx=P[np.argmin(sse[P])] if grid=="primary" else np.argmin(sse)
    a,b=divmod(idx,7)
    assert float(g)==G[a] and float(l)==L[b]
    return idx
ns=[f'g_{g}_l_{l}' for g in G for l in L]
grids=['primary','wide']
angles=[0,22.5,45]
def yacht(r):
    archive={(int(x['fold']),int(x['row_id'])):x for x in frozen if int(x['repeat_'])==r}
    ref={(int(x['fold']),int(x['row_id'])):x for x in read(base/f'empirical/result/RD14_{r}_core_oof.csv') if x['method']=='SIIE'}
    goal={(float(x['variant']),int(x['k']),int(x['row_id'])):x for x in read(base/f'case/oof/RD14_{r}.csv') if x['method']=='SIIE'}
    refsse={int(x['fold']):np.array([float(x[c]) for c in ns]) for x in read(base/f'empirical/result/RD14_{r}_core_sse.csv') if x['method']=='SIIE'}
    assert len(archive)==len(ref)==308 and len(goal)==924 and len(refsse)==10
    it=solve_all(dest/'maps'/f'r{r}.bin')
    oof=[];tuning=[];errors=[];scores=[]
    for k in range(1,11):
        for angle in angles:
            ix,y,yp,yw,gp,lp,gw,lw,sse=next(it)
            test=np.array([int(row['row_id']) for row in partitions if int(row[f'r{r}_k{k}'])==0])
            assert np.array_equal(ix,test)
            sse=sse.ravel()
            if angle==0: assert np.allclose(sse,refsse[k],rtol=1e-6,atol=1e-7)
            u=check_grid(sse,gp,lp,'primary')
            v=check_grid(sse,gw,lw,'wide')
            keys=dict(r=r,k=k,angle=angle)
            tuning.append(dict(**keys,gp=gp,lp=lp,gw=gw,lw=lw,min_primary=sse[u],min_wide=sse[v],
                              **dict(zip(ns,sse))))
            dp=dw=da=dr=0.
            for j,yi,pi,wi in zip(ix,y,yp,yw,strict=True):
                vals=[gp,lp,gw,lw]
                row=goal[angle,k,j]
                assert abs(yi-float(row['yobs']))<1e-8
                assert dif(vals,[row[c] for c in ['gp','lp','gw','lw']])==0
                dp=max(dp,abs(pi-float(row['yp'])))
                dw=max(dw,abs(wi-float(row['yw'])))
                if angle==0:
                    for refset in [ref,archive]:
                        q=refset[k,j]
                        assert abs(yi-float(q['yobs']))<1e-8
                        assert dif(vals,[q[c] for c in ['gamma_mult_primary','lambda_primary','gamma_mult_wide','lambda_wide']])==0
                        delta=dif([pi,wi],[q['yhat_primary'],q['yhat_wide']])
                        if refset is ref: dr=max(dr,delta)
                        else: da=max(da,delta)
                oof.append(dict(**keys,row_id=j,yp=pi,yw=wi))
            assert max(dp,dw,da,dr)<1e-6
            errors.append(dict(**keys,n=len(ix),primary_vs_case=dp,wide_vs_case=dw,
                         max_vs_refit=dr if angle==0 else "",max_vs_original=da if angle==0 else "",
                         max_sse_vs_refit=np.max(abs(sse-refsse[k])) if angle==0 else ""))
    assert next(it,None) is None
    for angle in angles:
        subset=sorted((x for x in oof if x['angle']==angle),key=lambda x:x['row_id'])
        assert [x['row_id'] for x in subset]==list(range(1,309))
        y=[float(ref[x['k'],x['row_id']]['yobs']) for x in subset]
        q={g:nrmse(y,[x['y'+g[0]] for x in subset]) for g in grids}
        assert dif(q.values(),[reps[r,angle][g] for g in grids])<1e-8
        scores.append(dict(r=r,angle=angle,**q))
    print('verified',r,flush=True)
    return oof,tuning,errors,scores
if __name__=="__main__":
    assert len(sys.argv)==2 and sys.argv[1] in ["record","replayed"]
    dest=Path(sys.argv[1])
    partitions=read(dest/'folds.csv')
    assert len(partitions)==308
    frozen=[x for x in read(cc/'integration_work/author_revision/realdata/results_v8/oof_RD14.csv') if x['method']=='SIIE']
    reps={(int(x['r']),float(x['variant'])):x for x in read(base/'case/sensitivity_reps.csv') if x['id']=='RD14' and x['method']=='SIIE'}
    means={float(x['variant']):x for x in read(base/'case/sensitivity_summary.csv') if x['id']=='RD14' and x['method']=='SIIE'}
    reg=defaultdict(list)
    with ThreadPoolExecutor(max_workers=int(os.getenv('CASE_WORKERS','4'))) as pool:
        for outputs in pool.map(yacht,range(1,11)):
            for key,rows in zip(['oof','tuning','fold_checks','nrmse'],outputs,strict=True):
                reg[key].extend(rows)
    summary=[]
    for angle in angles:
        q={g:np.mean([z[g] for z in reg['nrmse'] if z['angle']==angle]) for g in grids}
        assert dif(q.values(),[means[angle][g] for g in grids])<1e-8
        summary.append(dict(angle=angle,**q))
    reg['summary']=summary
    for key,rows in reg.items(): save(dest/(key+'.csv'),rows)
    report=[platform.python_version(),np.__version__,f"n oof={len(reg['oof'])}, n fits={len(reg['tuning'])}, no choices changed"]
    for col in ['primary_vs_case','wide_vs_case','max_vs_refit','max_vs_original','max_sse_vs_refit']:
        report.append(f"maximum {col}: {max(x[col] for x in reg['fold_checks'] if x[col]!='')}")
    report.extend(map(str,summary))
    (dest/'scores.txt').write_text('\n'.join(report)+'\n',encoding="utf8")
    import json
    build=np.show_config(mode='dicts')['Build Dependencies']
    info={lib:{k:v for k,v in z.items() if 'directory' not in k} for lib,z in build.items()}
    (dest/'numpy.txt').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    print('\n'.join(report))

