"""Exact Gaussian kernel ridge on R-whitened two-dimensional scores.
All ridge values share a symmetric eigendecomposition per gamma. The outer
predictions use direct unshifted-response-centred solves for the two selected
hyperparameters. The grid is indexed (multiplier first, ridge second).
"""
import os
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']: os.environ[v]='1'
import numpy as np
from pathlib import Path
import csv
G=2.**np.arange(-6,3)
L=10.**np.arange(-4,3)
P=np.arange(63).reshape(9,7)[4:,:5].ravel()
def solve_all(binary_path):
    with open(binary_path,'rb') as f:
        while True:
            sse=np.zeros((9,7))
            for i in range(6):
                header=np.fromfile(f,'<f8',count=3)
                if not len(header) and not i:return
                n,m,g0=header
                n,m=int(n),int(m)
                z=np.fromfile(f,'<f8',count=(n+m)*4).reshape(n+m,4)
                s=np.ascontiguousarray(z[:,:2]); y=z[:,2]
                ybar=y[:n].mean(); yc=y[:n]-ybar
                q=(s*s).sum(axis=1)
                D=s@s[:n].T
                D *= -2
                D += q[:n]
                D += q[:,None]
                np.maximum(D,0.,out=D)
                D *= -g0
                if i<5:
                    for a,gm in enumerate(G):
                        K=D*gm
                        np.exp(K,out=K)
                        e,U=np.linalg.eigh(K[:n])
                        coef=U@((U.T@yc)[:,None]/(e[:,None]+L))
                        errors=K[n:]@coef+(ybar-y[n:])[:,None]
                        sse[a]+=(errors*errors).sum(axis=0)
                else:
                    assert np.isfinite(sse).all()
                    ip,iw=P[sse.ravel()[P].argmin()],sse.argmin()
                    def pred(idx):
                        a,b=divmod(idx,7)
                        K=D*G[a]
                        np.exp(K,out=K)
                        K[:n].flat[::n+1]+=L[b]
                        return K[n:]@np.linalg.solve(K[:n],yc)+ybar,G[a],L[b]
                    yp,gp,lp=pred(ip)
                    yw,gw,lw=pred(iw) if iw!=ip else (yp,gp,lp)
                    assert np.isfinite(yp).all() and np.isfinite(yw).all()
                    yield z[n:,3].astype(int),y[n:],yp,yw,gp,lp,gw,lw,sse
def evaluate(key):
    fold=Path('maps')/key
    out=Path('result')/key
    it=solve_all(str(fold)+'.bin')
    te=[];scores=[]
    with open(str(fold)+'_index.csv',newline='') as f:
        rows=list(csv.DictReader(f))
    for row in rows:
        if row['success']!='TRUE':continue
        ix,y,yp,yw,gp,lp,gw,lw,sse=next(it)
        ids=[row[c] for c in ['id','method','r','k']]
        scores.append([*ids,*sse.ravel()])
        te.extend([*ids,j,yi,pi,wi,gp,lp,gw,lw,row['H_outer'],row['H_inner']] for j,yi,pi,wi in zip(ix,y,yp,yw))
    assert next(it,None) is None
    cols=['dataset','method','repeat_','fold']
    with open(str(out)+'_sse.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(cols+[f'g_{g}_l_{l}' for g in G for l in L])
        w.writerows(scores)
    with open(str(out)+'_oof.tmp','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(cols+['row_id','yobs','yhat_primary','yhat_wide','gamma_mult_primary','lambda_primary','gamma_mult_wide','lambda_wide','H_outer','H_inner'])
        w.writerows(te)
    os.replace(str(out)+'_oof.tmp',str(out)+'_oof.csv')

