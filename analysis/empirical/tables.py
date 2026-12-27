"""Rebuild numerical cells of Tables 4, D1 (endpoint/tie columns), D2 and compare optional TeX."""
import re,os,sys,csv,math
from pathlib import Path
def rows(path):
 with open(path,encoding="utf-8-sig",newline="") as handle:return list(csv.DictReader(handle))
def number(x):return float('nan') if x=='NA' else float(x)
ep=rows('endpoints.csv')
root=Path(os.environ['DSIIE_BASE'])/'empirical'
nm={(u['dataset'],u['grid'],u['method']):u for u in rows(root/'nrmse.csv')}
pa={(u['dataset'],u['grid'],u['comparator']):u for u in rows(root/'paired.csv')}
ds=[x['id'] for x in ep]
assert ds=='RD01 RD02 RD06 RD07 RD08 RD09 RD10 RD11 RD13 RD14 RD15 RD16 RD17 RD19 RD20 Mussels Hitters College'.split()
methods=['SIR','SAVE','pHd','DR','SIME','csMAVE','SIIE','SIIE2','DSIIE']
grids=['primary','wide']
a,b,c=[],[],[]
for z in ep:
 id=z['id']
 aa=[]
 b.append([float(z[k]) for k in ('primary_pct','wide_pct','cuts')])
 for g in grids:
  aa.append(number(nm[id,g,'DSIIE']['mean']))
  for comp in ('SIIE','SIIE2'):
   r=pa[id,g,comp]
   aa.extend(number(r[k]) for k in ('mean','sd','wins'))
  ms=[number(nm[id,g,k]['mean']) for k in methods]
  rank=1+sum(x<ms[-1] for x in ms)
  assert rank==int(nm[id,g,'DSIIE']['rank'])
  c.append(ms+[rank])
 a.append(aa)
tex=Path(sys.argv[1]).read_text(encoding='utf8') if len(sys.argv)>1 else None
for name,mat,prec in [('apps',a,4),('regdata',b,1),('regmeans',c,3)]:
 with open('table_'+name+'.csv','w',newline='')as f:
  writer=csv.writer(f)
  labels={'apps':[g+'_'+k for g in grids for k in ['DSIIE','delta_H','sd_H','wins_H','delta_2H','sd_2H','wins_2H']],
          'regdata':['primary_pct','wide_pct','tied_cuts'],'regmeans':methods+['DSIIE_rank']}
  writer.writerow(['id','grid']+labels[name])
  for j,row in enumerate(mat):writer.writerow([ds[j//2] if name=='regmeans' else ds[j],grids[j%2] if name=='regmeans' else 'both']+row)
 if tex:
  body=tex.split(r'\label{tab:'+name+'}',1)[1].split(r'\midrule',1)[1].split(r'\bottomrule',1)[0]
  lines=[x for x in body.splitlines() if '&' in x]
  assert len(lines)==len(mat),(name,len(lines))
  for j,(x,row) in enumerate(zip(lines,mat)):
   items=x.split(r'\\')[0].split('&')[-len(row):]
   assert len(items)==len(row)
   for i,(it,ex) in enumerate(zip(items,row)):
    num=it.strip().replace(r'\mathbf','').translate(str.maketrans('','','{}$'))
    if num=='--':assert math.isnan(ex)
    else:assert abs(float(num)-ex)<.50001*10**(-prec),(name,j,i,it,ex)
    if name=='regmeans' and i<9:
     assert (r'\mathbf' in it)==(ex==min(row[:9])),(name,j,i)
 print(name,len(mat),'rows',len(mat)*len(mat[0]),'entries', 'verified' if tex else 'regenerated')
for g in grids:
 for comp in ['SIIE','SIIE2']:
  print(g,'DSIIE has lower error than',comp,'on',sum(number(pa[k,g,comp]['mean'])<0 for k in ds),'excluding yacht',sum(number(pa[k,g,comp]['mean'])<0 for k in ds if k!='RD14'))
