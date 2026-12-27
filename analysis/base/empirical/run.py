"""Run from this folder. See README.md for sequence and checkpoint rules."""
import os, sys, subprocess, csv, time, concurrent.futures as cf
from pathlib import Path
env=os.environ
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']: env[v]='1'
def release_root():
 override=env.get('DSIIE_ROOT') or env.get('DSIIE_CURRENT')
 roots=[Path(override)] if override else [Path('../../../current')]
 for path in roots:
  path=Path(os.path.abspath(path.expanduser()))
  if (path/'MANIFEST.sha256').is_file():return path
 raise FileNotFoundError('Set DSIIE_ROOT or DSIIE_CURRENT to the release directory containing MANIFEST.sha256')
def rscript():
 return env.get('R_EXEC') or env.get('RSCRIPT') or 'Rscript'
start=time.monotonic()
ids='RD13 RD11 RD19 College RD15 RD10 RD16 RD01 RD06 RD14 Hitters RD09 RD20 RD07 RD17 RD02 RD08 Mussels'.split()
def jobs(mode):
 return [f"{d}_{i}_{mode}" for d in (['RD09','Mussels'] if mode=='extra' else ids)
         for i in range(1,(2 if d=='RD01' else 11))]
def prep(key):
 dst=Path('maps')/(key+'.bin')
 if dst.exists():
  with open(str(dst)[:-4]+'_index.csv', newline='') as ix:
   assert all('_'.join([row['id'],row['r']])==key.rsplit('_',1)[0] for row in csv.DictReader(ix))
 if not dst.exists():
  with open(Path('stages')/(key+'.log'),'w') as log:
   subprocess.run([rscript(),'--vanilla','score.R',*key.split('_')],
              stdout=log,stderr=subprocess.STDOUT,check=True)
 return key
def predict(key):
 from krr import evaluate
 if not (Path('result')/(key+'_oof.csv')).exists(): evaluate(key)
 return key
if __name__=='__main__':
 op,mode,n=sys.argv[1:4]
 env['DSIIE_ROOT']=str(release_root())
 if sys.platform=='win32': env['LC_ALL']='English_United States.utf8'
 for path in ('stages','maps','result'): Path(path).mkdir(exist_ok=True)
 with (cf.ThreadPoolExecutor if op=='prep' else cf.ProcessPoolExecutor)(int(n)) as pool:
  todo={pool.submit(prep if op=='prep' else predict,key):key for key in jobs(mode)}
  fails=[]
  for j,x in enumerate(cf.as_completed(todo),1):
   try:print('%.1fs'%(time.monotonic()-start),j,x.result(),flush=True)
   except Exception as e:print('failure',todo[x],e,flush=True);fails.append(todo[x])
  if fails:raise ValueError(fails)


