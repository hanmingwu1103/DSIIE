"""Run all grouped refits from released RDS files. See README.md."""
from pathlib import Path
import concurrent.futures as cf
import os, sys, time, subprocess
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[v]='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
sys.dont_write_bytecode=True
if sys.platform=='win32':
    os.environ['LC_ALL']='English_United States.utf8'
os.environ["DSIIE_ROOT"]=str(Path(os.environ['DSIIE_CURRENT']).resolve())
base=Path(os.environ['DSIIE_BASE']).resolve()/'empirical'
sys.path.insert(0,str(base))
from krr import evaluate

def worker(task):
    data,r=task
    key=f'{data}_{r}_core'
    exe=os.getenv('R_EXEC') or os.getenv('RSCRIPT') or 'Rscript'
    run=subprocess.run([exe,'--vanilla','grouped.R',data,str(r)],
                       stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if run.returncode:
        raise RuntimeError(key+' '+run.stdout.decode('utf8',errors='replace'))
    evaluate(key)
    (Path('maps')/(key+'.bin')).unlink()
    return key

if __name__=='__main__':
    if not __debug__: raise ValueError('Enable Python assertions.')
    os.chdir(Path(__file__).resolve().parent)
    subprocess.run([sys.executable,str(base/'check_inputs.py')],check=True)
    jobs=[(d,r) for d in ('RD10','RD07','RD20') for r in range(1,11)]
    for p in ('maps','result'): Path(p).mkdir(exist_ok=True)
    workers=int(sys.argv[1]) if len(sys.argv)>1 else 4
    start=time.monotonic()
    with cf.ProcessPoolExecutor(workers) as pool:
        tasks={pool.submit(worker,k):k for k in jobs}
        for i,z in enumerate(cf.as_completed(tasks),1):
            print(i,z.result(),round(time.monotonic()-start,1),'s',flush=True)

