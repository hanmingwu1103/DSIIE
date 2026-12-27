"""Create training-only maps for targeted perturbations. Run from case/."""
import os, sys, csv, time, subprocess, shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
if sys.platform=="win32":
    os.environ["LC_ALL"]="English_United States.utf8"
RS=os.getenv("RSCRIPT",shutil.which("Rscript") or "Rscript")
ids=["RD14","RD16","RD06","Mussels"]
tasks=[(d,str(i)) for i in range(1,11) for d in ids]
def prepare(task):
    t=time.time()
    run=subprocess.run([RS,"--vanilla","sensitivity.R",*task],text=True,capture_output=True)
    print(*task,round(time.time()-t,1),"s",run.stdout.strip(),run.stderr.strip(),flush=True)
    run.check_returncode()
if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=int(os.getenv("CASE_WORKERS","4"))) as pool:
        list(pool.map(prepare,tasks))

