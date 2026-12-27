"""Evaluate KRR on case perturbations with the common engine in ../empirical/."""
import sys, os
sys.dont_write_bytecode=True
from prepare_cases import Path, tasks, csv, time, ThreadPoolExecutor
sys.path.insert(0,str(Path("../empirical").resolve()))
from krr import solve_all
def predict(task):
    t=time.time()
    key="_".join(task)
    src=Path("scores")/key
    meta=list(csv.DictReader(open(str(src)+"_index.csv",newline="")))
    fits=list(solve_all(str(src)+".bin"))
    assert len(fits)==max(int(row["job"]) for row in meta)
    z=[]
    for row in meta:
        ix,y,yp,yw,gp,lp,gw,lw,_=fits[int(row["job"])-1]
        z.extend([*row.values(),j,yi,pi,wi,gp,lp,gw,lw] for j,yi,pi,wi in zip(ix,y,yp,yw))
    with open(Path("oof")/(key+".csv"),"w",newline="") as f:
        w=csv.writer(f)
        w.writerow(list(meta[0])+["row_id","yobs","yp","yw","gp","lp","gw","lw"])
        w.writerows(z)
    print(key,len(fits),round(time.time()-t,1),"s",flush=True)
if __name__=="__main__":
    Path("oof").mkdir(exist_ok=True)
    todo=tasks if len(sys.argv)==1 else [p for p in tasks if "_".join(p) in sys.argv[1:]]
    with ThreadPoolExecutor(max_workers=int(os.getenv("CASE_WORKERS","5"))) as pool:
        list(pool.map(predict,todo))

