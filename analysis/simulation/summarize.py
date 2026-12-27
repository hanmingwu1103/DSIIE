"""Rebuild Tables 1–3 from per-replication files with the standard library.
Run in simulation/ with DSIIE_BASE pointing to the baseline analysis root.
Optionally pass the path to a complete article .tex to check its rows.
"""
from pathlib import Path
from collections import defaultdict
from statistics import fmean as mean, stdev, median
import re, os, csv, sys, math

def read(p):
    with open(p,encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def write(p, rows):
    with open(p,"w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def groups(rows):
    out=defaultdict(list)
    for row in rows:
        out[row["id"]].append(row)
    return out

def vals(rows,key):
    return [float(z[key]) for z in rows]

def dif(rows,a,b):
    return [float(z[a])-float(z[b]) for z in rows]

def stat(y):
    assert len(y)==500 and all(map(math.isfinite,y))
    se=stdev(y)/math.sqrt(len(y))
    return dict(mean=mean(y),mcse=se,half=1.96*se,median=median(y),positive=sum(v>0 for v in y),
                ties=y.count(0),below_half=sum(v<.5 for v in y))

def fmt(v,d):
    x=f"{v:.{d}f}"
    if float(x)==0: x=x.lstrip("-")
    return re.sub(r"^(-?)0\.",r"\1.",x)

def pm(s,d=4):return "$"+fmt(s["mean"],d)+r"\pm"+fmt(s["half"],d)+"$"
def num(v,d=3):return "$"+fmt(v,d)+"$"
def row(vals): return " & ".join(map(str,vals))+r" \\"

if not __debug__: raise RuntimeError("Enable Python assertions")
base=Path(os.environ["DSIIE_BASE"])/"simulation"
old=read(base/"replications.csv")
new=read("replications.csv")
m2=read("m2_diagnostics.csv")
assert len(old)==20250 and len(new)==4000 and len(m2)==1000
extension=groups(new)
assert len(extension)==8 and [int(z[0]["i"]) for z in extension.values()]==list(range(20,28))
assert len(set(vals(new,"seed")))==4000 and not (set(vals(new,"seed")) & set(vals(old,"seed")))
for z in new:
    i=int(z["i"])
    assert int(z["seed"])==61000000+10000*i+int(z["rep"])
    assert z["model"]==("M3" if i<24 else "M5")
    assert (int(z["n"]),int(z["p"]))==[(80,10),(120,10),(400,50),(600,50)][(i-20)%4]
    assert int(z["changes"])==0 and float(z["identity_error"])<1.e-8
    if int(z["n"])==8*int(z["p"]): assert int(z["singular"])==8
assert sum(vals(new,"flagged"))==0
earlier=[r for r in old if r["series"]!="archive"]
signals=groups([r for r in earlier if r["series"]=="signal"]+new)
controls=groups([r for r in earlier if r["series"]=="control"])
assert len(signals)==24 and len(controls)==12
for z in [*signals.values(),*controls.values()]:
    assert vals(z,"rep")==list(range(1,501))
for resp in ["sig","null"]:
    a,b=[controls[f"M7_00_{j}_{resp}"] for j in (1,2)]
    for k in ["seed"]+[k for k in a[0] if k.endswith(("_avg","_plane")) and a[0][k]!="NA"]:
        assert vals(a,k)==vals(b,k)
keep=[z for z in earlier if not (z["series"]=="control" and float(z["c"])==0 and z["clean"]=="2")]
assert (len(earlier),len(keep),len(set(vals(earlier,"seed"))))==(14000,13000,9500)
assert len(set(vals(keep+new,"seed")))==13500

diag=[]
for id,z in groups(m2).items():
    assert vals(z,"seed")==vals(signals[id],"seed")
    for m in ["D","F"]:
        assert max(abs(a-b) for a,b in zip(vals(z,m+"_avg"),vals(signals[id],m+"_avg")))<1e-9
        rev=[a<b for a,b in zip(vals(z,m+"_a"),vals(z,m+"_lmax"))]
        lows=[a<.5 for a in vals(z,m+"_avg")]
        assert rev==vals(z,m+"_reversal") and lows==vals(z,m+"_low")
        diag.append(dict(id=id,method=m,reversals=sum(rev),low=sum(lows),both=sum(a and b for a,b in zip(rev,lows))))
assert [r["reversals"] for r in diag]==[176,268,30,243]
assert diag[-1]["low"]==diag[-1]["both"]==100
write("m2_counts.csv",diag)

summary=[]; fresh=[]; steps=[]; m7=[]; index=[]; diagnostics=[]
for j,(id,z) in enumerate(signals.items()):
    r=z[0]
    tag=r["model"]
    if tag=="M1": tag+=" ("+fmt(float(r["alpha"]),2)+")"
    if tag=="M2" or id in extension: tag+=f' ({r["n"]}, {r["p"]})'
    cols=[k for k in r if k.endswith(("_avg","_minimum","_axis1","_axis2")) and r[k]!="NA"]
    stats={k:stat(vals(z,k)) for k in cols}
    for k,u,v in [("DminusF","D","F"),("DminusH","D","H"),("step1","A","F"),
                  ("step2","B","A"),("step3","D","B"),("VminusD","V","D"),("S5minusD","S5","D")]:
        if u+"_avg" not in cols: continue
        stats[k]=stat(dif(z,u+"_avg",v+"_avg"))
        if u+"_minimum" in cols:
            stats[k+"_minimum"]=stat(dif(z,u+"_minimum",v+"_minimum"))
    assert abs(sum(stats[f"step{i}"]["mean"] for i in [1,2,3])-stats["DminusF"]["mean"])<1.e-12
    for k,t in stats.items():
        summary.append(dict(id=id,term=k,**{a:(b if a!="below_half" or k in cols else "") for a,b in t.items()}))
    index.append({"id":id,**{k:v["mean"] for k,v in stats.items() if k in ["D_avg","F_avg","H_avg","S5_avg","D_minimum","H_minimum","F_minimum","S5_minimum"]},
                  **{f"{k}_{v}":stats[k][v] for k in ["DminusF","DminusH","step1","step2","step3","VminusD"] for v in ["mean","half","median","positive"]},
                  **{k+"_low":stats[k]["below_half"] for k in ["D_avg","F_avg","H_avg"]}})
    diagnostics.append(dict(id=id,max_identity_error=max(vals(z,"identity_error")),min_cell_rank=min(vals(z,"minrank")),
                          singular_cells=sum(vals(z,"singular")),flagged_cells=sum(vals(z,"flagged")),min_rel_gap=min(vals(z,"smallgap"))))
    if j in (2,7,12,16,20):
        for tab in (fresh,steps):tab.append(r"\addlinespace[3pt]")
    x=[tag]+[num(stats[k+"_avg"]["mean"]) for k in ["SIR","SAVE","DR","SIME","H","F","D"]]
    for k in ["DminusF","DminusH"]:
        t=stats[k]
        x.extend([pm(t),num(t["median"],4),t["positive"]])
    fresh.append(row(x))
    steps.append(row([tag]+[pm(stats[k]) for k in ["step1","step2","step3"]]+[num(stats["V_avg"]["mean"],4),pm(stats["VminusD"])]))
write("all_summaries.csv",summary)
write("diagnostics.csv",diagnostics)
keys=list(dict.fromkeys(k for z in index for k in z))
write("summary.csv",[{k:z.get(k,"") for k in keys} for z in index])
for tail,title in (("_avg","Alignment with the first rotated axis"),("_plane","Projection length on the first two rotated axes")):
    if m7:m7.append(r"\addlinespace[3pt]")
    m7.append(r"\multicolumn{8}{l}{\textit{"+title+r"}} \\")
    for id,z in controls.items():
        ct=float(z[0]["c"]); clean=int(z[0]["clean"]); sig=z[0]["signal"]=="TRUE"
        if (tail=="_avg" and ct==0 and clean==2) or (tail=="_plane" and clean==1):continue
        if ct and sig and (clean==1 or tail=="_plane"):m7.append(r"\addlinespace[3pt]")
        m7.append(row([fmt(ct,2),"All" if not ct else clean,"Signal" if sig else "Null"]+[pm(stat(vals(z,k+tail)),3) for k in ["SIME","H","F","D","V"]]))
for lab,tab in [("fresh",fresh),("steps",steps),("contamination",m7)]:
    rows="\n".join(tab)+"\n"
    Path("rows_"+lab+".tex").write_text(rows,encoding="utf-8")
    if len(sys.argv)>1:
        tex=Path(sys.argv[1]).read_text(encoding="utf-8")
        printed=tex.split(r"\label{tab:"+lab+"}",1)[1].split(r"\midrule",1)[1].split(r"\bottomrule",1)[0]
        assert printed.strip()==rows.strip(),lab+" rows differ"
print("Checks passed for 24 signal settings and 12 M7 designs.")
print("Earlier experiment: 14000 rows, 13000 after combining identical protection rules, 9500 seeds.")
print("Extended experiment: 18000 rows, 17000 after combining identical protection rules, 13500 seeds.")
print("Tables 1, 2, 3 contain",24*15+24*9+16*10,"numeric results.")
for z in diag:print(z)
print("Maximum new kernel-identity error",max(vals(new,"identity_error")))
print("M5 at (400,10), SIIE(5) minus DSIIE",stat(dif(signals["M5"],"S5_avg","D_avg")))
