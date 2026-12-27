"""Read-only comparison of archived SIME versions and recorded failures."""
from pathlib import Path
import hashlib, os, csv, sys
base = Path(sys.argv[1] if len(sys.argv)>1 else os.environ["DSIIE_CURRENT"])
root = base / "integration_work/author_revision"
now = (root/"methods_v8.R").read_bytes()
L = now.splitlines(keepends=True)
old = b"".join(L[:71]+L[79:])
for x, target in [(old,"6c3efcf8f05d45a615e2cef6f63f91c5"),(now,"5b914c84dc347a68904be94ef3cb2019")]:
    assert hashlib.md5(x).hexdigest() == target
    print("Implementation identifier (MD5)",target)
print("Changes in lines 72-79, after the original subgradient test")
print(b"".join(L[71:79]).decode("utf8"))
q=root/"realdata"
for file,expected in [("run_apps_v8.log",143),("run_apps_v8_Mussels.log",0)]:
    done=[s for s in (q/file).read_text(encoding="utf-8-sig",errors="replace").splitlines() if "failed method-splits" in s]
    print(file,done[-1])
    assert f", {expected} failed method-splits" in done[-1]
failures=[r for r in csv.DictReader((q/"tuning_failures_v8.csv").open(encoding="utf-8-sig")) if int(r["failed_splits"])>0]
print("Final failures",[(r['dataset'],r['method'],r['failed_splits']) for r in failures])
assert len(failures)==1 and failures[0]["dataset"]=="RD14" and int(failures[0]["failed_splits"])==79
print("The original count decreased by",143-79,"after the mussel series was rerun.")
