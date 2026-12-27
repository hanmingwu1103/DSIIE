"""Check the public file digests, simulation contrasts and empirical tables. Standard library only."""
import csv
import hashlib
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def rows(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def same(x, y):
    assert math.isclose(float(x), float(y), rel_tol=1e-9, abs_tol=1e-10), (x, y)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O. The checks use Python assertions.")
    lines = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        p = (ROOT / name).resolve()
        if not p.is_relative_to(ROOT) or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Missing or altered file {name}")
    print("Verified", len(lines), "public file digests.")

    sim = rows("simulation/summary.csv")
    assert len({q["id"] for q in sim}) == len(sim) == 24
    for x in sim:
        for method in ("F", "H"):
            same(x["Dminus" + method + "_mean"], float(x["D_avg"]) - float(x[method + "_avg"]))
    stats = rows("simulation/all_summaries.csv")
    assert len(stats) == 666
    for x in stats:
        same(x["half"], 1.96 * float(x["mcse"]))
    for model, sign in (("M3_", -1), ("M5_", 1)):
        contrasts = [float(v["DminusF_mean"]) for v in sim if v["id"].startswith(model)]
        assert len(contrasts) == 4 and all(sign * d > 0 for d in contrasts)
    print("Checked 24 simulation settings and 666 term summaries.")

    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        ep = ROOT / "empirical"
        (out / "endpoints.csv").write_bytes((ep / "endpoints.csv").read_bytes())
        subprocess.run([sys.executable, str(ep / "tables.py")], cwd=out, check=True,
                       env=dict(os.environ, DSIIE_BASE=str(ROOT / "base")))
        for name, count in (("apps", 18), ("regdata", 18), ("regmeans", 36)):
            f = "table_" + name + ".csv"
            assert len(rows("empirical/" + f)) == count
            assert (out / f).read_text().splitlines() == (ep / f).read_text().splitlines(), f
    grouped = rows("empirical/grouped/contrasts.csv")
    assert len(grouped) == 12
    for x in grouped:
        for prefix in ("row_", "grouped_"):
            same(x[prefix + "diff"], float(x[prefix + "DSIIE"]) - float(x[prefix + "comparator"]))
        assert (float(x["row_diff"]) * float(x["grouped_diff"]) < 0) == (x["sign_change"] == "TRUE")
    assert sum(x["sign_change"] == "TRUE" for x in grouped) == 3
    for x in rows("empirical/cases/mussels_summary.csv"):
        same(x["mean"], float(x["SIR10"]) - float(x["SIR5"]))
    assert [float(x["angle"]) for x in rows("empirical/cases/summary.csv")] == [0, 22.5, 45]
    print("PASS. Rebuilt the empirical tables and checked the grouped and case summaries.")


if __name__ == "__main__":
    main()
