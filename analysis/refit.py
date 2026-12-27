"""Refit the revised analyses in an empty directory, using the original public inputs."""
import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def compare(actual, reference):
    def read(path):
        with path.open(encoding="utf-8-sig", newline="") as f:
            return list(csv.reader(f))

    x, y = read(actual), read(reference)
    assert x[0] == y[0] and len(x) == len(y), reference
    for n, (row, expected) in enumerate(zip(x, y, strict=True), 1):
        for j, (v, w) in enumerate(zip(row, expected, strict=True)):
            if v == w:
                continue
            try:
                near = math.isclose(float(v), float(w), rel_tol=1e-7, abs_tol=1e-8)
            except ValueError:
                near = False
            if not near:
                raise ValueError(f"{reference.name} row {n} column {x[0][j]} got {v}, expected {w}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("phase", choices=["simulation", "empirical", "all"])
    ap.add_argument("current", type=Path, help="Original public current directory")
    ap.add_argument("output", type=Path, help="New or empty directory outside analysis")
    ap.add_argument("--workers", type=int, choices=range(1, 9), default=4)
    args = ap.parse_args()
    if not __debug__:
        ap.error("Python assertions must be enabled")
    cc, out = args.current.resolve(), args.output.resolve()
    if not (cc / "MANIFEST.sha256").is_file():
        ap.error("Specify the original current directory")
    if out.is_relative_to(ROOT) or out.is_relative_to(cc) or (out.exists() and (not out.is_dir() or any(out.iterdir()))):
        ap.error("Choose a separate empty output directory")
    rs = os.environ.get("RSCRIPT") or shutil.which("Rscript")
    if not rs:
        ap.error("Set RSCRIPT to the Rscript executable or add it to PATH")
    py, workers = sys.executable, str(args.workers)
    b = out / "base"
    os.environ.update(DSIIE_CURRENT=str(cc), DSIIE_ROOT=str(cc), DSIIE_BASE=str(b),
                      CASE_WORKERS=workers, RSCRIPT=rs, R_EXEC=rs, OPENBLAS_NUM_THREADS="1",
                      OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    if os.name == "nt":
        os.environ["LC_ALL"] = "English_United States.utf8"

    def run(folder, *cmd):
        print(folder.name, *cmd[1:], flush=True)
        subprocess.run(cmd, cwd=folder, check=True)

    def R(folder, script, *extra):
        run(folder, rs, "--vanilla", script + ".R", *extra)

    def check(path, target=None):
        refs = sorted((ROOT / path).glob("*.csv"))
        assert refs
        for ref in refs:
            compare((target or (out / path)) / ref.name, ref)
        print(f"Matched {len(refs)} aggregate files in {path}", flush=True)

    run(ROOT, py, "run_checks.py")
    run(ROOT / "base/empirical", py, "check_inputs.py")
    for folder in ["base/case", "base/theory", "base/simulation", "base/empirical",
                   "simulation", "empirical", "empirical/grouped", "empirical/cases"]:
        (out / folder).mkdir(exist_ok=True, parents=True)
        for f in (ROOT / folder).iterdir():
            if f.suffix in (".R", ".py") or f.name == "protocol.md":
                shutil.copyfile(f, out / folder / f.name)
    R(b / "theory", "check_theory")
    R(b / "theory", "M7_widths")
    run(b / "theory", py, "sime_history.py", cc)

    if args.phase in ("all", "simulation"):
        sim = b / "simulation"
        R(sim, "run", cc, workers)
        for step in ["summarize", "tables", "m1", "m2", "m5"]:
            R(sim, step, cc)
        R(out / "simulation", "run", workers)
        run(out / "simulation", py, "summarize.py")
        check("base/simulation")
        check("simulation")

    if args.phase in ("all", "empirical"):
        run(b / "empirical", py, "reproduce.py", workers)
        case = b / "case"
        for step in ["case_profiles", "plot_cases", "tied_responses"]:
            R(case, step)
        run(case, py, "prepare_cases.py")
        run(case, py, "predict_cases.py")
        R(case, "summary")
        emp = out / "empirical"
        R(emp, "diagnostics")
        run(emp, py, "tables.py")
        run(emp / "grouped", py, "fit.py", workers)
        R(emp / "grouped", "verify")
        # Build eigenbases locally. Results in tied eigenspaces can vary across platforms.
        cases = emp / "cases"
        R(cases, "yacht", "capture")
        run(cases, py, "yacht.py", "record")
        R(cases, "widths", "record")
        R(cases, "mussels", "record")
        run(cases, py, "verify.py", "record")
        for path in ["base/empirical", "base/case", "empirical", "empirical/grouped"]:
            check(path)
        check("empirical/cases", cases / "record")
    print("PASS", args.phase, "refit. Local working files are in", out)


if __name__ == "__main__":
    main()
