# Reproducing the DSIIE analyses

## Check the distributed summaries

Run `python analysis/run_checks.py` at the repository root. The recommended interpreter is Python 3.12 with assertions enabled. The command checks [SHA256SUMS.txt](SHA256SUMS.txt), recalculates paired mean differences and Monte Carlo half-widths, rebuilds Tables 4, D1 (diagnostic columns) and D2 from aggregate CSVs, and checks grouped and case results. It uses a temporary directory, needs no external packages and makes no network requests. This is an internal consistency check. Re-estimation requires the inputs below.

## Refit from the original inputs

The fixed inputs are the [current directory at commit 98280f8](https://github.com/hanmingwu1103/DSIIE/tree/98280f845bb07a7b1029c1441555434beb6e9411/current). A checkout of the main branch also contains these files. If you downloaded only the release, retrieve the original inputs separately. For example, from the extracted release root run the following commands.

```sh
git clone --no-checkout https://github.com/hanmingwu1103/DSIIE.git ../DSIIE-inputs
git -c core.autocrlf=false -C ../DSIIE-inputs restore --source=98280f845bb07a7b1029c1441555434beb6e9411 --worktree -- current
```

Use a short path and preserve file bytes. The driver checks the pinned manifest and all 243 inputs before fitting. The reference environment was Windows x64, R 4.6.1 with MASS 7.3-65, dr 3.0.11 and MAVE 1.3.12, Python 3.12 with NumPy 2.3.5, and one numerical thread per worker. The plots use Cairo and Arial. Put Rscript on PATH or set `RSCRIPT` to its absolute path. Set `R_LIBS_USER` if your R library is in a custom location.

```sh
python analysis/refit.py simulation ../DSIIE-inputs/current ../DSIIE-sim --workers 4
python analysis/refit.py empirical ../DSIIE-inputs/current ../DSIIE-apps --workers 4
```

If working from a full checkout of main, replace `../DSIIE-inputs/current` with `current`. The alternative phase `all` runs both analyses sequentially in one new directory. Choose 1–8 workers. Each command requires a separate empty output directory and may take considerable time. The driver copies scripts, creates local intermediate records and compares recalculated summaries against the distributed files. It leaves its output in place for inspection. Keep those generated directories outside the repository.

The refits target the revised analyses. They reuse the original archived comparator fits as specified in the protocols. The [input version guide](https://github.com/hanmingwu1103/DSIIE/blob/98280f845bb07a7b1029c1441555434beb6e9411/current/README.md) documents the earlier eight-method study. No manuscript source is needed.

## Results by question

| Question | Scripts and aggregate results |
| --- | --- |
| What holds at population level? | Run `Rscript --vanilla analysis/base/theory/check_theory.R` and `Rscript --vanilla analysis/base/theory/M7_widths.R`. The optional historical comparison in `DSIIE_SJS_Audit_checks.R` needs a separate predecessor implementation. It is outside the refit driver. |
| How does resolution affect recovery? | [Original paired design](base/simulation/protocol.md), [M3 and M5 follow-up](simulation/protocol.md), [24 settings](simulation/summary.csv), [M2 mechanism](simulation/m2_counts.csv) and [M5 sensitivity](base/simulation/m5_sensitivity_summary.csv). The base run uses 6,250 archived-seed fits and 14,000 follow-up rows with shared controls and seeds. The extension adds 4,000 paired samples and examines 1,000 existing M2 samples. |
| How does prediction change? | [Matched comparisons](empirical/table_apps.csv), [grid boundaries and tied cuts](empirical/table_regdata.csv), [mean errors and ranks](empirical/table_regmeans.csv), [fit status](base/empirical/fold_status.csv) and [slice sensitivity](base/empirical/slice_sensitivity.csv). |
| What changes when entire predictor groups are held out? | [Protocol](empirical/grouped/protocol.md) and [contrasts](empirical/grouped/contrasts.csv) for RD07, RD10 and RD20. A sign change alone cannot establish leakage. |
| How sensitive are the examples? | [Plasma and real estate](empirical/medians.csv), [Yacht rotations](empirical/cases/summary.csv), [Mussels contrasts](empirical/cases/mussels_summary.csv) and [other perturbations](base/case/sensitivity_summary.csv). |

## Interpretation and numerical limits

In the simulations, D denotes DSIIE, H denotes coarse SIIE and F denotes fine SIIE. The suffix `q` in a design identifier gives the ratio of fine-cell size to predictor dimension. The half-width is 1.96 times the paired Monte Carlo standard error. Win counts refer to strict improvements. In the empirical tables, SIIE2 denotes fine SIIE. Differences subtract the comparator from DSIIE. A negative prediction difference favours DSIIE. Missing scores reflect unavailable fits. For example, 79 of the 100 Yacht outer fits failed for csMAVE.

A fresh Yacht run captures the local eigensolver's bases before applying the three rotations. It can replay that local capture. Tied positive eigenvalues permit other equally valid bases. Results and strict comparison checks can differ across numerical libraries. The published rotation means describe the reference environment. The distribution contains no stored bases, row-level predictions, fold maps or replication-level records.
