# DSIIE

**Dispersion-based sliced inverse interval estimation for sufficient dimension reduction**  
Yi-Fan Chen and [Han-Ming Wu](https://orcid.org/0000-0001-9464-3127)

DSIIE fits an oriented box to each cell within a response slice and compares the means and covariances of the resulting mixtures across slices. This repository provides R and Python research code for studying how the choice of resolution affects subspace recovery and prediction.

## Start with the revised analysis

[Analysis guide](analysis/README.md) · [Simulation summaries](analysis/simulation/summary.csv) · [Prediction results](analysis/empirical/table_apps.csv) · [Grouped validation](analysis/empirical/grouped/contrasts.csv)

The **v1.0.0** distribution contains code, documentation and 32 aggregate CSV tables. Run the following command from the top of the distribution with Python 3.12. The checks use the standard library and require no download.

```sh
python analysis/run_checks.py
```

This verifies the analysis file digests, checks simulation contrasts, rebuilds the three empirical tables from aggregate inputs and checks the grouped and case summaries. The [refit instructions](analysis/README.md#refit-from-the-original-inputs) explain how to generate intermediate records locally using the original public inputs.

## Reading the results

- **Recovery.** Larger values are better. Compare DSIIE with SIIE at the same coarse resolution and with SIIE at the same fine resolution. At matched fine resolution, mean recovery decreased in all four additional M3 settings and increased in all four M5 settings. These are simulation averages. The [reported uncertainty](analysis/simulation/all_summaries.csv) matters, particularly in the smaller designs.
- **Prediction.** Smaller normalized root mean squared errors are better. Across 18 datasets, DSIIE had lower mean error than fine-resolution SIIE on 9 datasets with the primary grid and 6 with the wider grid. Holding out entire predictor groups changes the prediction target. Three of 12 mean contrasts changed sign in that sensitivity analysis.
- **Tied eigenvalues.** A solver can choose different directions within a tied eigenspace. The [Yacht results](analysis/empirical/cases/summary.csv) report the effect of rotating those directions. A fresh run computes its own directions locally.

## Versions and attribution

| Version | Purpose |
| --- | --- |
| [v1.0.0](https://github.com/hanmingwu1103/DSIIE/releases/tag/v1.0.0) | Revised analysis, including matched-resolution simulations, nested prediction and case diagnostics |
| [98280f8](https://github.com/hanmingwu1103/DSIIE/tree/98280f845bb07a7b1029c1441555434beb6e9411/current) | Fixed input version `DSIIE-analysis-R2-20261024-public1` containing the original estimators and data used by the refit scripts |
| [432135f](https://github.com/hanmingwu1103/DSIIE/tree/432135f) | Original eight-method comparison and its documentation |

The versioned distribution excludes observation-level predictions, validation assignments, individual simulation records and stored eigenbases. The earlier public inputs remain available at the pinned commit. A full Git clone also contains those earlier materials.

The code is licensed under [GPL version 2 or later](LICENSE). The data retain their original licences. Please cite the original providers listed in the [analysis input register](https://github.com/hanmingwu1103/DSIIE/blob/98280f845bb07a7b1029c1441555434beb6e9411/current/data/analysis_ready/sources.csv) and [processed data register](https://github.com/hanmingwu1103/DSIIE/blob/98280f845bb07a7b1029c1441555434beb6e9411/current/data/sources.csv).

## Citing the software

Chen, Y.-F., & Wu, H.-M. (2026). *DSIIE: Dispersion-based sliced inverse interval estimation for sufficient dimension reduction* (Version 1.0.0) [Computer software]. [GitHub](https://github.com/hanmingwu1103/DSIIE/releases/tag/v1.0.0).

Please use **Yi-Fan Chen** for the first author when citing this work, including the archived releases. The original files are preserved so that their published checksums remain valid. Machine-readable citation details are available in [CITATION.cff](CITATION.cff).
