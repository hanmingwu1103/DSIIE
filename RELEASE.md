## DSIIE v1.0.0

Research code for *Dispersion-based sliced inverse interval estimation for sufficient dimension reduction* by Yvonne Chen and Han-Ming Wu.

- Compare aggregation and fine slicing at matched resolution, including 4,000 additional paired M3 and M5 samples.
- Inspect predictive performance across 18 datasets, grouped validation on three datasets, and sensitivity to tuning grids and tied directions.
- Verify 32 aggregate CSV files and the analysis scripts with the bundled SHA-256 manifest.

Extract the source archive and run `python analysis/run_checks.py` from its root with Python 3.12. The check uses only the standard library. The [analysis guide](https://github.com/hanmingwu1103/DSIIE/blob/v1.0.0/analysis/README.md) explains the optional R and Python refits using the [original public inputs](https://github.com/hanmingwu1103/DSIIE/tree/98280f845bb07a7b1029c1441555434beb6e9411/current).

The release contains code, documentation and aggregate results only. Individual predictions, validation assignments, simulation records and stored eigenbases are excluded. In tied eigenspaces, freshly computed directions and predictions may vary across numerical libraries.
