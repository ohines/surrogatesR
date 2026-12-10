# Analysis of CTN data

The prerequisites for running the analysis are:

* The data file should exist, `data/ctn/harmonized_51_67_01312025_factored.rds`.
* The package `surrogatesR` should be installed (see directions in root `README.md`).

The analysis is run from within the `paper_ctn` directory via `analyse.R`.
Results are written to `paper_ctn`, with spearate scripts for plotting.
For example, from the command line one can run:

```bash
cd paper_ctn
Rscript analyse.R --problem=comp_score_1surr
Rscript plot_results_forest.R
```

The arguments for `analyse.R` are described at the top of that script.
