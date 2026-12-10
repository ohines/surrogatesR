# Analysis of CTN data

The prerequisites for running the analysis are:

* The data file should exist, `data/harmonized_51_67_01312025_factored.rds`. Contact repo owner for info of how to get the data.
* The package `surrogatesR` should be installed (see directions in root `README.md`) as well as other standard packages (`dplyr`, `tibble`, `tidyr`, `ggplot2`, `ranger`, `arrow`).

The analysis is run from within the `paper_ctn` directory via `analyse.R`.
Results are written to `results`, with separate scripts for plotting.
For example, from the command line one can run:

```bash
cd paper_ctn
Rscript analyse.R --problem=comp_score_1surr
Rscript plot_results_forest.R
```

The arguments for `analyse.R` are described at the top of that script.
