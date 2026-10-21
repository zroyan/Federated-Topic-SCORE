# Simulation code supplement

This folder contains the R code used to reproduce the simulation experiments comparing Federated Topic-SCORE, pooled Topic-SCORE, single-site Topic-SCORE, and a federated seeded-LDA baseline.

The code is organized as:

- `run_simulations.R`: main entry point.
- `R/01_utils.R`: shared utilities and permutation-aligned L1 error.
- `R/02_vertex_hunting.R`: vertex hunting used by Topic-SCORE.
- `R/03_topic_score.R`: pooled, single-site, and federated Topic-SCORE. Federated sites upload a local rank `local_rank` projector; by default this is `K + 3`, and the server extracts the final rank `K`.
- `R/04_data_generation.R`: homogeneous and heterogeneous synthetic data.
- `R/05_seeded_lda.R`: federated seeded-LDA baseline.
- `R/06_methods.R`: method wrappers and result summaries.
- `R/07_plots.R`: figure generation.
- `R/08_config.R`: pilot and paper simulation grids.
- `R/09_experiments.R`: experiment loops.

## Packages

The code was built with R 4.4.1. Required packages are `rARPACK`, `quadprog`, `combinat`, `dplyr`, `ggplot2`, `patchwork`, `Matrix`, `quanteda`, and `seededlda`.

To install missing packages:

```r
source("install_packages.R")
```

## Running

From this folder, run a small pilot:

```bash
Rscript run_simulations.R
```

Run the full paper grid:

```bash
SIM_MODE=paper Rscript run_simulations.R
```

Run without the seeded-LDA baseline:

```bash
RUN_LDA=false Rscript run_simulations.R
```

Use local upload rank \(L=K\) for Federated Topic-SCORE:

```bash
LOCAL_RANK_EXTRA=0 Rscript run_simulations.R
```

Run selected experiments:

```bash
SIM_EXPERIMENTS=homogeneous_p,heterogeneous_one_site_skew Rscript run_simulations.R
```

Outputs are written to `outputs/`: raw results, summarized results, an RDS object, main simulation figures, and appendix simulation figures.

The default random seed is `20260505`; experiment-specific seeds are deterministic offsets from this value.
