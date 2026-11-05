# Federated Topic-SCORE

R and Python simulation implementations accompanying **Communication-Efficient
Federated Learning of Latent Patient Representations from Multi-Institutional EHRs**.

## Contents

- `r/`: the existing R simulation supplement, including its original README,
  package installer, runner, and `R/` functions.
- `python/`: the existing Python simulation supplement, including its original
  README, pinned requirements, runner, and `federated_topic_score/` package.

The files inside `r/` and `python/` were copied without changes. Generated outputs,
Python caches, private patient records, manuscript drafts, and review correspondence
are not included. This repository contains synthetic simulation code; it does not
claim to reproduce analyses that require access to the restricted clinical data.

## R quick start

The original R README records R 4.4.1. From a terminal with Rscript available:

```sh
cd r
Rscript install_packages.R
Rscript run_simulations.R
```

The default is the pilot grid. In Windows PowerShell, use the full grid with:

```powershell
$env:SIM_MODE = "paper"
Rscript run_simulations.R
Remove-Item Env:SIM_MODE
```

See `r/README.md` for dependencies and other settings. Results go to `r/outputs/`.

## Python quick start on Windows

The original README lists Python 3.10-3.12 and records testing with Python 3.12.13.
The commands below assume Python 3.12 is installed and available through `py`:

```powershell
cd python
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run_simulations.py
```

For the full grid:

```powershell
$env:SIM_MODE = "paper"
.\.venv\Scripts\python.exe run_simulations.py
Remove-Item Env:SIM_MODE
```

See `python/README.md` for macOS/Linux instructions and other settings. Results go
to `python/outputs/`. Installation and simulations were not rerun when preparing
this upload copy.

## R and Python implementations

Both implementations compare Federated Topic-SCORE, pooled Topic-SCORE,
single-site Topic-SCORE, and a federated seeded-LDA baseline on synthetic data.
The R version uses R packages including `seededlda`; the Python version uses
scikit-learn for its LDA baseline.

## Associated paper

Zhiyu Yan, Shiao Liu, Rahul Mahajan, Anand Viswanathan, Christopher D. Anderson,
and Rui Duan. Communication-Efficient Federated Learning of Latent Patient
Representations from Multi-Institutional EHRs. NeurIPS 2026.
