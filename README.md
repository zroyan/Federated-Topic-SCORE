# Federated Topic-SCORE

R and Python simulation implementations accompanying **Communication-Efficient
Federated Learning of Latent Patient Representations from Multi-Institutional EHRs**.

Both implementations compare Federated Topic-SCORE, pooled Topic-SCORE,
single-site Topic-SCORE, and a federated LDA baseline on synthetic data.
The R version uses R packages including `seededlda`; the Python version uses
scikit-learn for its LDA baseline.

- `r/`: the existing R simulation supplement, including its own README,
  package installer, runner, and `R/` functions.
- `python/`: the existing Python simulation supplement, including its own
  README, pinned requirements, runner, and `federated_topic_score/` package.


## Paper

Zhiyu Yan, Shiao Liu, Rahul Mahajan, Anand Viswanathan, Christopher D. Anderson,
and Rui Duan. Communication-Efficient Federated Learning of Latent Patient
Representations from Multi-Institutional EHRs. NeurIPS 2026.
