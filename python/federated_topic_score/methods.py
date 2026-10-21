import numpy as np
import pandas as pd

from .seeded_lda import fed_seeded_lda
from .topic_score import fed_topic_score, topic_score
from .utils import as_result_row


def fit_methods(
    dat,
    cfg,
    seed,
    single_site_indices=(0,),
    single_site_labels=None,
    include_pooled=True,
    include_fed=True,
    include_single=True,
    include_lda=None,
):
    K = dat["A"].shape[1]
    K0 = K + 3
    local_rank = cfg["local_rank"]
    if local_rank is None:
        local_rank = K + cfg["local_rank_extra"]
    include_lda = cfg["run_lda"] if include_lda is None else include_lda
    out = []

    if include_pooled:
        try:
            fit = topic_score(
                np.hstack(dat["sites_D"]), K, K0, m=20, seed=seed
            )
        except Exception as error:
            fit = error
        out.append(as_result_row("Pooled Topic-SCORE", fit, dat["A"]))

    if include_fed:
        try:
            fit = fed_topic_score(
                dat["sites_D"],
                K,
                K0,
                m=20,
                local_rank=local_rank,
                seed=seed,
            )
        except Exception as error:
            fit = error
        out.append(as_result_row("Federated Topic-SCORE", fit, dat["A"]))

    if include_single:
        if single_site_labels is None:
            single_site_labels = ["Single-site Topic-SCORE"] * len(
                single_site_indices
            )
        for i, label in zip(single_site_indices, single_site_labels):
            try:
                fit = topic_score(
                    dat["sites_D"][i], K, K0, m=20, seed=seed
                )
            except Exception as error:
                fit = error
            out.append(as_result_row(label, fit, dat["A"]))

    if include_lda:
        try:
            fit = fed_seeded_lda(
                dat["sites_D"],
                K,
                N=cfg["N_current"],
                top_terms=cfg["lda_top_terms"],
                local_max_iter=cfg["lda_local_max_iter"],
                seeded_max_iter=cfg["lda_seeded_max_iter"],
                seed_weight=cfg["lda_seed_weight"],
                seed=seed,
            )
        except Exception as error:
            fit = error
        out.append(as_result_row("Federated LDA", fit, dat["A"]))
    return pd.DataFrame(out)


def summarize_results(results):
    keys = ["experiment", "setting", "method", "p", "N", "skew_weight"]

    def summarize(group):
        dist = group.loc[
            (group.status == "ok") & np.isfinite(group.dist), "dist"
        ]
        return pd.Series(
            {
                "n_ok": len(dist),
                "median_dist": dist.median(),
                "lower": dist.quantile(0.25),
                "upper": dist.quantile(0.75),
            }
        )

    return (
        results.groupby(keys, dropna=False, sort=False)
        .apply(summarize, include_groups=False)
        .reset_index()
    )

