import numpy as np
import pandas as pd

from .data_generation import (
    all_sites_skewed,
    homogeneous_sites,
    one_skewed_site,
)
from .methods import fit_methods
from .utils import (
    balanced_sizes,
    first_site_prop_sizes,
    safe_anchor_count,
)


site1_label = "Single-site Topic-SCORE\n(Site 1: 1 topic unbalanced)"
site2_label = (
    "Single-site Topic-SCORE\n"
    "(Site 2: balanced for Scenarios 1, 2;\n"
    "1 different topic unbalanced for Scenarios 3, 4)"
)


def add_meta(res, experiment, setting, replicate, p, N, skew_weight=np.nan):
    res = res.copy()
    res["experiment"] = experiment
    res["setting"] = str(setting)
    res["replicate"] = replicate
    res["p"] = p
    res["N"] = N
    res["skew_weight"] = skew_weight
    return res


def run_homogeneous_p(cfg):
    rows = []
    for j, p in enumerate(cfg["p_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 10000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            dat = homogeneous_sites(
                p,
                cfg["K"],
                np.repeat(cfg["n_site"], cfg["M"]),
                cfg["N"],
                safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                1 / p,
                cfg["pure_per_topic"],
                seed,
            )
            rows.append(
                add_meta(
                    fit_methods(dat, local, seed),
                    "homogeneous_p",
                    p,
                    b,
                    p,
                    cfg["N"],
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_homogeneous_n(cfg):
    rows = []
    p = cfg["p"]
    for j, n_total in enumerate(cfg["n_total_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 25000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            dat = homogeneous_sites(
                p,
                cfg["K"],
                balanced_sizes(n_total, cfg["M"]),
                cfg["N"],
                safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                1 / p,
                cfg["pure_per_topic"],
                seed,
            )
            rows.append(
                add_meta(
                    fit_methods(dat, local, seed),
                    "homogeneous_n",
                    n_total,
                    b,
                    p,
                    cfg["N"],
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_homogeneous_N(cfg):
    rows = []
    p = cfg["p"]
    for j, N in enumerate(cfg["N_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 20000 + 100 * j + b
            local = cfg | {"N_current": N}
            dat = homogeneous_sites(
                p,
                cfg["K"],
                np.repeat(cfg["n_site"], cfg["M"]),
                N,
                safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                1 / p,
                cfg["pure_per_topic"],
                seed,
            )
            rows.append(
                add_meta(
                    fit_methods(dat, local, seed),
                    "homogeneous_N",
                    N,
                    b,
                    p,
                    N,
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_homogeneous_m_p(cfg):
    rows = []
    p = cfg["p"]
    for j, m_p in enumerate(cfg["m_p_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 29000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            anchor_n = max(1, min(round(m_p), (p - 1) // cfg["K"]))
            dat = homogeneous_sites(
                p,
                cfg["K"],
                np.repeat(cfg["n_site"], cfg["M"]),
                cfg["N"],
                anchor_n,
                1 / p,
                cfg["pure_per_topic"],
                seed,
            )
            rows.append(
                add_meta(
                    fit_methods(dat, local, seed),
                    "homogeneous_m_p",
                    m_p,
                    b,
                    p,
                    cfg["N"],
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_homogeneous_delta_p(cfg):
    rows = []
    p = cfg["p"]
    for j, delta_p in enumerate(cfg["delta_p_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 31000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            dat = homogeneous_sites(
                p,
                cfg["K"],
                np.repeat(cfg["n_site"], cfg["M"]),
                cfg["N"],
                safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                delta_p,
                cfg["pure_per_topic"],
                seed,
            )
            rows.append(
                add_meta(
                    fit_methods(dat, local, seed),
                    "homogeneous_delta_p",
                    delta_p,
                    b,
                    p,
                    cfg["N"],
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_homogeneous_pure(cfg):
    rows = []
    p = cfg["p"]
    for j, pure_n in enumerate(cfg["pure_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 32000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            pure_by_site = balanced_sizes(round(pure_n), cfg["M"])
            dat = homogeneous_sites(
                p,
                cfg["K"],
                np.repeat(cfg["n_site"], cfg["M"]),
                cfg["N"],
                safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                1 / p,
                pure_by_site,
                seed,
            )
            rows.append(
                add_meta(
                    fit_methods(dat, local, seed),
                    "homogeneous_m_n",
                    pure_n,
                    b,
                    p,
                    cfg["N"],
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_homogeneous_K(cfg):
    rows = []
    p = cfg["p"]
    for j, K in enumerate(cfg["K_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 28000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            dat = homogeneous_sites(
                p,
                K,
                np.repeat(cfg["n_site"], cfg["M"]),
                cfg["N"],
                safe_anchor_count(p, K, cfg["m_p_divisor"]),
                1 / p,
                cfg["pure_per_topic"],
                seed,
            )
            rows.append(
                add_meta(
                    fit_methods(dat, local, seed),
                    "homogeneous_K",
                    K,
                    b,
                    p,
                    cfg["N"],
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_first_site_prop(cfg):
    rows = []
    p = cfg["p"]
    n_total = cfg["M"] * cfg["n_site"]
    for j, prop in enumerate(cfg["first_site_prop_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 27000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            dat = homogeneous_sites(
                p,
                cfg["K"],
                first_site_prop_sizes(n_total, cfg["M"], prop),
                cfg["N"],
                safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                1 / p,
                cfg["pure_per_topic"],
                seed,
            )
            rows.append(
                add_meta(
                    fit_methods(dat, local, seed),
                    "homogeneous_first_site_prop",
                    prop,
                    b,
                    p,
                    cfg["N"],
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_nsite_scaling(cfg):
    rows = []
    for jp, p in enumerate(cfg["nsite_p_seq"], 1):
        for jm, M in enumerate(cfg["nsite_seq"], 1):
            for b in range(1, cfg["B"] + 1):
                seed = cfg["base_seed"] + 40000 + 1000 * jp + 100 * jm + b
                local = cfg | {"N_current": cfg["N"]}
                dat = homogeneous_sites(
                    p,
                    cfg["K"],
                    np.repeat(cfg["n_site"], M),
                    cfg["N"],
                    safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                    1 / p,
                    cfg["pure_per_topic"],
                    seed,
                )
                fit = fit_methods(
                    dat,
                    local,
                    seed,
                    include_pooled=False,
                    include_single=False,
                    include_lda=False,
                )
                rows.append(
                    add_meta(
                        fit,
                        "nsite_scaling",
                        M,
                        b,
                        p,
                        cfg["N"],
                    )
                )
    return pd.concat(rows, ignore_index=True)


def run_one_site_skew(cfg):
    rows = []
    p = cfg["p"]
    for j, skew in enumerate(cfg["skew_weight_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 30000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            dat = one_skewed_site(
                p,
                cfg["K"],
                cfg["M"],
                cfg["n_site"],
                cfg["N"],
                safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                1 / p,
                skew,
                1,
                concentration=cfg["concentration"],
                seed=seed,
            )
            fit = fit_methods(
                dat, local, seed, (0, 1), (site1_label, site2_label)
            )
            rows.append(
                add_meta(
                    fit,
                    "heterogeneous_one_site_skew",
                    skew,
                    b,
                    p,
                    cfg["N"],
                    skew,
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_one_site_prop(cfg):
    rows = []
    p = cfg["p"]
    for j, prop in enumerate(cfg["skew_prop_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 33000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            dat = one_skewed_site(
                p,
                cfg["K"],
                cfg["M"],
                cfg["n_site"],
                cfg["N"],
                safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                1 / p,
                0.9,
                prop,
                concentration=cfg["concentration"],
                seed=seed,
            )
            fit = fit_methods(
                dat, local, seed, (0, 1), (site1_label, site2_label)
            )
            rows.append(
                add_meta(
                    fit,
                    "heterogeneous_one_site_prop",
                    prop,
                    b,
                    p,
                    cfg["N"],
                    0.9,
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_all_sites_skew(cfg):
    rows = []
    p = cfg["p"]
    for j, skew in enumerate(cfg["skew_weight_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 34000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            dat = all_sites_skewed(
                p,
                cfg["K"],
                cfg["M"],
                cfg["n_site"],
                cfg["N"],
                safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                1 / p,
                skew,
                1,
                cfg["concentration"],
                seed,
            )
            fit = fit_methods(
                dat, local, seed, (0, 1), (site1_label, site2_label)
            )
            rows.append(
                add_meta(
                    fit,
                    "heterogeneous_all_sites_skew",
                    skew,
                    b,
                    p,
                    cfg["N"],
                    skew,
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_all_sites_prop(cfg):
    rows = []
    p = cfg["p"]
    for j, prop in enumerate(cfg["skew_prop_seq"], 1):
        for b in range(1, cfg["B"] + 1):
            seed = cfg["base_seed"] + 35000 + 100 * j + b
            local = cfg | {"N_current": cfg["N"]}
            dat = all_sites_skewed(
                p,
                cfg["K"],
                cfg["M"],
                cfg["n_site"],
                cfg["N"],
                safe_anchor_count(p, cfg["K"], cfg["m_p_divisor"]),
                1 / p,
                0.9,
                prop,
                cfg["concentration"],
                seed,
            )
            fit = fit_methods(
                dat, local, seed, (0, 1), (site1_label, site2_label)
            )
            rows.append(
                add_meta(
                    fit,
                    "heterogeneous_all_sites_prop",
                    prop,
                    b,
                    p,
                    cfg["N"],
                    0.9,
                )
            )
    return pd.concat(rows, ignore_index=True)


def run_experiments(cfg, experiments="all"):
    runners = {
        "homogeneous_p": run_homogeneous_p,
        "homogeneous_n": run_homogeneous_n,
        "homogeneous_N": run_homogeneous_N,
        "homogeneous_m_p": run_homogeneous_m_p,
        "homogeneous_delta_p": run_homogeneous_delta_p,
        "homogeneous_m_n": run_homogeneous_pure,
        "homogeneous_K": run_homogeneous_K,
        "homogeneous_first_site_prop": run_first_site_prop,
        "nsite_scaling": run_nsite_scaling,
        "heterogeneous_one_site_skew": run_one_site_skew,
        "heterogeneous_one_site_prop": run_one_site_prop,
        "heterogeneous_all_sites_skew": run_all_sites_skew,
        "heterogeneous_all_sites_prop": run_all_sites_prop,
    }
    if experiments == "all":
        experiments = list(runners)
    rows = []
    for name in experiments:
        print(f"Running {name}", flush=True)
        rows.append(runners[name](cfg))
    return pd.concat(rows, ignore_index=True)

