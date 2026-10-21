def make_config(mode="pilot", run_lda=True):
    cfg = {
        "mode": mode,
        "run_lda": run_lda,
        "p": 1000,
        "K": 5,
        "M": 5,
        "n_site": 200,
        "N": 2000,
        "m_p_divisor": 100,
        "local_rank": None,
        "local_rank_extra": 3,
        "pure_per_topic": 2,
        "concentration": 10,
        "lda_top_terms": 20,
        "lda_local_max_iter": 500,
        "lda_seeded_max_iter": 500,
        "lda_seed_weight": 0.05,
        "base_seed": 20260505,
    }

    if mode == "paper":
        cfg.update(
            {
                "B": 30,
                "p_seq": [100, 500, 1000, 2000, 4000],
                "n_total_seq": [500, 1000, 2000, 5000, 10000],
                "N_seq": [500, 1000, 2000, 5000, 10000],
                "K_seq": [3, 5, 8],
                "m_p_seq": [1000 / 500, 1000 / 200, 1000 / 100, 1000 / 50, 1000 / 10],
                "delta_p_seq": [1 / 10000, 1 / 5000, 1 / 1000, 5 / 1000, 10 / 1000],
                "pure_seq": [1, 2, 3, 6, 11, 21, 101],
                "first_site_prop_seq": [0.1, 0.2, 0.3, 0.4, 0.5],
                "nsite_seq": [2, 5, 15, 20, 25, 30],
                "nsite_p_seq": [100, 500, 1000, 2000, 4000],
                "skew_weight_seq": [0.01, 0.05, 0.1, 0.2, 0.5, 0.7, 0.9],
                "skew_prop_seq": [0.01, 0.05, 0.1, 0.2, 0.5, 0.7, 0.9],
            }
        )
        return cfg

    cfg.update(
        {
            "mode": "pilot",
            "B": 2,
            "p": 300,
            "K": 3,
            "M": 3,
            "n_site": 60,
            "N": 300,
            "m_p_divisor": 60,
            "pure_per_topic": 1,
            "p_seq": [200, 300],
            "n_total_seq": [180, 300],
            "N_seq": [200, 300],
            "K_seq": [3, 5],
            "m_p_seq": [2, 5],
            "delta_p_seq": [1 / 600, 1 / 300],
            "pure_seq": [1, 3],
            "first_site_prop_seq": [0.2, 0.5],
            "nsite_seq": [2, 3],
            "nsite_p_seq": [200, 300],
            "skew_weight_seq": [0.3, 0.8],
            "skew_prop_seq": [0.3, 0.8],
            "concentration": 8,
            "lda_top_terms": 10,
            "lda_local_max_iter": 100,
            "lda_seeded_max_iter": 100,
        }
    )
    return cfg

