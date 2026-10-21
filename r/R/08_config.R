make_config <- function(mode = "pilot", run_lda = TRUE) {
  cfg <- list(
    mode = mode,
    run_lda = run_lda,
    p = 1000,
    K = 5,
    M = 5,
    n_site = 200,
    N = 2000,
    m_p_divisor = 100,
    local_rank = NULL,
    local_rank_extra = 3,
    pure_per_topic = 2,
    concentration = 10,
    lda_top_terms = 20,
    lda_local_max_iter = 500,
    lda_seeded_max_iter = 500,
    lda_seed_weight = 0.05,
    base_seed = 20260505
  )

  if (mode == "paper") {
    return(utils::modifyList(cfg, list(
      B = 30,
      p_seq = c(100, 500, 1000, 2000, 4000),
      n_total_seq = c(500, 1000, 2000, 5000, 10000),
      N_seq = c(500, 1000, 2000, 5000, 10000),
      K_seq = c(3, 5, 8),
      m_p_seq = c(1000 / 500, 1000 / 200, 1000 / 100, 1000 / 50, 1000 / 10),
      delta_p_seq = c(1 / (10 * 1000), 1 / (5 * 1000), 1 / 1000, 5 / 1000, 10 / 1000),
      pure_seq = c(0, 1000 / 1000, 1000 / 500, 1000 / 200, 1000 / 100, 1000 / 50, 1000 / 10) + 1,
      first_site_prop_seq = c(0.1, 0.2, 0.3, 0.4, 0.5),
      nsite_seq = c(2, 5, 15, 20, 25, 30),
      nsite_p_seq = c(100, 500, 1000, 2000, 4000),
      skew_weight_seq = c(0.01, 0.05, 0.1, 0.2, 0.5, 0.7, 0.9),
      skew_prop_seq = c(0.01, 0.05, 0.1, 0.2, 0.5, 0.7, 0.9)
    )))
  }

  utils::modifyList(cfg, list(
    mode = "pilot",
    B = 2,
    p = 300,
    K = 3,
    M = 3,
    n_site = 60,
    N = 300,
    m_p_divisor = 60,
    pure_per_topic = 1,
    p_seq = c(200, 300),
    n_total_seq = c(180, 300),
    N_seq = c(200, 300),
    K_seq = c(3, 5),
    m_p_seq = c(2, 5),
    delta_p_seq = c(1 / 600, 1 / 300),
    pure_seq = c(1, 3),
    first_site_prop_seq = c(0.2, 0.5),
    nsite_seq = c(2, 3),
    nsite_p_seq = c(200, 300),
    skew_weight_seq = c(0.3, 0.8),
    skew_prop_seq = c(0.3, 0.8),
    concentration = 8,
    lda_top_terms = 10,
    lda_local_max_iter = 100,
    lda_seeded_max_iter = 100
  ))
}
