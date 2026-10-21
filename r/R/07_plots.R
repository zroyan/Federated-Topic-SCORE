method_colors <- c(
  "Federated Topic-SCORE" = "#F8766D",
  "Federated LDA" = "#A3A500",
  "Pooled Topic-SCORE" = "#00BF7D",
  "Single-site Topic-SCORE" = "#C77CFF",
  "Single-site Topic-SCORE\n(Site 1: 1 topic unbalanced)" = "#00B0F6",
  "Single-site Topic-SCORE\n(Site 2: balanced for Scenarios 1, 2;\n1 different topic unbalanced for Scenarios 3, 4)" = "#E76BF3",
  "Single-site Topic-SCORE\n(Site 2: balanced)" = "#E76BF3"
)

method_levels <- names(method_colors)

panel_method_plot <- function(summary_results, exp_name, x_label, method_label_map = NULL) {
  df <- summary_results |>
    dplyr::filter(experiment == exp_name) |>
    dplyr::mutate(method = as.character(method))
  if (!is.null(method_label_map)) {
    for (old in names(method_label_map)) {
      df$method[df$method == old] <- method_label_map[[old]]
    }
  }
  df <- df |>
    dplyr::mutate(
      setting = factor(setting, levels = unique(setting[order(as.numeric(setting))])),
      method = factor(method, levels = method_levels)
    )
  active <- method_levels[method_levels %in% as.character(df$method)]
  x_labels <- ggplot2::waiver()
  if (exp_name == "homogeneous_delta_p") {
    x_labels <- function(x) format(as.numeric(x), digits = 2, scientific = TRUE)
  }

  ggplot2::ggplot(df, ggplot2::aes(setting, median_dist, color = method, group = method)) +
    ggplot2::geom_line(linewidth = 0.65) +
    ggplot2::geom_point(ggplot2::aes(fill = method), shape = 21, size = 2, alpha = 0.8) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper), width = 0.07, alpha = 0.55) +
    ggplot2::scale_x_discrete(labels = x_labels) +
    ggplot2::scale_color_manual(values = method_colors, breaks = active, drop = FALSE) +
    ggplot2::scale_fill_manual(values = method_colors, breaks = active, drop = FALSE) +
    ggplot2::labs(x = x_label, y = NULL) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.3),
      axis.text = ggplot2::element_text(color = "black"),
      legend.title = ggplot2::element_blank()
    )
}

panel_nsite_plot <- function(summary_results) {
  df <- summary_results |>
    dplyr::filter(experiment == "nsite_scaling", method == "Federated Topic-SCORE") |>
    dplyr::mutate(setting = factor(setting, levels = unique(setting[order(as.numeric(setting))])),
                  p = factor(p, levels = sort(unique(p))))
  blues <- c("#9ecae1", "#6baed6", "#2171b5", "#08519c", "#08306b")

  ggplot2::ggplot(df, ggplot2::aes(setting, median_dist, color = p, group = p)) +
    ggplot2::geom_line(linewidth = 0.65) +
    ggplot2::geom_point(ggplot2::aes(fill = p), shape = 21, size = 2, alpha = 0.8) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper), width = 0.07, alpha = 0.55) +
    ggplot2::labs(x = "\nNumber of federated sites", y = "L1 distance from true A\n",
                  color = "p: number of unique words", fill = "p: number of unique words") +
    ggplot2::scale_color_manual(values = blues[seq_along(levels(df$p))]) +
    ggplot2::scale_fill_manual(values = blues[seq_along(levels(df$p))]) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.3),
                   axis.text = ggplot2::element_text(color = "black"))
}

save_paper_figures <- function(summary_results, output_dir, mode, stamp) {
  fig1 <- (
    panel_method_plot(summary_results, "homogeneous_p", "\np: number of unique words") +
      ggplot2::ylab("L1 distance from true A\n")
  ) |
    panel_method_plot(summary_results, "homogeneous_n", "\nn: number of documents") |
    panel_method_plot(summary_results, "homogeneous_N", "\nN: length of words per document") |
    panel_method_plot(summary_results, "homogeneous_first_site_prop", "\nProportion of individuals in the single site")
  fig1 <- fig1 + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")

  ggplot2::ggsave(file.path(output_dir, paste0("fig1_", mode, "_", stamp, ".png")), fig1, width = 12, height = 3.8, dpi = 300)
  ggplot2::ggsave(file.path(output_dir, paste0("fig1_", mode, "_", stamp, ".pdf")), fig1, width = 12, height = 3.8)

  old_label <- "Single-site Topic-SCORE\n(Site 2: balanced for Scenarios 1, 2;\n1 different topic unbalanced for Scenarios 3, 4)"
  fig2 <- panel_nsite_plot(summary_results) | patchwork::plot_spacer() |
    panel_method_plot(summary_results, "heterogeneous_one_site_skew", "\nWeight of unbalanced topic",
                      method_label_map = setNames("Single-site Topic-SCORE\n(Site 2: balanced)", old_label))
  fig2 <- fig2 + patchwork::plot_layout(widths = c(1, 0.04, 1))

  ggplot2::ggsave(file.path(output_dir, paste0("fig2_", mode, "_", stamp, ".png")), fig2, width = 9.5, height = 3.8, dpi = 300)
  ggplot2::ggsave(file.path(output_dir, paste0("fig2_", mode, "_", stamp, ".pdf")), fig2, width = 9.5, height = 3.8)
}

save_appendix_figures <- function(summary_results, output_dir, mode, stamp) {
  fig_homo <- (
    (
      panel_method_plot(summary_results, "homogeneous_p", "\np: number of unique words") +
        ggplot2::ylab("L1 distance from true A\n")
    ) |
      panel_method_plot(summary_results, "homogeneous_n", "\nn: number of documents") |
      panel_method_plot(summary_results, "homogeneous_N", "\nN: length of words per document") |
      panel_method_plot(summary_results, "homogeneous_m_p", "\na_p: number of anchor words for each topic")
  ) /
    (
      (
        panel_method_plot(summary_results, "homogeneous_delta_p", "\ndelta_p: magnitude of anchor-word entries") +
          ggplot2::ylab("L1 distance from true A\n")
      ) |
        panel_method_plot(summary_results, "homogeneous_m_n", "\nb_n: number of pure documents for each topic") |
        panel_method_plot(summary_results, "homogeneous_K", "\nK: number of topics") |
        panel_method_plot(summary_results, "homogeneous_first_site_prop", "\nProportion of individuals in the single site")
    )

  fig_homo <- fig_homo + patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")

  ggplot2::ggsave(file.path(output_dir, paste0("fig_sim_homo_", mode, "_", stamp, ".png")),
                  fig_homo, width = 12, height = 7.6, dpi = 300)
  ggplot2::ggsave(file.path(output_dir, paste0("fig_sim_homo_", mode, "_", stamp, ".pdf")),
                  fig_homo, width = 12, height = 7.6)

  scenario_theme <- ggplot2::theme(
    legend.position = "bottom",
    legend.text = ggplot2::element_text(size = 8),
    legend.key.size = grid::unit(0.75, "lines"),
    legend.margin = ggplot2::margin(3, 0, 0, 0)
  )
  scenario_guides <- ggplot2::guides(
    color = ggplot2::guide_legend(nrow = 2, byrow = TRUE),
    fill = ggplot2::guide_legend(nrow = 2, byrow = TRUE)
  )

  fig_het <- (
    (
      panel_method_plot(summary_results, "heterogeneous_one_site_skew", "\nWeight of Unbalanced Topic") +
        ggplot2::ylab("L1 distance from true A\n") +
        ggplot2::ggtitle("Scenario 1") +
        scenario_theme +
        scenario_guides
    ) |
      (
        panel_method_plot(summary_results, "heterogeneous_one_site_prop",
                          "\nProportion of Individuals with 90% Weight on 1 Topic") +
          ggplot2::ggtitle("Scenario 2") +
          scenario_theme +
          scenario_guides
      )
  ) /
    patchwork::plot_spacer() /
    (
      (
        panel_method_plot(summary_results, "heterogeneous_all_sites_skew", "\nWeight of Unbalanced Topic") +
          ggplot2::ylab("L1 distance from true A\n") +
          ggplot2::ggtitle("Scenario 3") +
          scenario_theme +
          scenario_guides
      ) |
        (
          panel_method_plot(summary_results, "heterogeneous_all_sites_prop",
                            "\nProportion of Individuals with 90% Weight on 1 Topic") +
            ggplot2::ggtitle("Scenario 4") +
            scenario_theme +
            scenario_guides
        )
    )

  fig_het <- fig_het + patchwork::plot_layout(heights = c(1, 0.08, 1), guides = "collect") &
    ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 8))

  ggplot2::ggsave(file.path(output_dir, paste0("fig_sim_het_", mode, "_", stamp, ".png")),
                  fig_het, width = 12.5, height = 8.8, dpi = 300)
  ggplot2::ggsave(file.path(output_dir, paste0("fig_sim_het_", mode, "_", stamp, ".pdf")),
                  fig_het, width = 12.5, height = 8.8)
}
