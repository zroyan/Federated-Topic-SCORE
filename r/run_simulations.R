`%||%` <- function(x, y) if (length(x) == 0 || is.null(x) || is.na(x)) y else x
args <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1] %||% "")
if (nzchar(file_arg)) {
  script_dir <- dirname(normalizePath(file_arg))
} else if (dir.exists(file.path(getwd(), "R")) && file.exists(file.path(getwd(), "run_simulations.R"))) {
  script_dir <- getwd()
} else if (dir.exists(file.path(getwd(), "supplemental_code", "R"))) {
  script_dir <- file.path(getwd(), "supplemental_code")
} else {
  script_dir <- dirname(normalizePath(sys.frames()[[1]]$ofile %||% "run_simulations.R"))
}
source_files <- sort(list.files(file.path(script_dir, "R"), pattern = "\\.R$", full.names = TRUE))
invisible(lapply(source_files, source))

mode <- Sys.getenv("SIM_MODE", "pilot")
run_lda <- tolower(Sys.getenv("RUN_LDA", "true")) %in% c("true", "t", "1", "yes")
experiments_env <- Sys.getenv("SIM_EXPERIMENTS", "all")
experiments <- if (experiments_env == "all") "all" else strsplit(experiments_env, ",", fixed = TRUE)[[1]]

cfg <- make_config(mode, run_lda = run_lda)
local_rank_extra <- Sys.getenv("LOCAL_RANK_EXTRA", "")
if (nzchar(local_rank_extra)) {
  cfg$local_rank <- NULL
  cfg$local_rank_extra <- as.integer(local_rank_extra)
}
need_packages(run_lda = cfg$run_lda)

output_dir <- file.path(script_dir, "outputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("Mode: ", cfg$mode)
message("Run Federated LDA: ", cfg$run_lda)
if (is.null(cfg$local_rank)) {
  message("Federated local upload rank: K + ", cfg$local_rank_extra)
} else {
  message("Federated local upload rank: ", cfg$local_rank)
}
message("Base seed: ", cfg$base_seed)

results <- run_experiments(cfg, experiments)
summary <- summarize_results(results)
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

utils::write.csv(results, file.path(output_dir, paste0("simulation_results_", cfg$mode, "_", stamp, ".csv")),
                 row.names = FALSE)
utils::write.csv(summary, file.path(output_dir, paste0("simulation_summary_", cfg$mode, "_", stamp, ".csv")),
                 row.names = FALSE)
saveRDS(list(config = cfg, results = results, summary = summary),
        file.path(output_dir, paste0("simulation_results_", cfg$mode, "_", stamp, ".rds")))

save_paper_figures(summary, output_dir, cfg$mode, stamp)
save_appendix_figures(summary, output_dir, cfg$mode, stamp)
message("Done. Outputs written to: ", output_dir)
