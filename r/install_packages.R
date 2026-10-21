pkgs <- c(
  "rARPACK", "quadprog", "combinat", "dplyr", "ggplot2", "patchwork",
  "Matrix", "quanteda", "seededlda"
)
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  install.packages(missing, repos = "https://cloud.r-project.org")
}
