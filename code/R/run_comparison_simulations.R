#!/usr/bin/env Rscript
#' =============================================================================
#' Master Script: Run All DML2 Comparison Simulations
#' Standard DML2 vs Velez (2026) DML2
#' =============================================================================
#'
#' This script runs three comparison simulations:
#'   1. Experiment 1: Chernozhukov settings (n=1000, p=200)
#'   2. Experiment 2: Small sample (n=500, p=5)
#'   3. Experiment 3: Large sample (n=1000, p=5)
#'
#' Usage:
#'   Rscript code/R/run_comparison_simulations.R [n_reps]
#'
#' Default: 500 replications

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)
n_reps <- if (length(args) > 0) as.integer(args[1]) else 500

cat("\n")
cat(paste(rep("=", 80), collapse = ""), "\n")
cat("DML2 COMPARISON STUDY: Standard vs Velez (2026)\n")
cat(paste(rep("=", 80), collapse = ""), "\n")
cat(sprintf("Number of replications: %d\n", n_reps))
cat(sprintf("Start time: %s\n", Sys.time()))
cat(paste(rep("=", 80), collapse = ""), "\n\n")

# Record total start time
total_start <- Sys.time()

# Set working directory if needed
if (!file.exists("code/R/utils/dgp_iv.R")) {
  stop("Please run this script from the project root directory")
}

# Load utilities
source("code/R/utils/dgp_iv.R")
source("code/R/utils/dml_estimators.R")
source("code/R/utils/metrics.R")

# Check packages
required_packages <- c("MASS", "glmnet", "parallel")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required. Please install it.", pkg))
  }
}

# Create output directories
if (!dir.exists("reports")) dir.create("reports")
if (!dir.exists("reports/figures")) dir.create("reports/figures")

# =============================================================================
# EXPERIMENT 1: Chernozhukov Settings (n=1000, p=200)
# =============================================================================
cat("\n\n")
cat(paste(rep("#", 80), collapse = ""), "\n")
cat("# EXPERIMENT 1: Chernozhukov Settings (n=1000, p=200)\n")
cat(paste(rep("#", 80), collapse = ""), "\n\n")

source("code/R/simulation_1b_comparison.R")

exp1_start <- Sys.time()
exp1_results <- run_simulation_1b_comparison(n_reps = n_reps)
exp1_end <- Sys.time()

cat(sprintf("\nExperiment 1 completed in %.2f minutes\n",
            difftime(exp1_end, exp1_start, units = "mins")))

# Save results
saveRDS(exp1_results, "reports/exp1_comparison_results.rds")

# Generate lambda comparison plot
plot_lambda_comparison(exp1_results, "reports/figures/exp1_lambda_comparison.png")

# Generate LaTeX tables
exp1_std_latex <- create_latex_table(
  exp1_results$standard$results,
  caption = "Experiment 1: Standard DML2 Results (n=1000, p=200)",
  label = "tab:exp1_std"
)
exp1_av_latex <- create_latex_table(
  exp1_results$velez$results,
  caption = "Experiment 1: Velez DML2 Results (n=1000, p=200)",
  label = "tab:exp1_velez"
)

writeLines(exp1_std_latex, "reports/figures/exp1_std_table.tex")
writeLines(exp1_av_latex, "reports/figures/exp1_velez_table.tex")

# =============================================================================
# EXPERIMENT 2: Small Sample (n=500, p=5)
# =============================================================================
cat("\n\n")
cat(paste(rep("#", 80), collapse = ""), "\n")
cat("# EXPERIMENT 2: Small Sample (n=500, p=5)\n")
cat(paste(rep("#", 80), collapse = ""), "\n\n")

source("code/R/simulation_3_comparison.R")

exp2_start <- Sys.time()
exp2_results <- run_simulation_3_comparison(n_reps = n_reps)
exp2_end <- Sys.time()

cat(sprintf("\nExperiment 2 completed in %.2f minutes\n",
            difftime(exp2_end, exp2_start, units = "mins")))

# Save results
saveRDS(exp2_results, "reports/exp2_comparison_results.rds")

# Generate lambda comparison plot
plot_lambda_comparison_3(exp2_results, "reports/figures/exp2_lambda_comparison.png")

# Generate LaTeX tables
exp2_std_latex <- create_latex_table(
  exp2_results$standard$results,
  caption = "Experiment 2: Standard DML2 Results (n=500, p=5)",
  label = "tab:exp2_std"
)
exp2_av_latex <- create_latex_table(
  exp2_results$velez$results,
  caption = "Experiment 2: Velez DML2 Results (n=500, p=5)",
  label = "tab:exp2_velez"
)

writeLines(exp2_std_latex, "reports/figures/exp2_std_table.tex")
writeLines(exp2_av_latex, "reports/figures/exp2_velez_table.tex")

# =============================================================================
# EXPERIMENT 3: Large Sample (n=1000, p=5)
# =============================================================================
cat("\n\n")
cat(paste(rep("#", 80), collapse = ""), "\n")
cat("# EXPERIMENT 3: Large Sample (n=1000, p=5)\n")
cat(paste(rep("#", 80), collapse = ""), "\n\n")

source("code/R/simulation_5_comparison.R")

exp3_start <- Sys.time()
exp3_results <- run_simulation_5_comparison(n_reps = n_reps)
exp3_end <- Sys.time()

cat(sprintf("\nExperiment 3 completed in %.2f minutes\n",
            difftime(exp3_end, exp3_start, units = "mins")))

# Save results
saveRDS(exp3_results, "reports/exp3_comparison_results.rds")

# Generate lambda comparison plot
plot_lambda_comparison_5(exp3_results, "reports/figures/exp3_lambda_comparison.png")

# Generate LaTeX tables
exp3_std_latex <- create_latex_table(
  exp3_results$standard$results,
  caption = "Experiment 3: Standard DML2 Results (n=1000, p=5)",
  label = "tab:exp3_std"
)
exp3_av_latex <- create_latex_table(
  exp3_results$velez$results,
  caption = "Experiment 3: Velez DML2 Results (n=1000, p=5)",
  label = "tab:exp3_velez"
)

writeLines(exp3_std_latex, "reports/figures/exp3_std_table.tex")
writeLines(exp3_av_latex, "reports/figures/exp3_velez_table.tex")

# =============================================================================
# FINAL SUMMARY
# =============================================================================
cat("\n\n")
cat(paste(rep("=", 80), collapse = ""), "\n")
cat("FINAL SUMMARY\n")
cat(paste(rep("=", 80), collapse = ""), "\n\n")

cat("EXPERIMENT 1: Chernozhukov Settings (n=1000, p=200)\n")
cat("Standard DML2:\n")
print(exp1_results$standard$results, row.names = FALSE)
cat("\nVelez DML2:\n")
print(exp1_results$velez$results, row.names = FALSE)

cat("\n\nEXPERIMENT 2: Small Sample (n=500, p=5)\n")
cat("Standard DML2:\n")
print(exp2_results$standard$results, row.names = FALSE)
cat("\nVelez DML2:\n")
print(exp2_results$velez$results, row.names = FALSE)

cat("\n\nEXPERIMENT 3: Large Sample (n=1000, p=5)\n")
cat("Standard DML2:\n")
print(exp3_results$standard$results, row.names = FALSE)
cat("\nVelez DML2:\n")
print(exp3_results$velez$results, row.names = FALSE)

# Total time
total_end <- Sys.time()
cat("\n\n")
cat(paste(rep("=", 80), collapse = ""), "\n")
cat(sprintf("End time: %s\n", total_end))
cat(sprintf("Total time: %.2f minutes\n", difftime(total_end, total_start, units = "mins")))
cat(paste(rep("=", 80), collapse = ""), "\n")

cat("\nOutput files generated:\n")
cat("  - reports/exp1_comparison_results.rds\n")
cat("  - reports/exp2_comparison_results.rds\n")
cat("  - reports/exp3_comparison_results.rds\n")
cat("  - reports/figures/exp1_lambda_comparison.png\n")
cat("  - reports/figures/exp2_lambda_comparison.png\n")
cat("  - reports/figures/exp3_lambda_comparison.png\n")
cat("  - reports/figures/exp[1-3]_std_table.tex\n")
cat("  - reports/figures/exp[1-3]_velez_table.tex\n")

cat("\nTo compile the report, run:\n")
cat("  cd reports && pdflatex 03_5_2026_report.tex && pdflatex 03_5_2026_report.tex\n")
