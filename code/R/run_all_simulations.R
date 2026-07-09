#' =============================================================================
#' Master Script: Run All DML Simulations
#' =============================================================================
#'
#' This script runs all six simulations and generates the final report.
#'
#' Simulations:
#'   1:  Chernozhukov Section 4.1 Replication (p=200, n=1000, Boosted Trees)
#'   1b: LASSO with K=1,5,10 (p=200, n=1000)
#'   2:  DML1 (p=5, n=500, LASSO)
#'   3:  DML2 (p=5, n=500, LASSO)
#'   4:  DML1 (p=5, n=1000, LASSO)
#'   5:  DML2 (p=5, n=1000, LASSO)
#'
#' Usage:
#'   Rscript code/R/run_all_simulations.R [n_reps]
#'
#' Arguments:
#'   n_reps: Number of replications (default: 500, use 10-50 for testing)

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)
n_reps <- if (length(args) > 0) as.integer(args[1]) else 500

cat(paste(rep("=", 70), collapse = ""), "\n")
cat("DML SIMULATION STUDY\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat(sprintf("Number of replications: %d\n", n_reps))
cat(sprintf("Start time: %s\n", Sys.time()))
cat(paste(rep("=", 70), collapse = ""), "\n\n")

# Set working directory to project root
# Assumes script is run from project root
if (!file.exists("code/R/utils/dgp_iv.R")) {
  stop("Please run this script from the project root directory")
}

# Load utilities
source("code/R/utils/dgp_iv.R")
source("code/R/utils/dml_estimators.R")
source("code/R/utils/metrics.R")

# Check for required packages
required_packages <- c("MASS", "glmnet", "xgboost")
missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop(sprintf("Missing packages: %s\nPlease install with: install.packages(c('%s'))",
               paste(missing_packages, collapse = ", "),
               paste(missing_packages, collapse = "', '")))
}

# Create output directories
dir.create("reports/figures", recursive = TRUE, showWarnings = FALSE)

# Record start time
total_start <- Sys.time()

# =============================================================================
# SIMULATION 1: Chernozhukov Replication (Boosted Trees)
# =============================================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("RUNNING SIMULATION 1: Chernozhukov Section 4.1 Replication\n")
cat("(p=200, n=1000, Boosted Trees)\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

source("code/R/simulation_1_replication.R")

sim1_start <- Sys.time()
sim1_results <- run_simulation_1(n_reps = n_reps)
sim1_end <- Sys.time()

cat(sprintf("Simulation 1 completed in %.2f minutes\n",
            difftime(sim1_end, sim1_start, units = "mins")))

# Save results
saveRDS(sim1_results, "reports/simulation_1_results.rds")

# Generate plots
tryCatch({
  plot_simulation_1(sim1_results, save_path = "reports/figures/simulation_1_hist.png")
}, error = function(e) {
  warning(sprintf("Failed to generate Simulation 1 plots: %s", e$message))
})

# Generate LaTeX table
latex_table_1 <- create_latex_table(
  sim1_results$results,
  caption = "IV Simulation Results (Chernozhukov Section 4.1 Replication)",
  label = "tab:sim1_results"
)
writeLines(latex_table_1, "reports/figures/simulation_1_table.tex")

# =============================================================================
# SIMULATION 1b: LASSO with K=1,5,10 (Chernozhukov Settings)
# =============================================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("RUNNING SIMULATION 1b: LASSO with Different K Values\n")
cat("(p=200, n=1000, LASSO)\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

source("code/R/simulation_1b_lasso.R")

sim1b_start <- Sys.time()
sim1b_results <- run_simulation_1b(n_reps = n_reps)
sim1b_end <- Sys.time()

cat(sprintf("Simulation 1b completed in %.2f minutes\n",
            difftime(sim1b_end, sim1b_start, units = "mins")))

# Save results
saveRDS(sim1b_results, "reports/simulation_1b_results.rds")

# Generate plots
tryCatch({
  plot_simulation_1b(sim1b_results, save_path = "reports/figures/simulation_1b_hist.png")
}, error = function(e) {
  warning(sprintf("Failed to generate Simulation 1b plots: %s", e$message))
})

# Generate LaTeX table
latex_table_1b <- create_latex_table(
  sim1b_results$results,
  caption = "LASSO with Different K (Chernozhukov Settings: p=200, n=1000)",
  label = "tab:sim1b_results"
)
writeLines(latex_table_1b, "reports/figures/simulation_1b_table.tex")

# =============================================================================
# SIMULATION 2: DML1 (n=500)
# =============================================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("RUNNING SIMULATION 2: DML1 with PLM-IV (n=500)\n")
cat("(p=5, n=500, LASSO, 3 non-zero coefficients)\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

source("code/R/simulation_2_dml1.R")

sim2_start <- Sys.time()
sim2_results <- run_simulation_2(n_reps = n_reps, K_values = c(1, 5, 10, 500))
sim2_end <- Sys.time()

cat(sprintf("Simulation 2 completed in %.2f minutes\n",
            difftime(sim2_end, sim2_start, units = "mins")))

# Save results
saveRDS(sim2_results, "reports/simulation_2_results.rds")

# Generate plots
tryCatch({
  plot_simulation_2(sim2_results, save_path = "reports/figures/simulation_2_hist.png")
  plot_bias_vs_k_dml1(sim2_results, save_path = "reports/figures/simulation_2_bias_vs_k.png")
}, error = function(e) {
  warning(sprintf("Failed to generate Simulation 2 plots: %s", e$message))
})

# Generate LaTeX table
latex_table_2 <- create_latex_table(
  sim2_results$results,
  caption = "DML1 Simulation Results (PLM-IV, p=5, n=500, LASSO)",
  label = "tab:sim2_results"
)
writeLines(latex_table_2, "reports/figures/simulation_2_table.tex")

# =============================================================================
# SIMULATION 3: DML2 (n=500)
# =============================================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("RUNNING SIMULATION 3: DML2 with PLM-IV (n=500, including K=n LOO)\n")
cat("(p=5, n=500, LASSO, 3 non-zero coefficients)\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

source("code/R/simulation_3_dml2.R")

sim3_start <- Sys.time()
sim3_results <- run_simulation_3(n_reps = n_reps, K_values = c(1, 5, 10, 500))
sim3_end <- Sys.time()

cat(sprintf("Simulation 3 completed in %.2f minutes\n",
            difftime(sim3_end, sim3_start, units = "mins")))

# Save results
saveRDS(sim3_results, "reports/simulation_3_results.rds")

# Generate plots
tryCatch({
  plot_simulation_3(sim3_results, save_path = "reports/figures/simulation_3_hist.png")
  plot_bias_vs_k_dml2(sim3_results, save_path = "reports/figures/simulation_3_bias_vs_k.png")
  plot_mse_vs_k_dml2(sim3_results, save_path = "reports/figures/simulation_3_mse_vs_k.png")
  plot_dml1_vs_dml2(sim2_results, sim3_results,
                     save_path = "reports/figures/dml1_vs_dml2_comparison.png")
}, error = function(e) {
  warning(sprintf("Failed to generate Simulation 3 plots: %s", e$message))
})

# Generate LaTeX table
latex_table_3 <- create_latex_table(
  sim3_results$results,
  caption = "DML2 Simulation Results (PLM-IV, p=5, n=500, LASSO)",
  label = "tab:sim3_results"
)
writeLines(latex_table_3, "reports/figures/simulation_3_table.tex")

# =============================================================================
# SIMULATION 4: DML1 (n=1000)
# =============================================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("RUNNING SIMULATION 4: DML1 with PLM-IV (n=1000)\n")
cat("(p=5, n=1000, LASSO, 3 non-zero coefficients)\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

source("code/R/simulation_4_dml1_n1000.R")

sim4_start <- Sys.time()
sim4_results <- run_simulation_4(n_reps = n_reps, K_values = c(1, 5, 10, 1000))
sim4_end <- Sys.time()

cat(sprintf("Simulation 4 completed in %.2f minutes\n",
            difftime(sim4_end, sim4_start, units = "mins")))

# Save results
saveRDS(sim4_results, "reports/simulation_4_results.rds")

# Generate plots
tryCatch({
  plot_simulation_4(sim4_results, save_path = "reports/figures/simulation_4_hist.png")
  plot_bias_vs_k_dml1_n1000(sim4_results, save_path = "reports/figures/simulation_4_bias_vs_k.png")
}, error = function(e) {
  warning(sprintf("Failed to generate Simulation 4 plots: %s", e$message))
})

# Generate LaTeX table
latex_table_4 <- create_latex_table(
  sim4_results$results,
  caption = "DML1 Simulation Results (PLM-IV, p=5, n=1000, LASSO)",
  label = "tab:sim4_results"
)
writeLines(latex_table_4, "reports/figures/simulation_4_table.tex")

# =============================================================================
# SIMULATION 5: DML2 (n=1000)
# =============================================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("RUNNING SIMULATION 5: DML2 with PLM-IV (n=1000, including K=n LOO)\n")
cat("(p=5, n=1000, LASSO, 3 non-zero coefficients)\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

source("code/R/simulation_5_dml2_n1000.R")

sim5_start <- Sys.time()
sim5_results <- run_simulation_5(n_reps = n_reps, K_values = c(1, 5, 10, 1000))
sim5_end <- Sys.time()

cat(sprintf("Simulation 5 completed in %.2f minutes\n",
            difftime(sim5_end, sim5_start, units = "mins")))

# Save results
saveRDS(sim5_results, "reports/simulation_5_results.rds")

# Generate plots
tryCatch({
  plot_simulation_5(sim5_results, save_path = "reports/figures/simulation_5_hist.png")
  plot_bias_vs_k_dml2_n1000(sim5_results, save_path = "reports/figures/simulation_5_bias_vs_k.png")
  plot_mse_vs_k_dml2_n1000(sim5_results, save_path = "reports/figures/simulation_5_mse_vs_k.png")
  plot_dml1_vs_dml2_n1000(sim4_results, sim5_results,
                          save_path = "reports/figures/dml1_vs_dml2_comparison_n1000.png")
}, error = function(e) {
  warning(sprintf("Failed to generate Simulation 5 plots: %s", e$message))
})

# Generate LaTeX table
latex_table_5 <- create_latex_table(
  sim5_results$results,
  caption = "DML2 Simulation Results (PLM-IV, p=5, n=1000, LASSO)",
  label = "tab:sim5_results"
)
writeLines(latex_table_5, "reports/figures/simulation_5_table.tex")

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("SIMULATION STUDY COMPLETE\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat(sprintf("End time: %s\n", Sys.time()))
cat(sprintf("Total time: %.2f minutes\n",
            difftime(Sys.time(), total_start, units = "mins")))
cat("\n")

cat("Results saved to:\n")
cat("  - reports/simulation_1_results.rds\n")
cat("  - reports/simulation_1b_results.rds\n")
cat("  - reports/simulation_2_results.rds\n")
cat("  - reports/simulation_3_results.rds\n")
cat("  - reports/simulation_4_results.rds\n")
cat("  - reports/simulation_5_results.rds\n")
cat("\n")

cat("Figures saved to:\n")
cat("  - reports/figures/simulation_1_hist.png\n")
cat("  - reports/figures/simulation_1b_hist.png\n")
cat("  - reports/figures/simulation_2_hist.png\n")
cat("  - reports/figures/simulation_2_bias_vs_k.png\n")
cat("  - reports/figures/simulation_3_hist.png\n")
cat("  - reports/figures/simulation_3_bias_vs_k.png\n")
cat("  - reports/figures/simulation_3_mse_vs_k.png\n")
cat("  - reports/figures/simulation_4_hist.png\n")
cat("  - reports/figures/simulation_4_bias_vs_k.png\n")
cat("  - reports/figures/simulation_5_hist.png\n")
cat("  - reports/figures/simulation_5_bias_vs_k.png\n")
cat("  - reports/figures/simulation_5_mse_vs_k.png\n")
cat("  - reports/figures/dml1_vs_dml2_comparison.png\n")
cat("  - reports/figures/dml1_vs_dml2_comparison_n1000.png\n")
cat("\n")

cat("LaTeX tables saved to:\n")
cat("  - reports/figures/simulation_1_table.tex\n")
cat("  - reports/figures/simulation_1b_table.tex\n")
cat("  - reports/figures/simulation_2_table.tex\n")
cat("  - reports/figures/simulation_3_table.tex\n")
cat("  - reports/figures/simulation_4_table.tex\n")
cat("  - reports/figures/simulation_5_table.tex\n")
cat("\n")

# Print summary tables
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("SUMMARY RESULTS\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

cat("\nSimulation 1 (Chernozhukov Replication - Boosted Trees):\n")
print(sim1_results$results, row.names = FALSE)

cat("\nSimulation 1b (LASSO with K=1,5,10):\n")
print(sim1b_results$results, row.names = FALSE)

cat("\nSimulation 2 (DML1, n=500):\n")
print(sim2_results$results, row.names = FALSE)

cat("\nSimulation 3 (DML2, n=500):\n")
print(sim3_results$results, row.names = FALSE)

cat("\nSimulation 4 (DML1, n=1000):\n")
print(sim4_results$results, row.names = FALSE)

cat("\nSimulation 5 (DML2, n=1000):\n")
print(sim5_results$results, row.names = FALSE)

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("To compile the report, run:\n")
cat("  cd reports && pdflatex simulation_report.tex\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
