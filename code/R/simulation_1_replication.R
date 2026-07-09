#' =============================================================================
#' Simulation 1: Replication of Chernozhukov et al. (2018) Section 4.1
#' IV with Many Instruments
#' =============================================================================
#'
#' Settings:
#'   - n = 1000
#'   - p = 200 instruments
#'   - theta0 = 0
#'   - K = 5 folds for cross-fitting
#'   - 500 replications (parallel)
#'
#' Estimators:
#'   1. Oracle IV (uses true g0)
#'   2. 2SLS (all 200 instruments)
#'   3. Boosted Trees (no cross-fitting)
#'   4. SSIV (split-sample IV with OLS first-stage, K=5)
#'   5. DML with Boosted Trees (K=5)

# Load utilities
source("code/R/utils/dgp_iv.R")
source("code/R/utils/dml_estimators.R")
source("code/R/utils/metrics.R")

# Check for required packages
required_packages <- c("MASS", "glmnet", "xgboost", "parallel")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required. Please install it.", pkg))
  }
}

#' Run single simulation replication
#'
#' @param rep Replication number (used as seed)
#' @param n Sample size
#' @param p Number of instruments
#' @param theta0 True parameter
#' @param K Number of folds
#' @return List with estimates from all methods
run_single_replication <- function(rep, n = 1000, p = 200, theta0 = 0, K = 5) {

  # Generate data
  data <- generate_plm_iv_chernozhukov(n = n, seed = rep)

  # 1. Oracle IV
  oracle_result <- oracle_iv(data$Y, data$D, data$g0_Z)

  # 2. 2SLS
  tsls_result <- tsls(data$Y, data$D, data$Z)

  # 3. Boosted Trees (no cross-fitting, K=1)
  xgb_nocf_result <- dml2_iv(data$Y, data$D, data$Z, K = 1, learner = "xgb", seed = rep)

  # 4. SSIV (OLS first-stage with cross-fitting)
  ssiv_result <- dml2_iv(data$Y, data$D, data$Z, K = K, learner = "ols", seed = rep)

  # 5. DML with Boosted Trees (cross-fitting)
  dml_xgb_result <- dml2_iv(data$Y, data$D, data$Z, K = K, learner = "xgb", seed = rep)

  list(
    oracle = c(oracle_result$theta_hat, oracle_result$se, oracle_result$ci),
    tsls = c(tsls_result$theta_hat, tsls_result$se, tsls_result$ci),
    xgb_nocf = c(xgb_nocf_result$theta_hat, xgb_nocf_result$se, xgb_nocf_result$ci),
    ssiv = c(ssiv_result$theta_hat, ssiv_result$se, ssiv_result$ci),
    dml_xgb = c(dml_xgb_result$theta_hat, dml_xgb_result$se, dml_xgb_result$ci)
  )
}

#' Run full simulation with parallel processing
#'
#' @param n_reps Number of replications
#' @param n Sample size
#' @param p Number of instruments
#' @param theta0 True parameter
#' @param K Number of folds
#' @param n_cores Number of cores (NULL for auto-detect)
#' @return Data frame with results
run_simulation_1 <- function(n_reps = 500, n = 1000, p = 200, theta0 = 0, K = 5,
                              n_cores = NULL) {

  cat(paste(rep("=", 60), collapse = ""), "\n")
  cat("SIMULATION 1: Chernozhukov Section 4.1 Replication\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")
  cat(sprintf("n = %d, p = %d, theta0 = %.2f, K = %d\n", n, p, theta0, K))
  cat(sprintf("Number of replications: %d\n", n_reps))

  # Setup parallel processing
  if (is.null(n_cores)) {
    n_cores <- max(1, parallel::detectCores() - 1)
  }
  cat(sprintf("Using %d cores for parallel processing\n", n_cores))
  cat(paste(rep("=", 60), collapse = ""), "\n\n")

  # Storage
  methods <- c("Oracle IV", "2SLS", "Boosted Trees", "SSIV", "DML with Boosted Trees")
  n_methods <- length(methods)

  cat("Running replications in parallel...\n")
  start_time <- Sys.time()

  # Use socket-based parallelization (parLapply) on all platforms for stability
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl))

  # Export required functions from global environment
  parallel::clusterExport(cl, c("run_single_replication", "generate_plm_iv_chernozhukov",
                                 "generate_plm_iv", "oracle_iv", "tsls", "dml2_iv",
                                 "dml1_iv", "create_folds", "estimate_first_stage_lasso",
                                 "estimate_first_stage_xgb", "estimate_first_stage_ols"),
                          envir = globalenv())
  # Export local variables
  parallel::clusterExport(cl, c("n", "p", "theta0", "K"), envir = environment())
  parallel::clusterEvalQ(cl, {
    library(MASS)
    library(glmnet)
    library(xgboost)
  })

  results_list <- parallel::parLapply(cl, 1:n_reps, function(rep) {
    tryCatch({
      run_single_replication(rep, n, p, theta0, K)
    }, error = function(e) {
      warning(sprintf("Replication %d failed: %s", rep, e$message))
      NULL
    })
  })

  end_time <- Sys.time()
  cat(sprintf("Completed in %.2f minutes\n\n", difftime(end_time, start_time, units = "mins")))

  # Process results
  theta_estimates <- matrix(NA, n_reps, n_methods)
  se_estimates <- matrix(NA, n_reps, n_methods)
  ci_lower <- matrix(NA, n_reps, n_methods)
  ci_upper <- matrix(NA, n_reps, n_methods)

  colnames(theta_estimates) <- methods
  colnames(se_estimates) <- methods
  colnames(ci_lower) <- methods
  colnames(ci_upper) <- methods

  for (rep in 1:n_reps) {
    result <- results_list[[rep]]
    if (!is.null(result)) {
      theta_estimates[rep, 1] <- result$oracle[1]
      se_estimates[rep, 1] <- result$oracle[2]
      ci_lower[rep, 1] <- result$oracle[3]
      ci_upper[rep, 1] <- result$oracle[4]

      theta_estimates[rep, 2] <- result$tsls[1]
      se_estimates[rep, 2] <- result$tsls[2]
      ci_lower[rep, 2] <- result$tsls[3]
      ci_upper[rep, 2] <- result$tsls[4]

      theta_estimates[rep, 3] <- result$xgb_nocf[1]
      se_estimates[rep, 3] <- result$xgb_nocf[2]
      ci_lower[rep, 3] <- result$xgb_nocf[3]
      ci_upper[rep, 3] <- result$xgb_nocf[4]

      theta_estimates[rep, 4] <- result$ssiv[1]
      se_estimates[rep, 4] <- result$ssiv[2]
      ci_lower[rep, 4] <- result$ssiv[3]
      ci_upper[rep, 4] <- result$ssiv[4]

      theta_estimates[rep, 5] <- result$dml_xgb[1]
      se_estimates[rep, 5] <- result$dml_xgb[2]
      ci_lower[rep, 5] <- result$dml_xgb[3]
      ci_upper[rep, 5] <- result$dml_xgb[4]
    }
  }

  # Compute metrics for each method
  results_list_metrics <- list()

  for (m in 1:n_methods) {
    ci_matrix <- cbind(ci_lower[, m], ci_upper[, m])
    metrics <- compute_metrics(theta_estimates[, m], theta0, ci_matrix)
    results_list_metrics[[m]] <- format_metrics_row(metrics, methods[m], K = ifelse(m %in% c(4, 5), K, NA))
  }

  results_df <- do.call(rbind, results_list_metrics)

  # Print results
  print_results_table(results_df)

  # Return all data
  list(
    results = results_df,
    theta_estimates = theta_estimates,
    se_estimates = se_estimates,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    theta0 = theta0,
    n_reps = n_reps,
    settings = list(n = n, p = p, K = K)
  )
}

#' Plot simulation results
#'
#' @param sim_results Output from run_simulation_1
#' @param save_path Path to save figure (optional)
plot_simulation_1 <- function(sim_results, save_path = NULL) {

  theta0 <- sim_results$theta0
  estimates <- sim_results$theta_estimates

  if (!is.null(save_path)) {
    png(save_path, width = 1200, height = 800, res = 120)
  }

  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

  # Panel 1: 2SLS vs Oracle
  plot_comparison(estimates[, "Oracle IV"], estimates[, "2SLS"],
                   "Oracle IV", "2SLS", theta0)

  # Panel 2: Boosted Trees (no CF) vs Oracle
  plot_comparison(estimates[, "Oracle IV"], estimates[, "Boosted Trees"],
                   "Oracle IV", "Boosted Trees", theta0)

  # Panel 3: SSIV vs Oracle
  plot_comparison(estimates[, "Oracle IV"], estimates[, "SSIV"],
                   "Oracle IV", "SSIV", theta0)

  # Panel 4: DML with Boosted Trees vs Oracle
  plot_comparison(estimates[, "Oracle IV"], estimates[, "DML with Boosted Trees"],
                   "Oracle IV", "DML with Boosted Trees", theta0)

  if (!is.null(save_path)) {
    dev.off()
    cat(sprintf("Figure saved to: %s\n", save_path))
  }
}

#' Helper function for comparison plots
plot_comparison <- function(oracle_est, method_est, oracle_name, method_name, theta0) {

  # Compute density
  d_oracle <- density(oracle_est, na.rm = TRUE)
  d_method <- density(method_est, na.rm = TRUE)

  # Plot
  xlim <- range(c(d_oracle$x, d_method$x))
  ylim <- range(c(d_oracle$y, d_method$y))

  plot(d_oracle, col = "blue", lwd = 2, main = paste(method_name, "vs Oracle"),
       xlab = expression(hat(theta)), xlim = xlim, ylim = ylim)
  lines(d_method, col = "orange", lwd = 2)
  abline(v = theta0, col = "red", lty = 2, lwd = 1.5)

  legend("topright", legend = c(oracle_name, method_name, expression(theta[0])),
         col = c("blue", "orange", "red"), lty = c(1, 1, 2), lwd = 2, bty = "n", cex = 0.8)
}

# =============================================================================
# MAIN EXECUTION (only when run directly, not when sourced)
# =============================================================================
# To run this script directly:
#   Rscript simulation_1_replication.R [n_reps]
#
# When sourced by run_all_simulations.R, the functions are loaded but not executed.
