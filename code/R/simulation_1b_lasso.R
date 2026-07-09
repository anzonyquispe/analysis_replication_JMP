#' =============================================================================
#' Simulation 1b: LASSO First-Stage with Different K Values
#' Chernozhukov Settings (p=200, n=1000) using LASSO instead of Boosted Trees
#' =============================================================================
#'
#' Settings:
#'   - n = 1000
#'   - p = 200 instruments
#'   - theta0 = 0
#'   - K = 1, 5, 10 folds for cross-fitting
#'   - 500 replications (parallel)
#'
#' Estimators:
#'   1. Oracle IV (baseline)
#'   2. DML2 with LASSO, K=1 (no cross-fitting)
#'   3. DML2 with LASSO, K=5
#'   4. DML2 with LASSO, K=10

# Load utilities
source("code/R/utils/dgp_iv.R")
source("code/R/utils/dml_estimators.R")
source("code/R/utils/metrics.R")

# Check for required packages
required_packages <- c("MASS", "glmnet", "parallel")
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
#' @return List with estimates from all methods
run_single_replication_1b <- function(rep, n = 1000, p = 200, theta0 = 0) {

  # Generate data
  data <- generate_plm_iv_chernozhukov(n = n, seed = rep)

  # 1. Oracle IV
  oracle_result <- oracle_iv(data$Y, data$D, data$g0_Z)

  # 2. LASSO K=1 (no cross-fitting)
  lasso_k1_result <- dml2_iv(data$Y, data$D, data$Z, K = 1, learner = "lasso", seed = rep)

  # 3. LASSO K=5
  lasso_k5_result <- dml2_iv(data$Y, data$D, data$Z, K = 5, learner = "lasso", seed = rep)

  # 4. LASSO K=10
  lasso_k10_result <- dml2_iv(data$Y, data$D, data$Z, K = 10, learner = "lasso", seed = rep)

  list(
    oracle = c(oracle_result$theta_hat, oracle_result$se, oracle_result$ci),
    lasso_k1 = c(lasso_k1_result$theta_hat, lasso_k1_result$se, lasso_k1_result$ci),
    lasso_k5 = c(lasso_k5_result$theta_hat, lasso_k5_result$se, lasso_k5_result$ci),
    lasso_k10 = c(lasso_k10_result$theta_hat, lasso_k10_result$se, lasso_k10_result$ci)
  )
}

#' Run full simulation 1b with parallel processing
#'
#' @param n_reps Number of replications
#' @param n Sample size
#' @param p Number of instruments
#' @param theta0 True parameter
#' @param n_cores Number of cores (NULL for auto-detect)
#' @return Data frame with results
run_simulation_1b <- function(n_reps = 500, n = 1000, p = 200, theta0 = 0, n_cores = NULL) {

  cat(paste(rep("=", 60), collapse = ""), "\n")
  cat("SIMULATION 1b: LASSO with Different K Values\n")
  cat("(Chernozhukov Settings: p=200, n=1000)\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")
  cat(sprintf("n = %d, p = %d, theta0 = %.2f\n", n, p, theta0))
  cat(sprintf("Number of replications: %d\n", n_reps))

  # Setup parallel processing
  if (is.null(n_cores)) {
    n_cores <- max(1, parallel::detectCores() - 1)
  }
  cat(sprintf("Using %d cores for parallel processing\n", n_cores))
  cat(paste(rep("=", 60), collapse = ""), "\n\n")

  # Storage
  methods <- c("Oracle IV", "LASSO K=1", "LASSO K=5", "LASSO K=10")
  K_values <- c(NA, 1, 5, 10)
  n_methods <- length(methods)

  cat("Running replications in parallel...\n")
  start_time <- Sys.time()

  # Use socket-based parallelization for stability on all platforms
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl))
  # Export functions from global environment
  parallel::clusterExport(cl, c("run_single_replication_1b", "generate_plm_iv_chernozhukov",
                                 "generate_plm_iv", "oracle_iv", "dml2_iv", "create_folds",
                                 "estimate_first_stage_lasso"),
                          envir = globalenv())
  # Export local variables
  parallel::clusterExport(cl, c("n", "p", "theta0"), envir = environment())
  parallel::clusterEvalQ(cl, { library(MASS); library(glmnet) })
  results_list <- parallel::parLapply(cl, 1:n_reps, function(rep) {
    tryCatch({
      run_single_replication_1b(rep, n, p, theta0)
    }, error = function(e) NULL)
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

      theta_estimates[rep, 2] <- result$lasso_k1[1]
      se_estimates[rep, 2] <- result$lasso_k1[2]
      ci_lower[rep, 2] <- result$lasso_k1[3]
      ci_upper[rep, 2] <- result$lasso_k1[4]

      theta_estimates[rep, 3] <- result$lasso_k5[1]
      se_estimates[rep, 3] <- result$lasso_k5[2]
      ci_lower[rep, 3] <- result$lasso_k5[3]
      ci_upper[rep, 3] <- result$lasso_k5[4]

      theta_estimates[rep, 4] <- result$lasso_k10[1]
      se_estimates[rep, 4] <- result$lasso_k10[2]
      ci_lower[rep, 4] <- result$lasso_k10[3]
      ci_upper[rep, 4] <- result$lasso_k10[4]
    }
  }

  # Compute metrics for each method
  results_list_metrics <- list()
  for (m in 1:n_methods) {
    ci_matrix <- cbind(ci_lower[, m], ci_upper[, m])
    metrics <- compute_metrics(theta_estimates[, m], theta0, ci_matrix)
    results_list_metrics[[m]] <- format_metrics_row(metrics, methods[m], K = K_values[m])
  }

  results_df <- do.call(rbind, results_list_metrics)
  print_results_table(results_df)

  list(
    results = results_df,
    theta_estimates = theta_estimates,
    se_estimates = se_estimates,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    theta0 = theta0,
    n_reps = n_reps,
    settings = list(n = n, p = p)
  )
}

#' Plot simulation 1b results
plot_simulation_1b <- function(sim_results, save_path = NULL) {
  theta0 <- sim_results$theta0
  estimates <- sim_results$theta_estimates

  if (!is.null(save_path)) png(save_path, width = 1200, height = 800, res = 120)

  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

  plot_comparison_1b(estimates[, "Oracle IV"], estimates[, "LASSO K=1"], "Oracle IV", "LASSO K=1", theta0)
  plot_comparison_1b(estimates[, "Oracle IV"], estimates[, "LASSO K=5"], "Oracle IV", "LASSO K=5", theta0)
  plot_comparison_1b(estimates[, "Oracle IV"], estimates[, "LASSO K=10"], "Oracle IV", "LASSO K=10", theta0)
  plot_all_lasso(estimates, theta0)

  if (!is.null(save_path)) { dev.off(); cat(sprintf("Figure saved to: %s\n", save_path)) }
}

plot_comparison_1b <- function(oracle_est, method_est, oracle_name, method_name, theta0) {
  d_oracle <- density(oracle_est, na.rm = TRUE)
  d_method <- density(method_est, na.rm = TRUE)
  xlim <- range(c(d_oracle$x, d_method$x))
  ylim <- range(c(d_oracle$y, d_method$y))
  plot(d_oracle, col = "blue", lwd = 2, main = paste(method_name, "vs Oracle"),
       xlab = expression(hat(theta)), xlim = xlim, ylim = ylim)
  lines(d_method, col = "orange", lwd = 2)
  abline(v = theta0, col = "red", lty = 2, lwd = 1.5)
  legend("topright", legend = c(oracle_name, method_name, expression(theta[0])),
         col = c("blue", "orange", "red"), lty = c(1, 1, 2), lwd = 2, bty = "n", cex = 0.8)
}

plot_all_lasso <- function(estimates, theta0) {
  d_k1 <- density(estimates[, "LASSO K=1"], na.rm = TRUE)
  d_k5 <- density(estimates[, "LASSO K=5"], na.rm = TRUE)
  d_k10 <- density(estimates[, "LASSO K=10"], na.rm = TRUE)
  xlim <- range(c(d_k1$x, d_k5$x, d_k10$x))
  ylim <- range(c(d_k1$y, d_k5$y, d_k10$y))
  plot(d_k1, col = "red", lwd = 2, main = "LASSO: Effect of K",
       xlab = expression(hat(theta)), xlim = xlim, ylim = ylim)
  lines(d_k5, col = "blue", lwd = 2)
  lines(d_k10, col = "green", lwd = 2)
  abline(v = theta0, col = "black", lty = 2, lwd = 1.5)
  legend("topright", legend = c("K=1", "K=5", "K=10", expression(theta[0])),
         col = c("red", "blue", "green", "black"), lty = c(1, 1, 1, 2), lwd = 2, bty = "n", cex = 0.8)
}
