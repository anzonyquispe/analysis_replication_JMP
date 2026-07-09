#' =============================================================================
#' Simulation 5: DML2 with PLM-IV (n=1000, including K=n Leave-One-Out)
#' Based on Velez (2026) asymptotic analysis
#' =============================================================================
#'
#' Settings:
#'   - n = 1000
#'   - p = 5 instruments (3 non-zero)
#'   - theta0 = 0
#'   - K = {1, 5, 10, n} folds
#'   - LASSO for first-stage estimation
#'   - 500 replications (parallel)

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

#' Run single simulation replication for DML2 (n=1000)
run_single_replication_dml2_n1000 <- function(rep, n = 1000, p = 5, theta0 = 0, K_values = c(1, 5, 10)) {
  data <- generate_plm_iv_n1000(n = n, seed = rep)
  results <- list()

  for (K in K_values) {
    if (K == n) {
      result <- dml2_loo(data$Y, data$D, data$Z, learner = "lasso")
    } else {
      result <- dml2_iv(data$Y, data$D, data$Z, K = K, learner = "lasso", seed = rep)
    }
    results[[paste0("K_", K)]] <- c(result$theta_hat, result$se, result$ci)
  }

  oracle_result <- oracle_iv(data$Y, data$D, data$g0_Z)
  results[["oracle"]] <- c(oracle_result$theta_hat, oracle_result$se, oracle_result$ci)
  results
}

#' Run full DML2 simulation (n=1000) with parallel processing
run_simulation_5 <- function(n_reps = 500, n = 1000, p = 5, theta0 = 0,
                              K_values = c(1, 5, 10, n), n_cores = NULL) {

  if (n %in% K_values) {
    K_labels <- sapply(K_values, function(k) if (k == n) "n" else as.character(k))
  } else {
    K_labels <- as.character(K_values)
  }

  cat(paste(rep("=", 60), collapse = ""), "\n")
  cat("SIMULATION 5: DML2 with PLM-IV (n=1000, including K=n LOO)\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")
  cat(sprintf("n = %d, p = %d, theta0 = %.2f\n", n, p, theta0))
  cat(sprintf("K values: %s\n", paste(K_labels, collapse = ", ")))
  cat(sprintf("Number of replications: %d\n", n_reps))
  cat("pi0 = [0.1, 0.1, 0.1, 0, 0] (3 non-zero)\n")

  if (is.null(n_cores)) n_cores <- max(1, parallel::detectCores() - 1)
  cat(sprintf("Using %d cores for parallel processing\n", n_cores))
  cat(paste(rep("=", 60), collapse = ""), "\n\n")

  n_K <- length(K_values)
  methods <- c(paste0("DML2 (K=", K_labels, ")"), "Oracle IV")
  n_methods <- length(methods)

  cat("Running replications in parallel...\n")
  start_time <- Sys.time()

  # Use socket-based parallelization for stability on all platforms
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl))
  # Export functions from global environment
  parallel::clusterExport(cl, c("run_single_replication_dml2_n1000", "generate_plm_iv_n1000",
                                 "generate_plm_iv", "oracle_iv", "dml2_iv", "dml2_loo",
                                 "create_folds", "estimate_first_stage_lasso"),
                          envir = globalenv())
  # Export local variables
  parallel::clusterExport(cl, c("n", "p", "theta0", "K_values"), envir = environment())
  parallel::clusterEvalQ(cl, { library(MASS); library(glmnet) })
  results_list <- parallel::parLapply(cl, 1:n_reps, function(rep) {
    tryCatch({ run_single_replication_dml2_n1000(rep, n, p, theta0, K_values) }, error = function(e) NULL)
  })

  end_time <- Sys.time()
  cat(sprintf("Completed in %.2f minutes\n\n", difftime(end_time, start_time, units = "mins")))

  # Process results
  theta_estimates <- matrix(NA, n_reps, n_methods)
  se_estimates <- matrix(NA, n_reps, n_methods)
  ci_lower <- matrix(NA, n_reps, n_methods)
  ci_upper <- matrix(NA, n_reps, n_methods)
  colnames(theta_estimates) <- colnames(se_estimates) <- colnames(ci_lower) <- colnames(ci_upper) <- methods

  for (rep in 1:n_reps) {
    result <- results_list[[rep]]
    if (!is.null(result)) {
      for (k_idx in 1:n_K) {
        K <- K_values[k_idx]
        key <- paste0("K_", K)
        theta_estimates[rep, k_idx] <- result[[key]][1]
        se_estimates[rep, k_idx] <- result[[key]][2]
        ci_lower[rep, k_idx] <- result[[key]][3]
        ci_upper[rep, k_idx] <- result[[key]][4]
      }
      theta_estimates[rep, n_methods] <- result$oracle[1]
      se_estimates[rep, n_methods] <- result$oracle[2]
      ci_lower[rep, n_methods] <- result$oracle[3]
      ci_upper[rep, n_methods] <- result$oracle[4]
    }
  }

  results_list_metrics <- list()
  for (m in 1:n_methods) {
    ci_matrix <- cbind(ci_lower[, m], ci_upper[, m])
    metrics <- compute_metrics(theta_estimates[, m], theta0, ci_matrix)
    K_val <- if (m <= n_K) K_values[m] else NA
    results_list_metrics[[m]] <- format_metrics_row(metrics, methods[m], K = K_val)
  }

  results_df <- do.call(rbind, results_list_metrics)
  print_results_table(results_df)

  list(results = results_df, theta_estimates = theta_estimates, se_estimates = se_estimates,
       ci_lower = ci_lower, ci_upper = ci_upper, theta0 = theta0, n_reps = n_reps,
       K_values = K_values, settings = list(n = n, p = p))
}

#' Plot DML2 simulation results (n=1000)
plot_simulation_5 <- function(sim_results, save_path = NULL) {
  theta0 <- sim_results$theta0
  estimates <- sim_results$theta_estimates
  K_values <- sim_results$K_values
  n_K <- length(K_values)
  n <- sim_results$settings$n

  if (!is.null(save_path)) png(save_path, width = 1200, height = 400 * ceiling(n_K / 2), res = 120)
  par(mfrow = c(ceiling(n_K / 2), 2), mar = c(4, 4, 3, 1))

  oracle_est <- estimates[, ncol(estimates)]
  for (k_idx in 1:n_K) {
    K <- K_values[k_idx]
    K_label <- if (K == n) "n" else as.character(K)
    method_est <- estimates[, k_idx]
    d_oracle <- density(oracle_est, na.rm = TRUE)
    d_method <- density(method_est, na.rm = TRUE)
    xlim <- range(c(d_oracle$x, d_method$x), na.rm = TRUE)
    ylim <- range(c(d_oracle$y, d_method$y), na.rm = TRUE)
    plot(d_oracle, col = "blue", lwd = 2, main = paste0("DML2 (K=", K_label, ") vs Oracle [n=1000]"),
         xlab = expression(hat(theta)), xlim = xlim, ylim = ylim)
    lines(d_method, col = "orange", lwd = 2)
    abline(v = theta0, col = "red", lty = 2, lwd = 1.5)
    bias <- mean(abs(method_est - theta0), na.rm = TRUE)
    legend("topright", legend = c("Oracle", paste0("DML2 (K=", K_label, ")"),
                                   expression(theta[0]), sprintf("MAB: %.4f", bias)),
           col = c("blue", "orange", "red", NA), lty = c(1, 1, 2, NA), lwd = 2, bty = "n", cex = 0.8)
  }
  if (!is.null(save_path)) { dev.off(); cat(sprintf("Figure saved to: %s\n", save_path)) }
}

#' Plot bias vs K for DML2 (n=1000)
plot_bias_vs_k_dml2_n1000 <- function(sim_results, save_path = NULL) {
  results <- sim_results$results
  K_values <- sim_results$K_values
  n <- sim_results$settings$n
  n_K <- length(K_values)
  bias_values <- results$Bias[1:n_K]
  K_labels <- sapply(K_values, function(k) if (k == n) "n" else as.character(k))

  if (!is.null(save_path)) png(save_path, width = 800, height = 500, res = 120)
  par(mar = c(5, 5, 4, 2))
  plot(1:n_K, bias_values, type = "b", pch = 19, col = "blue", lwd = 2,
       xaxt = "n", xlab = "K (number of folds)", ylab = "Mean Absolute Bias",
       main = "DML2 Bias vs K [n=1000]", cex.lab = 1.2, cex.main = 1.3)
  axis(1, at = 1:n_K, labels = K_labels)
  abline(h = 0, col = "red", lty = 2, lwd = 1.5)
  grid(col = "gray80")
  mtext("Velez (2026): DML2 bias decreases with K; K=n is optimal", side = 3, line = 0.5, cex = 0.9, col = "gray40")
  if (!is.null(save_path)) { dev.off(); cat(sprintf("Figure saved to: %s\n", save_path)) }
}

#' Plot MSE vs K for DML2 (n=1000)
plot_mse_vs_k_dml2_n1000 <- function(sim_results, save_path = NULL) {
  results <- sim_results$results
  K_values <- sim_results$K_values
  n <- sim_results$settings$n
  n_K <- length(K_values)
  mse_values <- results$MSE[1:n_K]
  K_labels <- sapply(K_values, function(k) if (k == n) "n" else as.character(k))

  if (!is.null(save_path)) png(save_path, width = 800, height = 500, res = 120)
  par(mar = c(5, 5, 4, 2))
  plot(1:n_K, mse_values, type = "b", pch = 19, col = "darkgreen", lwd = 2,
       xaxt = "n", xlab = "K (number of folds)", ylab = "MSE",
       main = "DML2 MSE vs K [n=1000]", cex.lab = 1.2, cex.main = 1.3)
  axis(1, at = 1:n_K, labels = K_labels)
  grid(col = "gray80")
  mtext("Velez (2026): K=5 -> up to 11.8% MSE loss, K=10 -> up to 5.4% loss", side = 3, line = 0.5, cex = 0.9, col = "gray40")
  if (!is.null(save_path)) { dev.off(); cat(sprintf("Figure saved to: %s\n", save_path)) }
}

#' Compare DML1 vs DML2 across K values (n=1000)
plot_dml1_vs_dml2_n1000 <- function(sim4_results, sim5_results, save_path = NULL) {
  K_values <- sim4_results$K_values
  n <- sim4_results$settings$n
  n_K <- length(K_values)

  dml1_bias <- sim4_results$results$Bias[1:n_K]
  dml2_bias <- sim5_results$results$Bias[1:n_K]
  dml1_mse <- sim4_results$results$MSE[1:n_K]
  dml2_mse <- sim5_results$results$MSE[1:n_K]
  K_labels <- sapply(K_values, function(k) if (k == n) "n" else as.character(k))

  if (!is.null(save_path)) png(save_path, width = 1000, height = 500, res = 120)
  par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

  ylim_bias <- range(c(dml1_bias, dml2_bias), na.rm = TRUE)
  plot(1:n_K, dml1_bias, type = "b", pch = 19, col = "blue", lwd = 2,
       xaxt = "n", xlab = "K", ylab = "Mean Absolute Bias", main = "DML1 vs DML2: Bias [n=1000]", ylim = ylim_bias)
  lines(1:n_K, dml2_bias, type = "b", pch = 17, col = "red", lwd = 2)
  axis(1, at = 1:n_K, labels = K_labels)
  abline(h = 0, col = "gray", lty = 2)
  legend("topleft", legend = c("DML1", "DML2"), col = c("blue", "red"), pch = c(19, 17), lwd = 2, bty = "n")
  grid(col = "gray80")

  ylim_mse <- range(c(dml1_mse, dml2_mse), na.rm = TRUE)
  plot(1:n_K, dml1_mse, type = "b", pch = 19, col = "blue", lwd = 2,
       xaxt = "n", xlab = "K", ylab = "MSE", main = "DML1 vs DML2: MSE [n=1000]", ylim = ylim_mse)
  lines(1:n_K, dml2_mse, type = "b", pch = 17, col = "red", lwd = 2)
  axis(1, at = 1:n_K, labels = K_labels)
  legend("topleft", legend = c("DML1", "DML2"), col = c("blue", "red"), pch = c(19, 17), lwd = 2, bty = "n")
  grid(col = "gray80")

  if (!is.null(save_path)) { dev.off(); cat(sprintf("Figure saved to: %s\n", save_path)) }
}
