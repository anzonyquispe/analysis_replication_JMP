#' =============================================================================
#' Simulation 1b Comparison: Standard DML2 vs Velez DML2
#' Chernozhukov Settings (p=200, n=1000)
#' =============================================================================
#'
#' Purpose: Compare standard DML2 (tune lambda K times) vs Velez DML2 (tune once)
#'
#' Settings:
#'   - n = 1000
#'   - p = 200 instruments (6 non-zero)
#'   - theta0 = 0
#'   - K = 1, 5, 10, n folds
#'   - 500 replications (parallel)
#'
#' Output:
#'   - Table 1: Standard DML2 results with runtime
#'   - Table 2: Velez DML2 results with runtime
#'   - Figure: Lambda comparison histogram (4-panel by K)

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

#' Run single replication comparing Standard vs Velez DML2
#'
#' @param rep Replication number (used as seed)
#' @param n Sample size
#' @param p Number of instruments
#' @param theta0 True parameter
#' @param K_values Vector of K values to test
#' @return List with results for both methods and all K values
run_single_replication_comparison <- function(rep, n = 1000, p = 200, theta0 = 0,
                                               K_values = c(1, 5, 10)) {
  # Generate data with fixed seed
  data <- generate_plm_iv_chernozhukov(n = n, seed = rep)

  results <- list()

  for (K in K_values) {
    K_label <- if (K == n) "n" else as.character(K)

    # --- Standard DML2 (tune lambda K times) ---
    start_std <- Sys.time()
    if (K == n) {
      # For K=n, standard approach still tunes on full data (same as Velez for LOO)
      # But we use dml2_iv structure with K=n for consistency
      result_std <- dml2_loo(data$Y, data$D, data$Z, learner = "lasso", seed = rep)
      lambdas_std <- rep(result_std$lambda, n)  # Single lambda repeated
    } else {
      result_std <- dml2_iv(data$Y, data$D, data$Z, K = K, learner = "lasso", seed = rep)
      lambdas_std <- result_std$lambdas  # K lambdas
    }
    end_std <- Sys.time()
    runtime_std <- as.numeric(difftime(end_std, start_std, units = "secs"))

    # --- Velez DML2 (tune lambda once on all data) ---
    start_av <- Sys.time()
    result_av <- dml2_AV_iv(data$Y, data$D, data$Z, K = K, learner = "lasso", seed = rep)
    end_av <- Sys.time()
    runtime_av <- as.numeric(difftime(end_av, start_av, units = "secs"))

    # Store results
    results[[paste0("std_K_", K_label)]] <- list(
      theta = result_std$theta_hat,
      se = result_std$se,
      ci = result_std$ci,
      runtime = runtime_std,
      lambdas = lambdas_std
    )

    results[[paste0("av_K_", K_label)]] <- list(
      theta = result_av$theta_hat,
      se = result_av$se,
      ci = result_av$ci,
      runtime = runtime_av,
      lambda = result_av$lambda
    )
  }

  # Oracle IV (baseline)
  oracle_result <- oracle_iv(data$Y, data$D, data$g0_Z)
  results[["oracle"]] <- list(
    theta = oracle_result$theta_hat,
    se = oracle_result$se,
    ci = oracle_result$ci
  )

  results
}

#' Run full comparison simulation with parallel processing
#'
#' @param n_reps Number of replications
#' @param n Sample size
#' @param p Number of instruments
#' @param theta0 True parameter
#' @param K_values Vector of K values
#' @param n_cores Number of cores (NULL for auto-detect)
#' @return List with results for both methods
run_simulation_1b_comparison <- function(n_reps = 500, n = 1000, p = 200, theta0 = 0,
                                          K_values = c(1, 5, 10, 1000), n_cores = NULL) {

  # Replace 1000 with n if present
  K_values <- ifelse(K_values == 1000, n, K_values)
  K_labels <- sapply(K_values, function(k) if (k == n) "n" else as.character(k))

  cat(paste(rep("=", 70), collapse = ""), "\n")
  cat("SIMULATION 1b COMPARISON: Standard DML2 vs Velez DML2\n")
  cat("(Chernozhukov Settings: p=200, n=1000)\n")
  cat(paste(rep("=", 70), collapse = ""), "\n")
  cat(sprintf("n = %d, p = %d, theta0 = %.2f\n", n, p, theta0))
  cat(sprintf("K values: %s\n", paste(K_labels, collapse = ", ")))
  cat(sprintf("Number of replications: %d\n", n_reps))

  if (is.null(n_cores)) n_cores <- max(1, parallel::detectCores() - 1)
  cat(sprintf("Using %d cores for parallel processing\n", n_cores))
  cat(paste(rep("=", 70), collapse = ""), "\n\n")

  n_K <- length(K_values)

  cat("Running replications in parallel...\n")
  start_time <- Sys.time()

  # Setup parallel cluster
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl))

  # Export functions
  parallel::clusterExport(cl, c("run_single_replication_comparison",
                                 "generate_plm_iv_chernozhukov", "generate_plm_iv",
                                 "oracle_iv", "dml2_iv", "dml2_AV_iv", "dml2_loo",
                                 "create_folds", "estimate_first_stage_lasso"),
                          envir = globalenv())
  parallel::clusterExport(cl, c("n", "p", "theta0", "K_values"), envir = environment())
  parallel::clusterEvalQ(cl, { library(MASS); library(glmnet) })

  results_list <- parallel::parLapply(cl, 1:n_reps, function(rep) {
    tryCatch({
      run_single_replication_comparison(rep, n, p, theta0, K_values)
    }, error = function(e) {
      warning(sprintf("Replication %d failed: %s", rep, e$message))
      NULL
    })
  })

  end_time <- Sys.time()
  cat(sprintf("Completed in %.2f minutes\n\n", difftime(end_time, start_time, units = "mins")))

  # Process results - Standard DML2
  std_results <- process_method_results(results_list, K_values, K_labels, "std", n_reps, theta0, n)

  # Process results - Velez DML2
  av_results <- process_method_results(results_list, K_values, K_labels, "av", n_reps, theta0, n)

  # Process Oracle
  oracle_theta <- sapply(results_list, function(r) if (!is.null(r)) r$oracle$theta else NA)
  oracle_se <- sapply(results_list, function(r) if (!is.null(r)) r$oracle$se else NA)
  oracle_ci <- t(sapply(results_list, function(r) if (!is.null(r)) r$oracle$ci else c(NA, NA)))
  oracle_metrics <- compute_metrics(oracle_theta, theta0, oracle_ci)
  oracle_row <- format_metrics_row(oracle_metrics, "Oracle IV", K = NA, runtime = NA)

  # Combine results
  std_df <- rbind(oracle_row, std_results$results_df)
  av_df <- rbind(oracle_row, av_results$results_df)

  cat("\n=== STANDARD DML2 RESULTS ===\n")
  print_results_table(std_df)

  cat("\n=== VELEZ DML2 RESULTS ===\n")
  print_results_table(av_df)

  list(
    standard = list(
      results = std_df,
      theta_estimates = std_results$theta_estimates,
      runtime = std_results$runtime,
      lambdas = std_results$lambdas
    ),
    velez = list(
      results = av_df,
      theta_estimates = av_results$theta_estimates,
      runtime = av_results$runtime,
      lambdas = av_results$lambdas
    ),
    oracle = list(theta = oracle_theta),
    theta0 = theta0,
    n_reps = n_reps,
    K_values = K_values,
    K_labels = K_labels,
    settings = list(n = n, p = p)
  )
}

#' Process results for one method (Standard or Velez)
process_method_results <- function(results_list, K_values, K_labels, method_prefix,
                                    n_reps, theta0, n) {
  n_K <- length(K_values)

  # Initialize storage
  theta_estimates <- matrix(NA, n_reps, n_K)
  se_estimates <- matrix(NA, n_reps, n_K)
  ci_lower <- matrix(NA, n_reps, n_K)
  ci_upper <- matrix(NA, n_reps, n_K)
  runtime <- matrix(NA, n_reps, n_K)
  lambdas <- vector("list", n_K)
  names(lambdas) <- paste0("K_", K_labels)

  for (k_idx in 1:n_K) {
    K <- K_values[k_idx]
    K_label <- K_labels[k_idx]
    key <- paste0(method_prefix, "_K_", K_label)

    # Initialize lambda storage for this K
    if (method_prefix == "std") {
      lambdas[[k_idx]] <- matrix(NA, n_reps, K)
    } else {
      lambdas[[k_idx]] <- numeric(n_reps)
    }

    for (rep in 1:n_reps) {
      result <- results_list[[rep]]
      if (!is.null(result) && !is.null(result[[key]])) {
        theta_estimates[rep, k_idx] <- result[[key]]$theta
        se_estimates[rep, k_idx] <- result[[key]]$se
        ci_lower[rep, k_idx] <- result[[key]]$ci[1]
        ci_upper[rep, k_idx] <- result[[key]]$ci[2]
        runtime[rep, k_idx] <- result[[key]]$runtime

        # Collect lambdas
        if (method_prefix == "std" && !is.null(result[[key]]$lambdas)) {
          lambdas[[k_idx]][rep, ] <- result[[key]]$lambdas
        } else if (method_prefix == "av" && !is.null(result[[key]]$lambda)) {
          lambdas[[k_idx]][rep] <- result[[key]]$lambda
        }
      }
    }
  }

  # Compute metrics for each K
  results_list_metrics <- list()
  method_name <- if (method_prefix == "std") "DML2 (Standard)" else "DML2 (Velez)"

  for (k_idx in 1:n_K) {
    ci_matrix <- cbind(ci_lower[, k_idx], ci_upper[, k_idx])
    metrics <- compute_metrics(theta_estimates[, k_idx], theta0, ci_matrix)
    mean_runtime <- mean(runtime[, k_idx], na.rm = TRUE)
    results_list_metrics[[k_idx]] <- format_metrics_row(
      metrics, method_name, K = K_labels[k_idx], runtime = mean_runtime
    )
  }

  results_df <- do.call(rbind, results_list_metrics)

  list(
    results_df = results_df,
    theta_estimates = theta_estimates,
    runtime = runtime,
    lambdas = lambdas
  )
}

#' Plot lambda comparison (4-panel by K)
plot_lambda_comparison <- function(sim_results, save_path = NULL) {
  K_values <- sim_results$K_values
  K_labels <- sim_results$K_labels
  n_K <- length(K_values)
  n <- sim_results$settings$n

  if (!is.null(save_path)) png(save_path, width = 1000, height = 800, res = 120)

  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

  colors <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3")

  for (k_idx in 1:n_K) {
    K_label <- K_labels[k_idx]

    # Standard DML2 lambdas (pool all K lambdas across replications)
    lambdas_std <- as.vector(sim_results$standard$lambdas[[k_idx]])
    lambdas_std <- lambdas_std[!is.na(lambdas_std)]

    # Velez DML2 lambdas (one per replication)
    lambdas_av <- sim_results$velez$lambdas[[k_idx]]
    lambdas_av <- lambdas_av[!is.na(lambdas_av)]

    if (length(lambdas_std) > 0 && length(lambdas_av) > 0) {
      # Compute densities
      d_std <- density(lambdas_std)
      d_av <- density(lambdas_av)

      xlim <- range(c(d_std$x, d_av$x))
      ylim <- range(c(d_std$y, d_av$y))

      plot(d_std, col = colors[k_idx], lwd = 2, lty = 1,
           main = paste0("K = ", K_label),
           xlab = expression(lambda), ylab = "Density",
           xlim = xlim, ylim = ylim)
      lines(d_av, col = colors[k_idx], lwd = 2, lty = 2)

      legend("topright",
             legend = c("Standard (K tunes)", "Velez (1 tune)"),
             lty = c(1, 2), lwd = 2, col = colors[k_idx], bty = "n", cex = 0.8)
    }
  }

  if (!is.null(save_path)) {
    dev.off()
    cat(sprintf("Lambda comparison figure saved to: %s\n", save_path))
  }
}
