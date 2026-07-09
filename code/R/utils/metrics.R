#' =============================================================================
#' Simulation Metrics
#' Computes bias, MSE, coverage, and other statistics from simulation results
#' =============================================================================

#' Compute simulation metrics from a vector of estimates
#'
#' @param theta_estimates Vector of estimates from simulation replications
#' @param theta0 True parameter value
#' @param ci_matrix Matrix of confidence intervals (n_reps x 2)
#' @return List with bias, mse, coverage, etc.
#'
#' NOTE: Bias is computed as |MEAN BIAS|:
#'       Bias = |mean(theta_hat_r - theta0)| = |(1/R) * sum(theta_hat_r - theta0)|
#'       This is the absolute value of the signed mean bias.
#'       MAB (Mean Absolute Bias) is also computed for reference.
compute_metrics <- function(theta_estimates, theta0, ci_matrix = NULL) {

  n_reps <- length(theta_estimates)

  # Remove NA values for robust computation
  valid_idx <- !is.na(theta_estimates)
  theta_valid <- theta_estimates[valid_idx]

  # Signed bias: (1/R) * sum(theta_hat - theta0)
  signed_bias <- mean(theta_valid - theta0)

  # |Bias|: Absolute value of signed mean bias (PRIMARY METRIC)
  bias <- abs(signed_bias)

  # Mean Absolute Bias (MAB) - for reference
  mab <- mean(abs(theta_valid - theta0))

  # Median Absolute Bias
  median_bias <- median(abs(theta_valid - theta0))

  # Standard deviation of estimates
  std_dev <- sd(theta_valid)

  # MSE = (1/R) * sum((theta_hat - theta0)^2)
  mse <- mean((theta_valid - theta0)^2)

  # Coverage (if CI provided)
  if (!is.null(ci_matrix)) {
    ci_valid <- ci_matrix[valid_idx, , drop = FALSE]
    coverage <- mean(ci_valid[, 1] <= theta0 & theta0 <= ci_valid[, 2], na.rm = TRUE)
  } else {
    coverage <- NA
  }

  list(
    bias = bias,               # |Bias| = |mean(theta_hat - theta0)| (PRIMARY)
    signed_bias = signed_bias, # Signed mean bias
    mab = mab,                 # Mean Absolute Bias (for reference)
    median_bias = median_bias, # Median Absolute Bias
    std_dev = std_dev,
    mse = mse,
    coverage = coverage,
    n_reps = n_reps,
    n_valid = sum(valid_idx),
    mean_estimate = mean(theta_valid)
  )
}

#' Format metrics as a data frame row
#'
#' @param metrics Output from compute_metrics
#' @param method Name of estimation method
#' @param K Number of folds
#' @param runtime Mean runtime in seconds (optional)
#' @return Data frame with one row
format_metrics_row <- function(metrics, method, K = NA, runtime = NA) {
  data.frame(
    Method = method,
    K = K,
    Bias = metrics$bias,           # |Bias| = |mean(theta_hat - theta0)|
    Std_Dev = metrics$std_dev,
    MSE = metrics$mse,
    Coverage = metrics$coverage,
    Runtime = runtime,             # Mean runtime in seconds
    stringsAsFactors = FALSE
  )
}

#' Print simulation results table
#'
#' @param results_df Data frame with simulation results
#' @param digits Number of decimal places
print_results_table <- function(results_df, digits = 4) {

  cat("\n")
  cat(paste(rep("=", 90), collapse = ""), "\n")
  cat("SIMULATION RESULTS (|Bias| = |mean(theta_hat - theta0)|)\n")
  cat(paste(rep("=", 90), collapse = ""), "\n\n")

  # Format numeric columns
  numeric_cols <- c("Bias", "Std_Dev", "MSE", "Coverage", "Runtime")
  for (col in numeric_cols) {
    if (col %in% names(results_df)) {
      results_df[[col]] <- round(results_df[[col]], digits)
    }
  }

  print(results_df, row.names = FALSE)
  cat("\n")
}

#' Create LaTeX table from results
#'
#' @param results_df Data frame with simulation results
#' @param caption Table caption
#' @param label Table label
#' @param digits Number of decimal places
#' @return Character string with LaTeX code
create_latex_table <- function(results_df, caption = "Simulation Results",
                                label = "tab:sim_results", digits = 4) {

  # Round numeric columns
  numeric_cols <- c("Bias", "Std_Dev", "MSE", "Coverage", "Runtime")
  for (col in numeric_cols) {
    if (col %in% names(results_df)) {
      results_df[[col]] <- round(results_df[[col]], digits)
    }
  }

  # Rename columns for LaTeX display
  col_names <- names(results_df)
  col_names[col_names == "Bias"] <- "$|\\text{Bias}|$"
  col_names[col_names == "Std_Dev"] <- "Std.\\ Dev."
  col_names[col_names == "Runtime"] <- "Runtime (s)"

  # Build LaTeX table
  n_cols <- ncol(results_df)
  col_align <- paste(c("l", rep("c", n_cols - 1)), collapse = "")

  latex <- c(
    "\\begin{table}[H]",
    "\\centering",
    sprintf("\\caption{%s}", caption),
    sprintf("\\label{%s}", label),
    sprintf("\\begin{tabular}{%s}", col_align),
    "\\toprule"
  )

  # Header row
  header <- paste(col_names, collapse = " & ")
  latex <- c(latex, paste0(header, " \\\\"), "\\midrule")

  # Data rows
  for (i in 1:nrow(results_df)) {
    row <- paste(as.character(results_df[i, ]), collapse = " & ")
    latex <- c(latex, paste0(row, " \\\\"))
  }

  latex <- c(latex, "\\bottomrule", "\\end{tabular}", "\\end{table}")

  paste(latex, collapse = "\n")
}

#' Run simulation and collect results
#'
#' @param n_reps Number of replications
#' @param dgp_function Function to generate data
#' @param estimator_function Function to estimate
#' @param theta0 True parameter value
#' @param ... Additional arguments passed to dgp_function and estimator_function
#' @param parallel Use parallel processing
#' @param n_cores Number of cores (NULL for auto-detect)
#' @param verbose Print progress
#' @return List with estimates, SEs, CIs, and metrics
run_simulation <- function(n_reps, dgp_function, estimator_function, theta0,
                            dgp_args = list(), est_args = list(),
                            parallel = FALSE, n_cores = NULL, verbose = TRUE) {

  if (parallel) {
    if (!requireNamespace("parallel", quietly = TRUE)) {
      warning("Package 'parallel' not available. Running sequentially.")
      parallel <- FALSE
    }
  }

  # Storage
  theta_estimates <- numeric(n_reps)
  se_estimates <- numeric(n_reps)
  ci_matrix <- matrix(NA, n_reps, 2)

  if (verbose) {
    cat(sprintf("Running %d replications...\n", n_reps))
    pb <- txtProgressBar(min = 0, max = n_reps, style = 3)
  }

  run_one_rep <- function(rep) {
    # Generate data
    dgp_args_rep <- dgp_args
    dgp_args_rep$seed <- rep  # Use replication number as seed for reproducibility
    data <- do.call(dgp_function, dgp_args_rep)

    # Estimate
    est_args_rep <- est_args
    est_args_rep$Y <- data$Y
    est_args_rep$D <- data$D
    est_args_rep$Z <- data$Z
    if ("g0_Z" %in% names(formals(estimator_function))) {
      est_args_rep$g0_Z <- data$g0_Z
    }

    result <- do.call(estimator_function, est_args_rep)

    c(result$theta_hat, result$se, result$ci[1], result$ci[2])
  }

  if (parallel) {
    if (is.null(n_cores)) {
      n_cores <- parallel::detectCores() - 1
    }
    cl <- parallel::makeCluster(n_cores)
    parallel::clusterExport(cl, c("dgp_function", "estimator_function",
                                   "dgp_args", "est_args"),
                            envir = environment())
    # Export required packages
    parallel::clusterEvalQ(cl, {
      library(MASS)
      library(glmnet)
    })

    results <- parallel::parLapply(cl, 1:n_reps, run_one_rep)
    parallel::stopCluster(cl)

    results <- do.call(rbind, results)
    theta_estimates <- results[, 1]
    se_estimates <- results[, 2]
    ci_matrix <- results[, 3:4]

  } else {
    for (rep in 1:n_reps) {
      result <- run_one_rep(rep)
      theta_estimates[rep] <- result[1]
      se_estimates[rep] <- result[2]
      ci_matrix[rep, ] <- result[3:4]

      if (verbose) setTxtProgressBar(pb, rep)
    }
  }

  if (verbose) {
    close(pb)
    cat("Done.\n")
  }

  # Compute metrics
  metrics <- compute_metrics(theta_estimates, theta0, ci_matrix)

  list(
    theta_estimates = theta_estimates,
    se_estimates = se_estimates,
    ci_matrix = ci_matrix,
    metrics = metrics,
    theta0 = theta0,
    n_reps = n_reps
  )
}

#' Plot histogram of estimates
#'
#' @param estimates Vector of estimates
#' @param theta0 True parameter value
#' @param method Method name for title
#' @param oracle_estimates Optional oracle estimates for comparison
plot_estimates_histogram <- function(estimates, theta0, method = "",
                                      oracle_estimates = NULL) {

  # Determine x-axis range
  all_estimates <- if (!is.null(oracle_estimates)) {
    c(estimates, oracle_estimates)
  } else {
    estimates
  }
  xlim <- range(all_estimates, na.rm = TRUE)
  xlim <- xlim + c(-0.1, 0.1) * diff(xlim)

  # Plot histogram
  hist(estimates, breaks = 30, main = paste("Distribution of", method, "Estimates"),
       xlab = expression(hat(theta)), col = "orange", border = "white",
       xlim = xlim, freq = FALSE)

  # Add oracle distribution if provided
  if (!is.null(oracle_estimates)) {
    hist(oracle_estimates, breaks = 30, add = TRUE, col = rgb(0, 0, 1, 0.5),
         border = "white", freq = FALSE)
  }

  # Add vertical line at true value
  abline(v = theta0, col = "red", lwd = 2, lty = 2)

  # Add vertical line at mean estimate
  abline(v = mean(estimates), col = "orange", lwd = 2)

  # Legend
  legend_items <- c(method, paste("True theta =", theta0), "Mean estimate")
  legend_colors <- c("orange", "red", "orange")
  legend_lty <- c(NA, 2, 1)
  legend_pch <- c(15, NA, NA)

  if (!is.null(oracle_estimates)) {
    legend_items <- c("Oracle", legend_items)
    legend_colors <- c("blue", legend_colors)
    legend_lty <- c(NA, legend_lty)
    legend_pch <- c(15, legend_pch)
  }

  legend("topright", legend = legend_items, col = legend_colors,
         lty = legend_lty, pch = legend_pch, bty = "n")
}
