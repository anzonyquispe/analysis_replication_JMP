#' =============================================================================
#' DGP for Partial Linear IV Model (PLM-IV)
#' Based on Chernozhukov et al. Section 4.1
#' =============================================================================
#'
#' Model:
#'   Y = theta0 * D + epsilon
#'   D = g0(Z) + nu
#'   (epsilon, nu) independent of Z
#'
#' where:
#'   Z ~ N(0_p, 0.4*I_p + 0.6*iota_p*iota_p')
#'   (epsilon, nu)' ~ N(0, Sigma), Sigma_11 = Sigma_22 = 1, Sigma_12 = 0.6
#'   g0(Z) = Z'*pi0

library(MASS)

#' Generate PLM-IV data
#'
#' @param n Sample size
#' @param p Number of instruments
#' @param theta0 True parameter value
#' @param pi0 First-stage coefficients (vector of length p, or scalar for uniform)
#' @param rho Correlation between epsilon and nu
#' @param seed Random seed (optional)
#' @return List with Y, D, Z, and true parameters
generate_plm_iv <- function(n, p, theta0 = 0, pi0 = NULL, rho = 0.6, seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  # Default pi0: first 6 elements = 0.1, rest = 0 (Chernozhukov design)
  if (is.null(pi0)) {
    pi0 <- rep(0, p)
    pi0[1:min(6, p)] <- 0.1
  } else if (length(pi0) == 1) {
    # Scalar pi0: all elements equal
    pi0 <- rep(pi0, p)
  }

  # Generate Z ~ N(0_p, 0.4*I_p + 0.6*iota_p*iota_p')
  # Covariance matrix: Sigma_Z = 0.4*I + 0.6*ones*ones'
  mu_Z <- rep(0, p)
  Sigma_Z <- 0.4 * diag(p) + 0.6 * matrix(1, p, p)
  Z <- mvrnorm(n, mu_Z, Sigma_Z)

  # Generate (epsilon, nu)' ~ N(0, Sigma_error)
  Sigma_error <- matrix(c(1, rho, rho, 1), 2, 2)
  errors <- mvrnorm(n, c(0, 0), Sigma_error)
  epsilon <- errors[, 1]
  nu <- errors[, 2]

  # First stage: D = g0(Z) + nu
  g0_Z <- Z %*% pi0  # True first-stage function
  D <- as.vector(g0_Z) + nu

  # Second stage: Y = theta0 * D + epsilon
  Y <- theta0 * D + epsilon

  # Return data and true parameters
  list(
    Y = Y,
    D = D,
    Z = Z,
    theta0 = theta0,
    pi0 = pi0,
    g0_Z = as.vector(g0_Z),
    rho = rho,
    n = n,
    p = p
  )
}

#' Generate PLM-IV data with Chernozhukov (2018) Section 4.1 settings
#'
#' @param n Sample size (default 1000)
#' @param seed Random seed (optional)
#' @return List with Y, D, Z, and true parameters
generate_plm_iv_chernozhukov <- function(n = 1000, seed = NULL) {
  generate_plm_iv(
    n = n,
    p = 200,
    theta0 = 0,
    pi0 = c(rep(0.1, 6), rep(0, 194)),
    rho = 0.6,
    seed = seed
  )
}

#' Generate PLM-IV data for Simulations 2 & 3 (p=5, n=500)
#' Uses 3 non-zero coefficients out of 5
#'
#' @param n Sample size (default 500)
#' @param seed Random seed (optional)
#' @return List with Y, D, Z, and true parameters
generate_plm_iv_small <- function(n = 500, seed = NULL) {
  generate_plm_iv(
    n = n,
    p = 5,
    theta0 = 0,
    pi0 = c(0.1, 0.1, 0.1, 0, 0),  # 3 non-zero out of 5
    rho = 0.6,
    seed = seed
  )
}

#' Generate PLM-IV data for Simulations 4 & 5 (p=5, n=1000)
#' Uses 3 non-zero coefficients out of 5
#'
#' @param n Sample size (default 1000)
#' @param seed Random seed (optional)
#' @return List with Y, D, Z, and true parameters
generate_plm_iv_n1000 <- function(n = 1000, seed = NULL) {
  generate_plm_iv(
    n = n,
    p = 5,
    theta0 = 0,
    pi0 = c(0.1, 0.1, 0.1, 0, 0),  # 3 non-zero out of 5
    rho = 0.6,
    seed = seed
  )
}

#' Verify DGP properties
#'
#' @param data Output from generate_plm_iv
#' @param verbose Print results
#' @return List with verification statistics
verify_dgp <- function(data, verbose = TRUE) {

  Y <- data$Y
  D <- data$D
  Z <- data$Z
  theta0 <- data$theta0

  # Compute implied epsilon and nu
  epsilon_implied <- Y - theta0 * D
  nu_implied <- D - data$g0_Z

  results <- list(
    # Check means
    mean_Y = mean(Y),
    mean_D = mean(D),
    mean_Z = colMeans(Z),

    # Check variances
    var_epsilon = var(epsilon_implied),
    var_nu = var(nu_implied),

    # Check correlation
    cor_epsilon_nu = cor(epsilon_implied, nu_implied),

    # Check first stage fit
    first_stage_R2 = cor(D, data$g0_Z)^2
  )

  if (verbose) {
    cat("=== DGP Verification ===\n")
    cat(sprintf("E[Y] = %.4f (expected: %.4f)\n", results$mean_Y, theta0 * sum(data$pi0) * 0.6))
    cat(sprintf("E[D] = %.4f (expected: 0)\n", results$mean_D))
    cat(sprintf("Var(epsilon) = %.4f (expected: 1)\n", results$var_epsilon))
    cat(sprintf("Var(nu) = %.4f (expected: 1)\n", results$var_nu))
    cat(sprintf("Cor(epsilon, nu) = %.4f (expected: %.4f)\n", results$cor_epsilon_nu, data$rho))
    cat(sprintf("First-stage R^2 = %.4f\n", results$first_stage_R2))
  }

  results
}
