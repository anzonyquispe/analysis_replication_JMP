#' =============================================================================
#' DML Estimators for PLM-IV
#' Implements DML1 and DML2 as defined in Chernozhukov et al. (2018)
#' and Velez (2026)
#' =============================================================================
#'
#' DML1: Solve moment conditions within each fold, then average theta estimates
#'       theta_hat_1 = K^{-1} * sum_k(theta_tilde_k)
#'
#' DML2: Average moment conditions across folds, then solve
#'       theta_hat_2 = [sum_k sum_{i in I_k} D_hat_i * (D_i - D_hat_i)]^{-1}
#'                   * [sum_k sum_{i in I_k} D_hat_i * Y_i]
#'
#' Neyman Orthogonal Score for IV:
#'   m(W; theta, eta) = (Y - theta*D) * (D_hat - E[D_hat|X])
#'   Simplified for no X: m(W; theta, eta) = D_hat * (Y - theta*D)

library(glmnet)

#' Create K-fold partition
#'
#' @param n Sample size
#' @param K Number of folds
#' @param seed Random seed (optional)
#' @return List of fold indices
create_folds <- function(n, K, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  if (K == 1) {
    # No cross-fitting: use all data
    return(list(1:n))
  }

  if (K == n) {
    # Leave-one-out: each observation is its own fold
    return(lapply(1:n, function(i) i))
  }

  # Standard K-fold
  indices <- sample(1:n)
  fold_size <- floor(n / K)
  folds <- vector("list", K)

  for (k in 1:K) {
    start_idx <- (k - 1) * fold_size + 1
    end_idx <- if (k == K) n else k * fold_size
    folds[[k]] <- indices[start_idx:end_idx]
  }

  folds
}

#' Estimate first-stage with LASSO
#'
#' @param D Treatment variable (train)
#' @param Z Instruments (train)
#' @param Z_pred Instruments for prediction
#' @param lambda LASSO penalty (NULL for CV)
#' @return Predicted D_hat
estimate_first_stage_lasso <- function(D, Z, Z_pred, lambda = NULL) {
  if (is.null(lambda)) {
    # Use cross-validation to select lambda
    cv_fit <- cv.glmnet(Z, D, alpha = 1, nfolds = 5)
    lambda <- cv_fit$lambda.min
  }

  fit <- glmnet(Z, D, alpha = 1, lambda = lambda)
  D_hat <- predict(fit, newx = Z_pred, s = lambda)

  list(D_hat = as.vector(D_hat), lambda = lambda)
}

#' Estimate first-stage with XGBoost
#'
#' @param D Treatment variable (train)
#' @param Z Instruments (train)
#' @param Z_pred Instruments for prediction
#' @param params XGBoost parameters
#' @return Predicted D_hat
estimate_first_stage_xgb <- function(D, Z, Z_pred, params = NULL) {
  if (!requireNamespace("xgboost", quietly = TRUE)) {
    stop("Package 'xgboost' required for boosted trees")
  }

  if (is.null(params)) {
    params <- list(
      max_depth = 4,
      eta = 0.1,
      objective = "reg:squarederror",
      nthread = 1
    )
  }

  dtrain <- xgboost::xgb.DMatrix(data = Z, label = D)
  dpred <- xgboost::xgb.DMatrix(data = Z_pred)

  # Early stopping with validation
  n_train <- nrow(Z)
  n_val <- floor(0.2 * n_train)
  val_idx <- sample(1:n_train, n_val)
  train_idx <- setdiff(1:n_train, val_idx)

  dtrain_sub <- xgboost::xgb.DMatrix(data = Z[train_idx, , drop = FALSE], label = D[train_idx])
  dval <- xgboost::xgb.DMatrix(data = Z[val_idx, , drop = FALSE], label = D[val_idx])

  evals <- list(train = dtrain_sub, val = dval)

  fit <- xgboost::xgb.train(
    params = params,
    data = dtrain_sub,
    nrounds = 500,
    evals = evals,
    early_stopping_rounds = 20,
    verbose = 0
  )

  # Get best iteration (use 100 as fallback if NULL)
  best_iter <- fit$best_iteration
  if (is.null(best_iter) || best_iter < 1) {
    best_iter <- 100
  }

  # Refit on full training data with optimal rounds
  fit_full <- xgboost::xgb.train(
    params = params,
    data = dtrain,
    nrounds = best_iter,
    verbose = 0
  )

  D_hat <- predict(fit_full, dpred)
  list(D_hat = D_hat, nrounds = best_iter)
}

#' Estimate first-stage with OLS (for SSIV)
#'
#' @param D Treatment variable (train)
#' @param Z Instruments (train)
#' @param Z_pred Instruments for prediction
#' @return Predicted D_hat
estimate_first_stage_ols <- function(D, Z, Z_pred) {
  fit <- lm(D ~ Z)
  D_hat <- cbind(1, Z_pred) %*% coef(fit)
  list(D_hat = as.vector(D_hat))
}

#' DML1 Estimator for PLM-IV
#'
#' @param Y Outcome
#' @param D Treatment
#' @param Z Instruments
#' @param K Number of folds
#' @param learner "lasso", "xgb", or "ols"
#' @param lambda LASSO penalty (NULL for CV, only if learner="lasso")
#' @param seed Random seed for fold creation
#' @return List with estimate, SE, CI, and fold-specific estimates
dml1_iv <- function(Y, D, Z, K, learner = "lasso", lambda = NULL, seed = NULL) {

  n <- length(Y)
  folds <- create_folds(n, K, seed = seed)

  # Storage for fold-specific estimates
  theta_tilde <- numeric(K)
  D_hat_all <- numeric(n)

  for (k in 1:K) {
    # Fold indices
    test_idx <- folds[[k]]
    train_idx <- setdiff(1:n, test_idx)

    if (K == 1) {
      # No cross-fitting: use all data for both training and prediction
      train_idx <- 1:n
      test_idx <- 1:n
    }

    # Estimate first stage on training data
    if (learner == "lasso") {
      fs <- estimate_first_stage_lasso(D[train_idx], Z[train_idx, , drop = FALSE],
                                       Z[test_idx, , drop = FALSE], lambda)
    } else if (learner == "xgb") {
      fs <- estimate_first_stage_xgb(D[train_idx], Z[train_idx, , drop = FALSE],
                                     Z[test_idx, , drop = FALSE])
    } else if (learner == "ols") {
      fs <- estimate_first_stage_ols(D[train_idx], Z[train_idx, , drop = FALSE],
                                     Z[test_idx, , drop = FALSE])
    } else {
      stop("Unknown learner: ", learner)
    }

    D_hat_k <- fs$D_hat
    D_hat_all[test_idx] <- D_hat_k

    # Solve for theta_tilde_k within fold k
    # theta_tilde_k = [sum D_hat_i * D_i]^{-1} * [sum D_hat_i * Y_i]
    # Using Neyman orthogonal score: D_hat * (Y - theta * D) = 0
    # => theta = (sum D_hat * Y) / (sum D_hat * D)
    Y_k <- Y[test_idx]
    D_k <- D[test_idx]

    numerator <- sum(D_hat_k * Y_k)
    denominator <- sum(D_hat_k * D_k)
    theta_tilde[k] <- numerator / denominator
  }

  # DML1: Average fold-specific estimates
  theta_hat <- mean(theta_tilde)

  # Compute standard error using influence function
  # psi_i = D_hat_i * (Y_i - theta_hat * D_i)
  psi <- D_hat_all * (Y - theta_hat * D)
  J <- mean(D_hat_all * D)  # Jacobian
  se <- sqrt(mean(psi^2)) / (abs(J) * sqrt(n))

  # 95% CI
  ci_lower <- theta_hat - 1.96 * se
  ci_upper <- theta_hat + 1.96 * se

  list(
    theta_hat = theta_hat,
    se = se,
    ci = c(ci_lower, ci_upper),
    theta_tilde = theta_tilde,
    D_hat = D_hat_all,
    K = K,
    method = "DML1"
  )
}

#' DML2 Estimator for PLM-IV (Standard - tunes lambda K times)
#'
#' @param Y Outcome
#' @param D Treatment
#' @param Z Instruments
#' @param K Number of folds
#' @param learner "lasso", "xgb", or "ols"
#' @param lambda LASSO penalty (NULL for CV, only if learner="lasso")
#' @param seed Random seed for fold creation
#' @return List with estimate, SE, CI, and lambdas (one per fold)
dml2_iv <- function(Y, D, Z, K, learner = "lasso", lambda = NULL, seed = NULL) {

  n <- length(Y)
  folds <- create_folds(n, K, seed = seed)

  # Storage
  D_hat_all <- numeric(n)
  lambdas <- numeric(K)  # Store lambda from each fold

  for (k in 1:K) {
    # Fold indices
    test_idx <- folds[[k]]
    train_idx <- setdiff(1:n, test_idx)

    if (K == 1) {
      train_idx <- 1:n
      test_idx <- 1:n
    }

    # Estimate first stage on training data
    if (learner == "lasso") {
      fs <- estimate_first_stage_lasso(D[train_idx], Z[train_idx, , drop = FALSE],
                                       Z[test_idx, , drop = FALSE], lambda)
      lambdas[k] <- fs$lambda  # Collect lambda from this fold
    } else if (learner == "xgb") {
      fs <- estimate_first_stage_xgb(D[train_idx], Z[train_idx, , drop = FALSE],
                                     Z[test_idx, , drop = FALSE])
      lambdas[k] <- NA
    } else if (learner == "ols") {
      fs <- estimate_first_stage_ols(D[train_idx], Z[train_idx, , drop = FALSE],
                                     Z[test_idx, , drop = FALSE])
      lambdas[k] <- NA
    } else {
      stop("Unknown learner: ", learner)
    }

    D_hat_all[test_idx] <- fs$D_hat
  }

  # DML2: Solve averaged moment condition
  # theta_hat = [sum D_hat_i * D_i]^{-1} * [sum D_hat_i * Y_i]
  numerator <- sum(D_hat_all * Y)
  denominator <- sum(D_hat_all * D)
  theta_hat <- numerator / denominator

  # Compute standard error using influence function
  psi <- D_hat_all * (Y - theta_hat * D)
  J <- mean(D_hat_all * D)
  se <- sqrt(mean(psi^2)) / (abs(J) * sqrt(n))

  # 95% CI
  ci_lower <- theta_hat - 1.96 * se
  ci_upper <- theta_hat + 1.96 * se

  list(
    theta_hat = theta_hat,
    se = se,
    ci = c(ci_lower, ci_upper),
    D_hat = D_hat_all,
    K = K,
    method = "DML2",
    lambdas = lambdas  # K lambdas (one per fold)
  )
}

#' DML2 with Velez (2026) Tuning Strategy - Section 5.2
#'
#' Tunes lambda ONCE on ALL data before K-fold cross-fitting.
#' This is the recommended approach from Velez (2026) Section 5.2.
#'
#' @param Y Outcome
#' @param D Treatment
#' @param Z Instruments
#' @param K Number of folds
#' @param learner "lasso" only (Velez approach)
#' @param seed Random seed for reproducibility
#' @return List with estimate, SE, CI, and lambda
dml2_AV_iv <- function(Y, D, Z, K, learner = "lasso", seed = NULL) {

  n <- length(Y)

  # Step 1: Set seed for reproducibility
  if (!is.null(seed)) set.seed(seed)

  # Step 2: Tune lambda ONCE on ALL data (Velez Section 5.2)
  cv_fit <- cv.glmnet(Z, D, alpha = 1, nfolds = 10)
  lambda_fixed <- cv_fit$lambda.min

  # Step 3: Create folds (reset seed for consistent fold creation)
  if (!is.null(seed)) set.seed(seed)
  folds <- create_folds(n, K, seed = NULL)  # seed already set above

  # Storage
  D_hat_all <- numeric(n)

  # Step 4: K-fold cross-fitting with FIXED lambda
  for (k in 1:K) {
    test_idx <- folds[[k]]
    train_idx <- setdiff(1:n, test_idx)

    if (K == 1) {
      train_idx <- 1:n
      test_idx <- 1:n
    }

    # Use fixed lambda (no re-tuning per fold)
    fit <- glmnet(Z[train_idx, , drop = FALSE], D[train_idx], alpha = 1, lambda = lambda_fixed)
    D_hat_all[test_idx] <- as.vector(predict(fit, newx = Z[test_idx, , drop = FALSE], s = lambda_fixed))
  }

  # DML2: Solve averaged moment condition
  numerator <- sum(D_hat_all * Y)
  denominator <- sum(D_hat_all * D)
  theta_hat <- numerator / denominator

  # Compute standard error using influence function
  psi <- D_hat_all * (Y - theta_hat * D)
  J <- mean(D_hat_all * D)
  se <- sqrt(mean(psi^2)) / (abs(J) * sqrt(n))

  # 95% CI
  ci_lower <- theta_hat - 1.96 * se
  ci_upper <- theta_hat + 1.96 * se

  list(
    theta_hat = theta_hat,
    se = se,
    ci = c(ci_lower, ci_upper),
    D_hat = D_hat_all,
    K = K,
    method = "DML2-AV",
    lambda = lambda_fixed,
    lambdas = lambda_fixed  # Single lambda (same value for consistency)
  )
}

#' DML2 with K=n (Leave-One-Out) - Velez Section 5.2
#'
#' Uses single tuning of lambda on full data, then LOO estimation
#'
#' @param Y Outcome
#' @param D Treatment
#' @param Z Instruments
#' @param learner "lasso" or "ols"
#' @param seed Random seed for reproducibility
#' @return List with estimate, SE, CI
dml2_loo <- function(Y, D, Z, learner = "lasso", seed = NULL) {

  n <- length(Y)

  # Step 1: Set seed for reproducibility
  if (!is.null(seed)) set.seed(seed)

  # Step 2: Tune lambda using ALL data (Velez Section 5.2)
  if (learner == "lasso") {
    cv_fit <- cv.glmnet(Z, D, alpha = 1, nfolds = 10)
    lambda_fixed <- cv_fit$lambda.min
  }

  # Step 2: Leave-one-out estimation
  D_hat_all <- numeric(n)

  for (i in 1:n) {
    train_idx <- setdiff(1:n, i)

    if (learner == "lasso") {
      # Use fixed lambda from Step 1
      fit <- glmnet(Z[train_idx, , drop = FALSE], D[train_idx], alpha = 1, lambda = lambda_fixed)
      D_hat_all[i] <- predict(fit, newx = Z[i, , drop = FALSE], s = lambda_fixed)
    } else if (learner == "ols") {
      fit <- lm(D[train_idx] ~ Z[train_idx, , drop = FALSE])
      D_hat_all[i] <- cbind(1, Z[i, , drop = FALSE]) %*% coef(fit)
    }
  }

  # DML2 estimator
  numerator <- sum(D_hat_all * Y)
  denominator <- sum(D_hat_all * D)
  theta_hat <- numerator / denominator

  # Standard error
  psi <- D_hat_all * (Y - theta_hat * D)
  J <- mean(D_hat_all * D)
  se <- sqrt(mean(psi^2)) / (abs(J) * sqrt(n))

  # 95% CI
  ci_lower <- theta_hat - 1.96 * se
  ci_upper <- theta_hat + 1.96 * se

  list(
    theta_hat = theta_hat,
    se = se,
    ci = c(ci_lower, ci_upper),
    D_hat = D_hat_all,
    K = n,
    method = "DML2-LOO",
    lambda = if (learner == "lasso") lambda_fixed else NA
  )
}

#' DML1 with K=n (Leave-One-Out)
#'
#' Note: As per Velez, DML1 with K=n may not work well when Lambda != 0
#'
#' @param Y Outcome
#' @param D Treatment
#' @param Z Instruments
#' @param learner "lasso" or "ols"
#' @return List with estimate, SE, CI
dml1_loo <- function(Y, D, Z, learner = "lasso") {

  n <- length(Y)

  # Step 1: Tune lambda using ALL data
  if (learner == "lasso") {
    cv_fit <- cv.glmnet(Z, D, alpha = 1, nfolds = 10)
    lambda_fixed <- cv_fit$lambda.min
  }

  # Step 2: Leave-one-out estimation
  D_hat_all <- numeric(n)
  theta_tilde <- numeric(n)

  for (i in 1:n) {
    train_idx <- setdiff(1:n, i)

    if (learner == "lasso") {
      fit <- glmnet(Z[train_idx, , drop = FALSE], D[train_idx], alpha = 1, lambda = lambda_fixed)
      D_hat_all[i] <- predict(fit, newx = Z[i, , drop = FALSE], s = lambda_fixed)
    } else if (learner == "ols") {
      fit <- lm(D[train_idx] ~ Z[train_idx, , drop = FALSE])
      D_hat_all[i] <- cbind(1, Z[i, , drop = FALSE]) %*% coef(fit)
    }

    # DML1: Solve within each "fold" (single observation)
    # theta_tilde_i = Y_i / D_i when D_hat_i is used as instrument
    # But for single observation, we use: theta_tilde_i = (D_hat_i * Y_i) / (D_hat_i * D_i)
    theta_tilde[i] <- (D_hat_all[i] * Y[i]) / (D_hat_all[i] * D[i])
  }

  # DML1: Average
  theta_hat <- mean(theta_tilde)

  # Standard error
  psi <- D_hat_all * (Y - theta_hat * D)
  J <- mean(D_hat_all * D)
  se <- sqrt(mean(psi^2)) / (abs(J) * sqrt(n))

  # 95% CI
  ci_lower <- theta_hat - 1.96 * se
  ci_upper <- theta_hat + 1.96 * se

  list(
    theta_hat = theta_hat,
    se = se,
    ci = c(ci_lower, ci_upper),
    theta_tilde = theta_tilde,
    D_hat = D_hat_all,
    K = n,
    method = "DML1-LOO",
    lambda = if (learner == "lasso") lambda_fixed else NA
  )
}

#' Oracle IV Estimator (uses true g0)
#'
#' @param Y Outcome
#' @param D Treatment
#' @param g0_Z True first-stage predictions
#' @return List with estimate, SE, CI
oracle_iv <- function(Y, D, g0_Z) {

  n <- length(Y)

  # IV estimator: theta = (sum g0_Z * Y) / (sum g0_Z * D)
  numerator <- sum(g0_Z * Y)
  denominator <- sum(g0_Z * D)
  theta_hat <- numerator / denominator

  # Standard error
  psi <- g0_Z * (Y - theta_hat * D)
  J <- mean(g0_Z * D)
  se <- sqrt(mean(psi^2)) / (abs(J) * sqrt(n))

  # 95% CI
  ci_lower <- theta_hat - 1.96 * se
  ci_upper <- theta_hat + 1.96 * se

  list(
    theta_hat = theta_hat,
    se = se,
    ci = c(ci_lower, ci_upper),
    method = "Oracle IV"
  )
}

#' 2SLS Estimator
#'
#' @param Y Outcome
#' @param D Treatment
#' @param Z Instruments
#' @return List with estimate, SE, CI
tsls <- function(Y, D, Z) {

  n <- length(Y)

  # First stage: D on Z
  first_stage <- lm(D ~ Z)
  D_hat <- fitted(first_stage)

  # Second stage: Y on D_hat
  numerator <- sum(D_hat * Y)
  denominator <- sum(D_hat * D)
  theta_hat <- numerator / denominator

  # Standard error (homoskedastic)
  residuals <- Y - theta_hat * D
  sigma2 <- sum(residuals^2) / (n - 1)
  se <- sqrt(sigma2 / sum(D_hat^2))

  # 95% CI
  ci_lower <- theta_hat - 1.96 * se
  ci_upper <- theta_hat + 1.96 * se

  list(
    theta_hat = theta_hat,
    se = se,
    ci = c(ci_lower, ci_upper),
    D_hat = D_hat,
    method = "2SLS"
  )
}
