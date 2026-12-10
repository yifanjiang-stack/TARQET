# Evaluate pinball loss. Returns one numeric loss per residual.
# r: length-n numeric residual vector
# tau: scalar quantile in (0,1)
check_loss <- function(r, tau) ifelse(r >= 0, tau * r, (tau - 1) * r)

# Fit the pooled anchor. Returns p slopes, M+1 group intercepts, p centers/scales and iteration
#   count.
# Xt: numeric target design matrix, nT by p, without intercept
# yt: numeric response vector of length nT
# Xs_list: list of M source design matrices, n_k by p each, without intercept
# ys_list: list of M response vectors, length n_k each, in matching order
# tau0: scalar target quantile in (0,1)
# taustar_vec: M numeric source quantiles in (0,1), in Xs_list order
# standardize: logical scalar enabling centering and scaling of predictors
# rho: positive scalar ADMM penalty
# max_iter: positive integer iteration limit
# tol: nonnegative scalar threshold for mean absolute primal residual
# verbose: logical scalar enabling progress messages
atrans_qr_pooled_multi_fast <- function(
    Xt, yt, Xs_list, ys_list,
    tau0, taustar_vec,
    standardize = FALSE,
    rho = 1.0,
    max_iter = 2000,
    tol = 1e-5,
    verbose = FALSE
) {
  stopifnot(length(Xs_list) == length(ys_list),
            length(taustar_vec) == length(Xs_list))
  K <- length(Xs_list) + 1
  p <- ncol(Xt)
  
  X_all <- c(list(Xt), Xs_list)
  y_all <- c(list(yt), ys_list)
  tau_all <- c(tau0, taustar_vec)
  
  nk <- sapply(y_all, length)
  N  <- sum(nk)
  X  <- do.call(rbind, X_all)
  y  <- unlist(y_all)
  # Expand one domain probability to its observation count. Returns an n-element numeric vector.
  # tau: scalar quantile in (0,1)
  # n: positive integer number of observations or draws
  tau_vec <- unlist(mapply(function(tau, n) rep(tau, n), tau_all, nk))
  

  cen <- rep(0, p); sc <- rep(1, p)
  if (standardize) {
    cen <- colMeans(X)
    sc  <- apply(X, 2, sd); sc[sc == 0] <- 1
    X   <- scale(X, center = cen, scale = sc)
  }
  

  Z <- matrix(0, nrow = N, ncol = K)
  idx <- c(0, cumsum(nk))
  for (k in 1:K) Z[(idx[k] + 1):idx[k + 1], k] <- 1
  
  # ---- 初始化 ----
  beta <- rep(0, p)
  b <- rep(0, K)
  r <- y - X %*% beta - Z %*% b
  u <- rep(0, N)
  c <- 1 / rho
  
  XtX <- crossprod(X);  cholX <- chol(XtX + diag(1e-6, p))
  ZtZ <- crossprod(Z);  cholZ <- chol(ZtZ + diag(1e-6, K))
  # Solve the cached Cholesky system. Returns the numeric solution with the same dimensions as
  #   v.
  # v: numeric right-hand side vector or single-column matrix with p rows
  ls_beta <- function(v) backsolve(cholX, forwardsolve(t(cholX), v))
  # Solve the cached Cholesky system. Returns the numeric solution with the same dimensions as
  #   v.
  # v: numeric right-hand side vector or single-column matrix with M+1 rows
  ls_b    <- function(v) backsolve(cholZ, forwardsolve(t(cholZ), v))
  
  # ---- ADMM ----
  for (iter in 1:max_iter) {
    v <- y - Z %*% b - r - u
    beta <- ls_beta(crossprod(X, v))
    
    v <- y - X %*% beta - r - u
    b <- ls_b(crossprod(Z, v))
    
    v <- y - X %*% beta - Z %*% b - u
    thr_pos <- c * tau_vec
    thr_neg <- c * (1 - tau_vec)
    r_new <- pmin(pmax(v - thr_pos, 0), v + thr_neg)
    
    u <- u + (r_new - (y - X %*% beta - Z %*% b))
    r <- r_new
    
    if (iter %% 50 == 0 || iter == 1) {
      r_norm <- mean(abs(y - X %*% beta - Z %*% b - r))
      if (verbose) message(sprintf("[iter=%d] resid=%.3e", iter, r_norm))
      if (r_norm < tol) break
    }
  }
  
  list(
    beta = as.numeric(beta),
    b_group = as.numeric(b),
    center = cen, scale = sc,
    iters = iter
  )
}


# Refit target slopes around the pooled offset. Returns beta and delta of length p+1, penalty
#   and fitted model objects.
# Xt: numeric target design matrix, nT by p, without intercept
# yt: numeric response vector of length nT
# tau0: scalar target quantile in (0,1)
# beta_tilde: p numeric initial slopes in target design order
# lambda_delta: numeric penalty, candidate penalty vector, or NULL for cross-validation
# nfolds: integer number of target cross-validation folds
# standardize: logical scalar enabling centering and scaling of predictors
# center: p numeric column means, in predictor order or NULL for the default branch
# scale: p positive column scales, in predictor order or NULL for the default branch
# verbose: logical scalar enabling progress messages
atrans_qr_correction_lasso_with_offset <- function(
    Xt, yt, tau0, beta_tilde,
    lambda_delta = NULL,
    nfolds = 5,
    standardize = FALSE,
    center = NULL, scale = NULL,
    verbose = TRUE
) {
  if (!requireNamespace("rqPen", quietly = TRUE))
    stop("Package 'rqPen' (v4.0+) is required.")
  
  X <- Xt; y <- yt
  if (standardize && !is.null(center) && !is.null(scale))
    X <- scale(X, center = center, scale = scale)
  
  offset_vec <- as.numeric(X %*% beta_tilde)
  y_adj <- y - offset_vec
  
  if (is.null(lambda_delta) || length(lambda_delta) > 1) {
    if (verbose) message("Performing CV quantile LASSO (rqPen >= 4.0)...")
    
    fit_cv <- rqPen::rq.pen.cv(
      x = X, y = y_adj,
      tau = tau0,
      penalty = "LASSO",
      lambda = lambda_delta,
      nfolds = nfolds,
      intercept = TRUE,
      alg = "fn"
    )
    
    lambda_opt <- fit_cv$btr$lambda
    if (verbose){message(sprintf("Selected lambda = %.6f", lambda_opt))}
    
    ## Step 2: refit using best λ
    fit_best <- rqPen::rq.pen(
      x = X, y = y_adj,
      tau = tau0,
      penalty = "LASSO",
      lambda = lambda_opt,
      intercept = TRUE,
      alg = "fn"
    )
    
    cf <- as.numeric(fit_best$models[[1]]$coefficients)
    delta0   <- cf[1]
    delta_sl <- cf[-1]
    beta_new <- beta_tilde + delta_sl
    
    res <- list(
      beta   = c(delta0, beta_new),
      delta  = c(delta0, delta_sl),
      lambda = lambda_opt,
      fit    = fit_best,
      cv_fit = fit_cv,
      cv     = TRUE
    )
    
  } else {
    lambda_val <- lambda_delta
    if (verbose)
      message(sprintf("Fitting quantile LASSO (rqPen >= 4.0) with lambda = %.5f", lambda_val))
    
    fit <- rqPen::rq.pen(
      x = X, y = y_adj,
      tau = tau0,
      penalty = "LASSO",
      lambda = lambda_val
    )
    
    cf <- as.numeric(fit$models[[1]]$coefficients)
    delta0   <- cf[1]
    delta_sl <- cf[-1]
    beta_new <- beta_tilde + delta_sl
    
    res <- list(
       beta   = c(delta0, beta_new),
      delta  = c(delta0, delta_sl),
      lambda = lambda_val,
      fit    = fit,
      cv     = FALSE
    )
  }
  
  return(res)
}




# Pool domains and refit on target observations. Returns beta and delta (p+1), group intercepts
#   (M+1), both fits and iteration count.
# Xt: numeric target design matrix, nT by p, without intercept
# yt: numeric response vector of length nT
# Xs_list: list of M source design matrices, n_k by p each, without intercept
# ys_list: list of M response vectors, length n_k each, in matching order
# tau0: scalar target quantile in (0,1)
# taustar_vec: M numeric source quantiles in (0,1), in Xs_list order
# lambda_delta: numeric penalty, candidate penalty vector, or NULL for cross-validation
# nfolds: integer number of target cross-validation folds
# standardize: logical scalar enabling centering and scaling of predictors
# rho: positive scalar ADMM penalty
# max_iter: positive integer iteration limit
# tol: nonnegative scalar threshold for mean absolute primal residual
# verbose: logical scalar enabling progress messages
atrans_qr_multi_fast <- function(
    Xt, yt, Xs_list, ys_list,
    tau0, taustar_vec,
    lambda_delta = NULL,
    nfolds = 5,
    standardize = FALSE,
    rho = 1.0,
    max_iter = 2000,
    tol = 1e-5,
    verbose = FALSE
) {
  # Step 1: pooled (共享斜率 + 组截距)
  step1 <- atrans_qr_pooled_multi_fast(
    Xt, yt, Xs_list, ys_list,
    tau0, taustar_vec,
    standardize = standardize,
    rho = rho,
    max_iter = max_iter,
    tol = tol,
    verbose = verbose
  )
  
  # Step 2: correction (LASSO + offset)
  step2 <- atrans_qr_correction_lasso_with_offset(
    Xt, yt, tau0,
    beta_tilde = step1$beta,
    lambda_delta = lambda_delta,
    nfolds = nfolds,
    standardize = standardize,
    center = step1$center, scale = step1$scale,
    verbose = verbose
  )
  
  list(
    beta = step2$beta,
    delta = step2$delta,
    b_group = step1$b_group,
    pooled = step1,
    correction = step2,
    iters_pooled = step1$iters
  )
}






