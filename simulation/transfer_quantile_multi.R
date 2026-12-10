# Dimensions used below: p counts predictors without the intercept, nT counts target rows,
# and n_m counts rows at source m. In the active-set routines q is one plus the number
# of active slopes. A contrast matrix has k rows, one per linear combination.


##  A-Trans-QR (Multi-source): pooled + active-set Newton

suppressPackageStartupMessages({
  library(MASS) 
})

## Kernels & bandwidth
# Evaluate the standard normal kernel elementwise. Return a numeric vector the length of u.
# u: numeric kernel evaluation points
.K <- function(u) dnorm(u)

# Return the scalar normal-reference bandwidth for r (0.1 for at most one observation).
# r: numeric residual vector of length n
.bandwidth_default <- function(r) {
  n <- length(r); if (n <= 1) return(0.1)
  1.06 * stats::sd(r) * n^(-1/5)
}

## Utility: soft threshold
# Apply soft thresholding elementwise. Return a numeric vector the length of z.
# z: numeric vector of values to shrink
# kappa: nonnegative numeric threshold, scalar or conformable with z
.soft_thresh <- function(z, kappa) sign(z) * pmax(abs(z) - kappa, 0)

# Return a when supplied and non-NULL, otherwise b, preserving the selected object type.
# a: candidate R object, possibly NULL
# b: fallback R object
`%||%` <- function(a, b) if (!is.null(a)) a else b

## Target-only score & J for quantile regression
## X must include intercept as the first column (all 1's)
# Compute target estimating-equation components. Return q-vector psi, q by q J and J_ridge,
# length-n residuals and density weights, and scalar h.
# X: numeric n by q design including the intercept
# y: numeric responses, one per design row
# beta: numeric length-q parameter vector, intercept first
# tau: scalar quantile in (0,1)
# h: positive scalar kernel bandwidth or NULL for the residual-based rule
# common_scalar: logical scalar selecting one mean density or individual kernel weights
# ridge: nonnegative scalar diagonal stabilization
.transfer_score_and_J <- function(X, y, beta, tau, h = NULL,
                            common_scalar = TRUE, ridge = 1e-6) {
  stopifnot(is.matrix(X), length(y) == nrow(X), length(beta) == ncol(X))
  n <- nrow(X)
  r <- as.numeric(y - X %*% beta)
  
  if (is.null(h) || !is.finite(h) || h <= 0) h <- .bandwidth_default(r)
  
  if (common_scalar) {
    ## single scalar density estimate at 0
    fhat <- mean(.K(r / h)) / h
    J <- (fhat / n) * crossprod(X)           # p x p
    fvec <- rep(fhat, n)
  } else {
    ## per-observation density weights at 0
    fvec <- .K(r / h) / h                    # length n
    # For integer target row i, return its q by q density-weighted design outer product.
    J <- Reduce(`+`, lapply(seq_len(n), function(i) {
      Xi <- X[i, , drop = FALSE]
      fvec[i] * t(Xi) %*% Xi
    })) / n
  }
  
  psi <- as.numeric( crossprod(X, (tau - as.numeric(y <= X %*% beta))) / n )
  J_ridge <- J + ridge * diag(ncol(X))
  list(psi = psi, J = J, J_ridge = J_ridge, residuals = r, fhat = fvec, h = h)
}

## One-step Newton on target estimating equation
# Take one ridge-stabilized target update. Return length-q coefficients, step and score, q by q
# J, bandwidth, length-n densities and residuals.
# X: numeric n by q design including the intercept
# y: numeric responses, one per design row
# tau: scalar quantile in (0,1)
# beta_init: numeric length-q initial coefficients in design order
# bandwidth: positive scalar kernel bandwidth or NULL for the residual-based rule
# common_scalar: logical scalar selecting one mean density or individual kernel weights
# ridge: nonnegative scalar diagonal stabilization
.transfer_newton_step <- function(X, y, tau, beta_init,
                               bandwidth = NULL,
                               common_scalar = TRUE,
                               ridge = 1e-6) {
  sc <- .transfer_score_and_J(X, y, beta_init, tau, h = bandwidth,
                        common_scalar = common_scalar, ridge = ridge)
  step <- solve(sc$J_ridge, sc$psi)
  beta_new <- as.numeric(beta_init + step)   # Newton: beta + J^{-1} * psi
  list(beta = beta_new, step = step, psi = sc$psi, J = sc$J,
       h = sc$h, fhat = sc$fhat, residuals = sc$residuals)
}

## Single-source pooled step
# Fit one source and one target with different intercepts. Return two scalar intercepts, p
# shared slopes, p centers and scales, and the length-(p+2) coefficient vector.
# Xt: numeric nT by p target design, predictors only
# yt: numeric target response, length nT
# Xs: numeric nS by p source design in target column order
# ys: numeric source response, length nS
# tau0: scalar target quantile in (0,1)
# taustar: scalar source quantile in (0,1)
# lambda: nonnegative scalar L1 penalty on slopes
# standardize: logical scalar selecting pooled centering and scaling
# eta0: positive scalar initial subgradient step
# max_iter: positive integer iteration cap
# tol: nonnegative scalar convergence tolerance on coefficient changes
# verbose: logical scalar enabling iteration messages
qr_pooled <- function(Xt, yt, Xs, ys, tau0, taustar,
                      lambda = 0,                 # L1 on slopes; 0 => none
                      standardize = TRUE,
                      eta0 = 0.5, max_iter = 4000, tol = 1e-6, verbose = FALSE) {
  stopifnot(is.matrix(Xt), is.matrix(Xs), ncol(Xt) == ncol(Xs))
  nT <- nrow(Xt); nS <- nrow(Xs); p <- ncol(Xt)
  
  cen <- rep(0, p); sc <- rep(1, p)
  if (standardize) {
    pooled <- rbind(Xt, Xs)
    cen <- colMeans(pooled)
    sc  <- apply(pooled, 2, sd); sc[sc == 0] <- 1
    Xt <- scale(Xt, center = cen, scale = sc)
    Xs <- scale(Xs, center = cen, scale = sc)
  }
  
  ## domain-specific intercepts: [alpha_T, alpha_S] + common slopes beta
  D_T <- cbind(rep(1, nT), rep(0, nT))    # target intercept column
  D_S <- cbind(rep(0, nS), rep(1, nS))    # source intercept column
  Z   <- rbind(cbind(D_T, Xt), cbind(D_S, Xs))  # design: [2 intercept dummies | X]
  y   <- c(yt, ys)
  tau_vec <- c(rep(tau0, nT), rep(taustar, nS))
  
  b <- rep(0, ncol(Z))  # (alpha_T, alpha_S, beta)
  # r and t are paired residuals and quantile levels (numeric length N, or scalar t). Return N
  # observation-level check losses.
  rho <- function(r, t) r * (t - as.numeric(r < 0))
  # Evaluate the penalized check loss; b is a numeric vector of p+2 coefficients (two intercepts
  # and p slopes). Return one numeric objective value.
  obj <- function(b) {
    r <- y - as.numeric(Z %*% b)
    mean(rho(r, tau_vec)) + lambda * sum(abs(b[-(1:2)]))  # penalize slopes only
  }
  
  for (t in 1:max_iter) {
    r <- as.numeric(y - Z %*% b)
    g <- - as.numeric(crossprod(Z, (tau_vec - as.numeric(r < 0))) / length(r))
    eta <- eta0 / sqrt(t)
    b_half <- b - eta * g
    if (lambda > 0) {
      b_new <- b_half
      b_new[-(1:2)] <- sign(b_half[-(1:2)]) *
        pmax(abs(b_half[-(1:2)]) - eta * lambda, 0)
    } else b_new <- b_half
    
    if (verbose && t %% 200 == 0) {
      cat(sprintf("iter=%d  obj=%.6f  step=%.3e\n",
                  t, obj(b_new), sqrt(sum((b_new - b)^2))))
    }
    if (sqrt(sum((b_new - b)^2)) < tol) { b <- b_new; break }
    b <- b_new
  }
  
  list(alpha_T = b[1], alpha_S = b[2], beta = b[-(1:2)],
       center = cen, scale = sc, coef = b)
}

## Multi-source pooled: build pooled data/weights
# Stack target then source rows. Return (possibly scaled) site designs, N by p X_all, length-N
# y_all, tau_all, w_row and dom_id, p centers/scales and sample sizes; N = nT + sum(n_m).
# Xt: numeric nT by p target design, predictors only
# yt: numeric target response, length nT
# Xs_list: list of M numeric source matrices, n_m by p, in target column order
# ys_list: list of M response vectors of lengths n_m paired with Xs_list
# tau0: scalar target quantile in (0,1)
# taustars: M source quantiles in (0,1), in source-list order
# domain_weights: NULL for size-proportional weights or M+1 finite nonnegative weights, target
# first, positive sum
# standardize: logical scalar selecting pooled centering and scaling
.build_pooled_multi <- function(Xt, yt, Xs_list, ys_list, tau0, taustars,
                                domain_weights = NULL, standardize = TRUE) {
  stopifnot(is.matrix(Xt), is.list(Xs_list), is.list(ys_list),
            length(Xs_list) == length(ys_list),
            length(taustars) == length(Xs_list))
  
  M <- length(Xs_list)
  nT <- nrow(Xt)
  nS_vec <- vapply(Xs_list, nrow, 1L)
  p <- ncol(Xt)
  if (any(vapply(Xs_list, ncol, 1L) != p)) stop("All sources must have the same p as Xt")
  
  # standardize on pooled features if requested
  cen <- rep(0, p); sc <- rep(1, p)
  if (standardize) {
    pooled <- do.call(rbind, c(list(Xt), Xs_list))
    cen <- colMeans(pooled)
    sc  <- apply(pooled, 2, sd); sc[sc == 0] <- 1
    Xt  <- scale(Xt, center = cen, scale = sc)
    # For one n_m by p source design X, return the same-size matrix after pooled column scaling.
    Xs_list <- lapply(Xs_list, function(X) scale(X, center = cen, scale = sc))
  }
  
  # stitch design and response; add intercept later in optimizer
  X_all  <- Xt
  y_all  <- yt
  tau_all <- rep(tau0, nT)
  dom_id <- rep(1L, nT)  # 1 = target; 2..M+1 = sources
  
  for (m in seq_len(M)) {
    X_all  <- rbind(X_all,  Xs_list[[m]])
    y_all  <- c(y_all,      ys_list[[m]])
    tau_all <- c(tau_all,   rep(taustars[m], nS_vec[m]))
    dom_id <- c(dom_id,     rep(m + 1L, nS_vec[m]))
  }
  
  # default domain weights: equal per-row (i.e., domain_weights ∝ n_dom)
  if (is.null(domain_weights)) {
    n_dom <- c(nT, nS_vec)
    N_tot <- sum(n_dom)
    domain_weights <- n_dom / N_tot      # (n_T/N, n_{S1}/N, ..., n_{SM}/N)
  } else {
    if (length(domain_weights) != (length(nS_vec) + 1L))
      stop("domain_weights must have length M+1 (target + M sources)")
    if (any(!is.finite(domain_weights)) || any(domain_weights < 0))
      stop("domain_weights must be nonnegative finite")
  }
  
  # per-row weights: w_i = w_dom / n_dom, then normalize to sum 1
  n_dom <- c(nT, nS_vec)
  w_row <- domain_weights[dom_id] / n_dom[dom_id]
  w_row <- w_row / sum(w_row)
  
  list(
    Xt = Xt, Xs_list = Xs_list,           # (possibly standardized) for later Newton step
    X_all = X_all, y_all = y_all, tau_all = tau_all,
    w_row = w_row, dom_id = dom_id,
    center = cen, scale = sc, nT = nT, nS_vec = nS_vec
  )
}

## Multi-source pooled solver (prox-subgrad, L1 on slopes)
# Fit a shared intercept and slopes using row-specific quantiles and domain weights. Return
# alpha, p slopes, p centers/scales, p+1 coefficients, site sizes and N row weights/quantiles.
# Xt: numeric nT by p target design, predictors only
# yt: numeric target response, length nT
# Xs_list: list of M numeric source matrices, n_m by p, in target column order
# ys_list: list of M response vectors of lengths n_m paired with Xs_list
# tau0: scalar target quantile in (0,1)
# taustars: M source quantiles in (0,1), in source-list order
# domain_weights: NULL for size-proportional weights or M+1 finite nonnegative weights, target
# first, positive sum
# lambda: nonnegative scalar L1 penalty on slopes
# standardize: logical scalar selecting pooled centering and scaling
# eta0: positive scalar initial subgradient step
# max_iter: positive integer iteration cap
# tol: nonnegative scalar convergence tolerance on coefficient changes
# verbose: logical scalar enabling iteration messages
qr_pooled_multi <- function(Xt, yt, Xs_list, ys_list, tau0, taustars,
                            domain_weights = NULL,
                            lambda = 0,                 # L1 on slopes; 0 => none
                            standardize = TRUE,
                            eta0 = 0.5, max_iter = 4000, tol = 1e-6, verbose = FALSE) {
  
  built <- .build_pooled_multi(Xt, yt, Xs_list, ys_list, tau0, taustars,
                               domain_weights = domain_weights, standardize = standardize)
  
  X <- cbind(1, built$X_all)              # add intercept here
  y <- built$y_all
  tau_vec <- built$tau_all
  w <- built$w_row                        # sums to 1
  p <- ncol(X) - 1
  
  b <- rep(0, ncol(X))                    # (alpha, beta)
  # r and t are paired residuals and quantile levels (numeric length N, or scalar t). Return N
  # observation-level check losses.
  rho <- function(r, t) r * (t - as.numeric(r < 0))
  
  # Evaluate the penalized check loss; b is a numeric vector of p+1 coefficients (intercept then
  # slopes). Return one numeric objective value.
  obj <- function(b) {
    r <- y - as.numeric(X %*% b)
    sum(w * rho(r, tau_vec)) + lambda * sum(abs(b[-1]))
  }
  
  for (t in 1:max_iter) {
    r <- as.numeric(y - X %*% b)
    # weighted subgradient of check-loss
    g <- - as.numeric(crossprod(X, w * (tau_vec - as.numeric(r < 0))))
    eta <- eta0 / sqrt(t)
    b_half <- b - eta * g
    if (lambda > 0) {
      b_new <- b_half
      b_new[-1] <- .soft_thresh(b_half[-1], eta * lambda)  # intercept unpenalized
    } else b_new <- b_half
    
    if (verbose && t %% 200 == 0) {
      cat(sprintf("iter=%d  obj=%.6f  step=%.3e\n",
                  t, obj(b_new), sqrt(sum((b_new - b)^2))))
    }
    if (sqrt(sum((b_new - b)^2)) < tol) { b <- b_new; break }
    b <- b_new
  }
  
  list(
    alpha = b[1], beta = b[-1],
    center = built$center, scale = built$scale,
    coef = b,
    nT = built$nT, nS_vec = built$nS_vec,
    info = list(weights = w, tau_vec = tau_vec)
  )
}

## Active-set Newton correction (keeps zeros at zero)
# Refine pooled nonzero slopes on target rows. Return scalar alpha, length-p beta (inactive
# entries zero), active indices and the q-coefficient Newton result.
# Xt: numeric nT by p target design, predictors only
# yt: numeric target response, length nT
# tau0: scalar target quantile in (0,1)
# alpha_tilde: scalar pooled intercept
# beta_tilde: numeric p-vector of pooled slopes
# center: numeric p-vector of pooled column means or NULL for no rescaling
# scale: numeric p-vector of nonzero column scales or NULL for no rescaling
# bandwidth: positive scalar kernel bandwidth or NULL for the residual-based rule
# common_scalar: logical scalar selecting one mean density or individual kernel weights
# ridge: nonnegative scalar diagonal stabilization
# thresh_active: nonnegative scalar absolute-slope cutoff
newton_active_set_correction <- function(Xt, yt, tau0,
                                         alpha_tilde, beta_tilde,
                                         center = NULL, scale = NULL,
                                         bandwidth = NULL,
                                         common_scalar = TRUE, ridge = 1e-6,
                                         thresh_active = 0) {
  p <- ncol(Xt)
  # standardize same as pooled step
  if (!is.null(center) && !is.null(scale)) {
    Xt <- scale(Xt, center = center, scale = scale)
  }
  # determine active set from pooled (|beta| > threshold)
  active_idx <- which(abs(beta_tilde) > thresh_active)
  
  # always allow intercept; only correct active slopes
  X_active <- cbind(1, if (length(active_idx)) Xt[, active_idx, drop = FALSE] else matrix(nrow = nrow(Xt), ncol = 0))
  beta_init_active <- c(alpha_tilde, if (length(active_idx)) beta_tilde[active_idx] else numeric(0))
  
  step <- .transfer_newton_step(X_active, yt, tau0, beta_init_active,
                             bandwidth = bandwidth, common_scalar = common_scalar, ridge = ridge)
  
  alpha_hat <- step$beta[1]
  beta_hat  <- rep(0, p)
  if (length(active_idx)) beta_hat[active_idx] <- step$beta[-1]
  
  list(alpha = alpha_hat, beta = beta_hat,
       active = active_idx, newton = step)
}

## Full multi-source wrapper
# Fit the pooled model and correct its active slopes on the target. Return scalar alpha and
# length-p beta on the fitted predictor scale, with pooled and correction fit lists.
# Xt: numeric nT by p target design, predictors only
# yt: numeric target response, length nT
# Xs_list: list of M numeric source matrices, n_m by p, in target column order
# ys_list: list of M response vectors of lengths n_m paired with Xs_list
# tau0: scalar target quantile in (0,1)
# taustars: M source quantiles in (0,1), in source-list order
# domain_weights: NULL for size-proportional weights or M+1 finite nonnegative weights, target
# first, positive sum
# lambda: nonnegative scalar L1 penalty on slopes
# standardize: logical scalar selecting pooled centering and scaling
# eta0: positive scalar initial subgradient step
# max_iter: positive integer iteration cap
# tol: nonnegative scalar convergence tolerance on coefficient changes
# verbose: logical scalar enabling iteration messages
# bandwidth: positive scalar kernel bandwidth or NULL for the residual-based rule
# common_scalar: logical scalar selecting one mean density or individual kernel weights
# ridge: nonnegative scalar diagonal stabilization
# thresh_active: nonnegative scalar absolute-slope cutoff
atrans_qr_full_multi <- function(Xt, yt, Xs_list, ys_list, tau0, taustars,
                                 domain_weights = NULL,
                                 # pooled options
                                 lambda = 0, standardize = TRUE,
                                 eta0 = 0.5, max_iter = 4000, tol = 1e-6, verbose = FALSE,
                                 # Newton options (target-only):
                                 bandwidth = NULL,
                                 common_scalar = TRUE,
                                 ridge = 1e-6,
                                 thresh_active = 0) {
  
  pool <- qr_pooled_multi(Xt, yt, Xs_list, ys_list, tau0, taustars,
                          domain_weights = domain_weights,
                          lambda = lambda, standardize = standardize,
                          eta0 = eta0, max_iter = max_iter, tol = tol, verbose = verbose)
  
  corr <- newton_active_set_correction(
    Xt, yt, tau0,
    alpha_tilde = pool$alpha,
    beta_tilde  = pool$beta,
    center = pool$center, scale = pool$scale,
    bandwidth = bandwidth,
    common_scalar = common_scalar,
    ridge = ridge,
    thresh_active = thresh_active
  )
  
  list(alpha = corr$alpha, beta = corr$beta,
       pooled = pool, correction = corr)
}

