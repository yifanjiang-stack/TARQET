# Dimensions used below: p counts predictors without the intercept, nT counts target rows,
# and n_m counts rows at source m. In the active-set routines q is one plus the number
# of active slopes. A contrast matrix has k rows, one per linear combination.

## =============== helpers ===============

# Restore coefficients to original units. Returns a list of scalar alpha and length-p beta.
# alpha_std: scalar standardized-design intercept
# beta_std: p numeric slopes on standardized columns
# center: p numeric column means, in predictor order
# scale: p positive column scales, in predictor order
.unstandardize <- function(alpha_std, beta_std, center, scale) {
  # X_std = (X - center) / scale;  y ~ alpha + X beta
  # alpha_orig = alpha_std - sum_j beta_std_j * center_j / scale_j
  # beta_orig  = beta_std / scale
  if (is.null(center) || is.null(scale)) {
    return(list(alpha = alpha_std, beta = beta_std))
  }
  beta_orig  <- beta_std / scale
  alpha_orig <- alpha_std - sum(beta_std * center / scale)
  list(alpha = alpha_orig, beta = beta_orig)
}

# Compute kernel weights at zero. Returns a list of n weights and one bandwidth.
# res: length-n numeric residual vector
# h: positive scalar kernel bandwidth or NULL for the default branch
.qr_kernel_f0 <- function(res, h = NULL) {
  # Gaussian kernel density at 0 for residuals
  n <- length(res)
  if (is.null(h)) {
    # Silverman rule-of-thumb; add small floor for stability
    h <- 1.06 * stats::sd(res) * n^(-1/5)
    if (!is.finite(h) || h <= 1e-8) h <- max(1e-3, stats::mad(res) * n^(-1/5))
  }
  f0i <- stats::dnorm(res / h) / h
  list(f0i = f0i, h = h)
}

# Return a list with score psi (p), J and regularized J_ridge (p by p), residuals and kernel
#   weights fhat (n), and scalar bandwidth h.
# X: numeric n by p design; p counts all columns, including an intercept if supplied
# y: numeric response vector of length n
# beta_init: numeric starting coefficients of length ncol(X), in column order
# tau: scalar quantile in (0,1)
# bandwidth: positive scalar residual kernel bandwidth or NULL for the default branch
# common_scalar: logical scalar selecting mean density weighting instead of observation-specific
#   weights
# ridge: positive numeric scalar added to the diagonal for inversion
.qr_score_and_J <- function(X, y, beta_init, tau,
                            bandwidth = NULL,
                            common_scalar = TRUE,
                            ridge = 1e-6) {
  # Psi(beta) = 1/n sum x_i * (tau - 1{y_i - x_i'beta < 0})
  # J(beta)   = 1/n sum f(0|x_i) x_i x_i'
  n <- nrow(X); p <- ncol(X)
  r  <- as.numeric(y - X %*% beta_init)
  psi <- colMeans(X * as.numeric(tau - (r < 0)))
  kd  <- .qr_kernel_f0(r, h = bandwidth)
  if (common_scalar) {
    fbar <- mean(kd$f0i)
    J    <- fbar * crossprod(X) / n
  } else {
    # weighted sum_i f0i * x_i x_i'
    J <- matrix(0, p, p)
    for (i in 1:n) {
      xi <- X[i, ]
      J  <- J + kd$f0i[i] * (xi %o% xi)
    }
    J <- J / n
  }
  J_ridge <- J + ridge * diag(p)
  list(psi = psi, J = J, J_ridge = J_ridge,
       residuals = r, fhat = kd$f0i, h = kd$h)
}

## 一步牛顿更正（可选择 common_scalar / per-obs kernel）
# Return one updated coefficient vector beta (p), Newton step and score (p), J and J_ridge (p by
#   p), scalar bandwidth and length-n weights and residuals.
# X: numeric n by p design; p counts all columns, including an intercept if supplied
# y: numeric response vector of length n
# tau: scalar quantile in (0,1)
# beta_init: numeric starting coefficients of length ncol(X), in column order
# bandwidth: positive scalar residual kernel bandwidth or NULL for the default branch
# common_scalar: logical scalar selecting mean density weighting instead of observation-specific
#   weights
# ridge: positive numeric scalar added to the diagonal for inversion
# linesearch: logical scalar enabling backtracking on mean check loss
newton_one_step_qr <- function(X, y, tau, beta_init,
                               bandwidth = NULL,
                               common_scalar = TRUE,
                               ridge = 1e-6,
                               linesearch = TRUE) {
  sc <- .qr_score_and_J(X, y, beta_init, tau,
                        bandwidth = bandwidth,
                        common_scalar = common_scalar,
                        ridge = ridge)
  step <- solve(sc$J_ridge, sc$psi)
  beta_new <- as.numeric(beta_init - step)
  
  if (linesearch) {
    # 简单 Armijo 回溯，保证 check-loss 减小
    # Evaluate mean target pinball loss in the enclosing fit. Returns one number.
    # b: numeric coefficient vector of length ncol(X) for the enclosing target fit
    obj <- function(b) {
      r <- as.numeric(y - X %*% b)
      mean(ifelse(r >= 0, tau * r, (tau - 1) * r))
    }
    f0 <- obj(beta_init)
    t  <- 1.0
    for (kk in 1:20) {
      f1 <- obj(beta_init - t * step)
      if (is.finite(f1) && f1 <= f0 - 1e-4 * t * sum(sc$psi * step)) {
        beta_new <- as.numeric(beta_init - t * step)
        break
      }
      t <- t * 0.5
    }
  }
  
  list(beta = beta_new, step = step,
       psi = sc$psi, J = sc$J, J_ridge = sc$J_ridge,
       h = sc$h, fhat = sc$fhat, residuals = sc$residuals)
}

## active-set 一步更正（小于阈值的 slope 固定为 0）
# Update selected slopes. Returns intercept, p slopes, active indices and the one-step fit.
# Xt: numeric target design matrix, nT by p, without intercept
# yt: numeric response vector of length nT
# tau0: scalar target quantile in (0,1)
# alpha_tilde: scalar initial target intercept
# beta_tilde: p numeric initial slopes in target design order
# center: p numeric column means, in predictor order or NULL for the default branch
# scale: p positive column scales, in predictor order or NULL for the default branch
# bandwidth: positive scalar residual kernel bandwidth or NULL for the default branch
# common_scalar: logical scalar selecting mean density weighting instead of observation-specific
#   weights
# ridge: positive numeric scalar added to the diagonal for inversion
# thresh_active: nonnegative scalar absolute-slope threshold for active coordinates
newton_active_set_inference <- function(Xt, yt, tau0,
                                        alpha_tilde, beta_tilde,
                                        center = NULL, scale = NULL,
                                        bandwidth = NULL,
                                        common_scalar = TRUE,
                                        ridge = 1e-6,
                                        thresh_active = 0) {
  stopifnot(is.matrix(Xt), length(yt) == nrow(Xt),
            length(beta_tilde) == ncol(Xt))
  p <- ncol(Xt)
  
  # 与估计阶段一致地标准化
  if (!is.null(center) && !is.null(scale)) {
    Xt_std <- scale(Xt, center = center, scale = scale)
  } else {
    Xt_std <- Xt
  }
  
  active_idx <- which(abs(beta_tilde) > thresh_active)
  if (length(active_idx)) {
    X_active <- cbind(1, Xt_std[, active_idx, drop = FALSE])
    beta_init_active <- c(alpha_tilde, beta_tilde[active_idx])
  } else {
    X_active <- matrix(1, nrow = nrow(Xt_std), ncol = 1)
    beta_init_active <- alpha_tilde
  }
  
  os <- newton_one_step_qr(X_active, yt, tau0, beta_init_active,
                           bandwidth = bandwidth,
                           common_scalar = common_scalar,
                           ridge = ridge,
                           linesearch = TRUE)
  
  alpha_hat <- os$beta[1]
  beta_hat_std <- rep(0, p)
  if (length(active_idx)) beta_hat_std[active_idx] <- os$beta[-1]
  
  if (!is.null(center) && !is.null(scale)) {
    un <- .unstandardize(alpha_std = alpha_hat,
                         beta_std  = beta_hat_std,
                         center    = center,
                         scale     = scale)
    alpha_out <- un$alpha
    beta_out  <- un$beta
  } else {
    alpha_out <- alpha_hat
    beta_out  <- beta_hat_std
  }
  
  list(alpha = alpha_out, beta = beta_out,
       active = active_idx, newton_raw = os)
}

## =============== main inference ===============

# 统一入口：直接喂 fitM（你的 pipeline 输出）
# Construct target Wald inference. List fields beta_hat, se, z and p have p+1 entries, intercept
#   first. CI_coef is (p+1) by 2 and V_hat is (p+1) square. contrast holds optional v, estimate,
#   SE and two endpoints.
# Xt: numeric target design matrix, nT by p, without intercept
# yt: numeric response vector of length nT
# tau0: scalar target quantile in (0,1)
# fit_multi: transfer-fit list with numeric beta of length p or p+1 and optional scaling vectors
# level: scalar confidence level in (0,1)
# bandwidth: positive scalar residual kernel bandwidth or NULL for the default branch
# common_scalar: logical scalar selecting mean density weighting instead of observation-specific
#   weights
# beta_has_intercept: logical scalar indicating whether fit_multi$beta starts with an intercept
#   or NULL for the default branch
# standardize: logical scalar enabling centering and scaling of predictors
# center: p numeric column means, in predictor order or NULL for the default branch
# scale: p positive column scales, in predictor order or NULL for the default branch
# ridge: positive numeric scalar added to the diagonal for inversion
# thresh_active: nonnegative scalar absolute-slope threshold for active coordinates
# v: numeric contrast vector of length p+1, intercept weight first or NULL for the default
#   branch
atrans_inference_fast <- function(
    Xt, yt, tau0, fit_multi,
    level = 0.95,
    # 核密度/牛顿更正的配置
    bandwidth = NULL,
    common_scalar = TRUE,
    # 是否把 fit_multi$beta 当作“含截距”的系数向量
    beta_has_intercept = NULL,
    # 与估计阶段一致的标准化/中心化（来自 fit_multi$pooled）
    standardize = FALSE,
    center = NULL,
    scale  = NULL,
    # 数值稳定
    ridge = 1e-6,
    # 可选：active 设置阈值（>0 启用）
    thresh_active = 0,
    # 可选：对 v^T beta 做区间
    v = NULL
) {
  stopifnot(is.matrix(Xt), length(yt) == nrow(Xt))
  n0 <- nrow(Xt)
  p0 <- ncol(Xt)
  
  # 若未显式提供 center/scale，尽量从 fit_multi 取
  if (standardize && (is.null(center) || is.null(scale))) {
    if (!is.null(fit_multi$pooled$center) && !is.null(fit_multi$pooled$scale)) {
      center <- fit_multi$pooled$center
      scale  <- fit_multi$pooled$scale
    } else if (!is.null(fit_multi$center) && !is.null(fit_multi$scale)) {
      center <- fit_multi$center
      scale  <- fit_multi$scale
    }
  }
  
  Xt_use <- if (standardize && !is.null(center) && !is.null(scale)) {
    scale(Xt, center = center, scale = scale)
  } else {
    Xt
  }
  
  beta_trans <- as.numeric(fit_multi$beta)
  
  # 自动判断是否含截距（长度等于 p0+1 就认为含截距）
  if (is.null(beta_has_intercept)) {
    beta_has_intercept <- (length(beta_trans) == (p0 + 1))
  }
  
  if (beta_has_intercept) {
    # 直接视为 (alpha, slopes)
    alpha_init <- beta_trans[1]
    slopes_init <- beta_trans[-1]
    stopifnot(length(slopes_init) == p0)
    X_full <- cbind(1, Xt_use)
    beta_init <- c(alpha_init, slopes_init)
  } else {
    # 只有斜率，需要在 target 上 profile 截距
    stopifnot(length(beta_trans) == p0)
    resid_T <- yt - as.numeric(Xt_use %*% beta_trans)
    alpha_init <- as.numeric(quantreg::rq(resid_T ~ 1, tau = tau0)$coef)
    X_full <- cbind(1, Xt_use)
    beta_init <- c(alpha_init, beta_trans)
  }
  
  # 选择是否 active-set（把很小的系数固定为 0）
  if (thresh_active > 0) {
    # 注意：active-set 只对斜率部分做阈值
    tmp <- newton_active_set_inference(
      Xt = Xt, yt = yt, tau0 = tau0,
      alpha_tilde = beta_init[1],
      beta_tilde  = beta_init[-1],
      center = center, scale = scale,
      bandwidth = bandwidth,
      common_scalar = common_scalar,
      ridge = ridge,
      thresh_active = thresh_active
    )
    # 映射回当前尺度
    alpha_corr <- tmp$alpha
    beta_corr  <- tmp$beta
    X_full <- cbind(1, Xt)  # 注意：已经是原尺度
    beta_hat <- c(alpha_corr, beta_corr)
    
    # 用修正后的 beta_hat 估计 J 与方差（在原尺度做）
    sc <- .qr_score_and_J(X_full, yt, beta_hat, tau0,
                          bandwidth = bandwidth,
                          common_scalar = common_scalar,
                          ridge = ridge)
  } else {
    # 常规一步牛顿更正
    os <- newton_one_step_qr(X_full, yt, tau0, beta_init,
                             bandwidth = bandwidth,
                             common_scalar = common_scalar,
                             ridge = ridge,
                             linesearch = TRUE)
    beta_hat <- os$beta
    sc <- list(J = os$J, J_ridge = os$J_ridge)
  }
  
  # 构造 Omega 与协方差：V = J^{-1} * (tau(1-tau) * E[x x']) * J^{-1} / n
  Sigma_hat <- crossprod(X_full) / n0
  Omega_hat <- tau0 * (1 - tau0) * Sigma_hat
  J_inv <- solve(sc$J + ridge * diag(ncol(X_full)))
  V_hat <- J_inv %*% Omega_hat %*% J_inv / n0
  
  z <- stats::qnorm(1 - (1 - level) / 2)
  se_vec <- sqrt(diag(V_hat))
  ci_lower <- beta_hat - z * se_vec
  ci_upper <- beta_hat + z * se_vec
  
  rn <- colnames(X_full)
  if (is.null(rn)) rn <- c("(Intercept)", paste0("x", seq_len(ncol(X_full) - 1)))
  CI_coef <- cbind(lower = ci_lower, upper = ci_upper)
  rownames(CI_coef) <- rn
  
  # 线性对比
  if (!is.null(v)) {
    v <- as.numeric(v); stopifnot(length(v) == length(beta_hat))
    est_v <- sum(v * beta_hat)
    se_v  <- sqrt(as.numeric(t(v) %*% V_hat %*% v))
    ci_v  <- c(est_v - z * se_v, est_v + z * se_v)
  } else {
    est_v <- se_v <- ci_v <- NULL
  }
  
  # z 与 p
  zval <- beta_hat / se_vec
  pval <- 2 * (1 - stats::pnorm(abs(zval)))
  
  list(
    beta_hat = beta_hat,
    se       = se_vec,
    z        = zval,
    p        = pval,
    CI_coef  = CI_coef,
    V_hat    = V_hat,
    intercept_in_beta = TRUE,
    contrast = list(v = v, estimate = est_v, se = se_v, CI = ci_v)
  )
}

## Inference helpers for transfer_quantile_multi.R


## active-set target design used in the Newton step (scaled, with intercept)
# Extract the scaled target design for the selected slopes. Return nT by q X_active, q-1 active
# indices, p centers/scales and scalar p.
# fit: fit list from atrans_qr_full_multi with alpha, p slopes, pooled scaling and
# correction$active
# Xt: numeric nT by p target design, predictors only
.active_design_scaled <- function(fit, Xt) {
  stopifnot(is.list(fit), is.matrix(Xt))
  p <- ncol(Xt)
  cen <- fit$pooled$center
  sc  <- fit$pooled$scale
  if (!is.null(cen) && !is.null(sc)) Xt_s <- scale(Xt, center = cen, scale = sc) else Xt_s <- Xt
  active_idx <- fit$correction$active
  X_active <- cbind(1, if (length(active_idx)) Xt_s[, active_idx, drop = FALSE] else matrix(, nrow(Xt), 0))
  list(X_active = X_active, active_idx = active_idx, center = cen, scale = sc, p = p)
}

## back-transform coefficients from scaled to original feature scale
# Convert a standardized intercept and all slopes to input units. Return a list with scalar
# alpha and length-p beta. NULL scaling leaves the parameters on the input scale.
# alpha_s: scalar intercept on standardized predictors
# beta_s_full: numeric p-vector of standardized slopes including inactive zeros
# center: numeric p-vector of pooled column means or NULL for no rescaling
# scale: numeric p-vector of nonzero column scales or NULL for no rescaling
.backtransform_coef_full <- function(alpha_s, beta_s_full, center, scale) {
  if (is.null(center) || is.null(scale)) {
    return(list(alpha = alpha_s, beta = beta_s_full))
  }
  beta_orig <- beta_s_full / scale
  alpha_orig <- as.numeric(alpha_s - sum((center / scale) * beta_s_full))
  list(alpha = alpha_orig, beta = beta_orig)
}

## linear map T_full such that theta_orig = T_full %*% theta_act,
# Construct the (p+1) by q matrix mapping active scaled coefficients onto all original
# parameters, including the intercept.
# p: integer total number of predictors, excluding the intercept
# active_idx: vector of distinct active predictor indices in 1:p
# center: numeric p-vector of pooled column means
# scale: numeric p-vector of nonzero column scales
.build_T_full <- function(p, active_idx, center, scale) {
  q <- 1 + length(active_idx) # alpha + active slopes
  T <- matrix(0, nrow = 1 + p, ncol = q)
  T[1, 1] <- 1
  if (length(active_idx)) {
    # intercept row: alpha_orig = alpha_s - sum((c_j/s_j) * beta_sj_active)
    T[1, -1] <- - (center[active_idx] / scale[active_idx])
    # slope rows for active coords: beta_orig_j = beta_sj / s_j
    for (k in seq_along(active_idx)) {
      j <- active_idx[k]
      T[1 + j, 1 + k] <- 1 / scale[j]
    }
  }
  T
}

## Embed a qxq covariance on active (scaled) params into (1+p)x(1+p) on original scale
# Map active scaled covariance to the original design. Return a (p+1) by (p+1) matrix with zero
# rows/columns for inactive slopes.
# V_act: q by q covariance matrix in active parameter order, or NULL for zero covariance
# p: integer total number of predictors, excluding the intercept
# active_idx: vector of distinct active predictor indices in 1:p
# center: numeric p-vector of pooled column means
# scale: numeric p-vector of nonzero column scales
.embed_covariance_full <- function(V_act, p, active_idx, center, scale) {
  if (is.null(V_act)) return(matrix(0, nrow = 1 + p, ncol = 1 + p))
  T <- .build_T_full(p, active_idx, center, scale)
  V_full <- T %*% V_act %*% t(T)
  V_full
}

## Sandwich pieces at the target: \hat J and \hat Omega on the *active* (scaled) design
# Estimate the sandwich components on the target. Return q by q J, invJ, Omega and V (before
# division by nT), bandwidth h, nT densities and residuals.
# X_active: numeric nT by q target design, intercept followed by active scaled predictors
# y: numeric responses, one per design row
# beta_active: q numeric coefficients in X_active order
# tau: scalar quantile in (0,1)
# bandwidth: positive scalar kernel bandwidth or NULL for the residual-based rule
# common_scalar: logical scalar selecting one mean density or individual kernel weights
# ridge: nonnegative scalar diagonal stabilization
.estimate_J_Omega_active <- function(X_active, y, beta_active, tau, bandwidth = NULL,
                                     common_scalar = TRUE, ridge = 1e-6) {
  sc <- .transfer_score_and_J(X_active, y, beta_active, tau, h = bandwidth,
                        common_scalar = common_scalar, ridge = ridge)
  n <- nrow(X_active)
  Omega <- tau * (1 - tau) * (crossprod(X_active) / n)   # τ(1-τ) E[XX^T] ≈ sample
  # On a solve error e (condition object), return the q by q generalized inverse of the active
  # Jacobian.
  invJ <- tryCatch(solve(sc$J + ridge * diag(ncol(X_active))), error = function(e) MASS::ginv(sc$J))
  V <- invJ %*% Omega %*% t(invJ)                        # asymptotic variance *n (i.e., without /n)
  list(J = sc$J, invJ = invJ, Omega = Omega, V = V, h = sc$h, fhat = sc$fhat, residuals = sc$residuals)
}

## Wald inference
# level: CI level. contrasts: optional matrix L (rows = contrasts) on chosen scale.
# scale = "original" for back-transformed inference; "scaled" to stay on standardized features.
# Compute target Wald inference. Return p+1 coefficients and SEs, (p+1)-square covariance,
# active indices, and k-row contrast estimates, tests and intervals; details contains sandwich
# components.
# fit: fit list from atrans_qr_full_multi with alpha, p slopes, pooled scaling and
# correction$active
# Xt: numeric nT by p target design, predictors only
# yt: numeric target response, length nT
# tau0: scalar target quantile in (0,1)
# bandwidth: positive scalar kernel bandwidth or NULL for the residual-based rule
# common_scalar: logical scalar selecting one mean density or individual kernel weights
# ridge: nonnegative scalar diagonal stabilization
# level: scalar confidence level in (0,1)
# contrasts: NULL for coordinate contrasts, or k by (p+1) on original scale / k by q on active
# scaled coordinates
# scale: one string, original or scaled, selecting output coefficient units
# bias_bound_contrast: NULL or nonnegative scalar or length-k vector to add to the k Wald half-
# widths
atrans_qr_inference <- function(fit, Xt, yt, tau0,
                                bandwidth = NULL, common_scalar = TRUE, ridge = 1e-6,
                                level = 0.95,
                                contrasts = NULL,
                                scale = c("original", "scaled"),
                                bias_bound_contrast = NULL
) {
  scale <- match.arg(scale)
  nT <- nrow(Xt)
  
  built <- .active_design_scaled(fit, Xt)
  X_active <- built$X_active
  active_idx <- built$active_idx
  p <- built$p
  
  # Active parameter vector on scaled features:
  beta_hat_full_scaled <- fit$beta
  beta_hat_active_scaled <- if (length(active_idx)) beta_hat_full_scaled[active_idx] else numeric(0)
  theta_act <- c(fit$alpha, beta_hat_active_scaled)
  
  # J, Omega, sandwich on active (scaled)
  est <- .estimate_J_Omega_active(X_active, yt, theta_act, tau0,
                                  bandwidth = bandwidth, common_scalar = common_scalar, ridge = ridge)
  V_act <- est$V                    # Var(theta_hat) ≈ V_act / nT
  se_act <- sqrt(diag(V_act) / nT)
  
  # Default contrasts: per-parameter (identity on active)
  L_act <- diag(length(theta_act))
  rownames(L_act) <- c("(Intercept)", if (length(active_idx)) paste0("x", active_idx) else NULL)
  
  if (!is.null(contrasts)) {
    L_user <- as.matrix(contrasts)
    if (scale == "scaled") {
      L_act <- L_user
    } else {
      T_full <- .build_T_full(p, active_idx, built$center, built$scale)
      L_act <- L_user %*% T_full
    }
  } else if (scale == "original") {
    T_full <- .build_T_full(p, active_idx, built$center, built$scale)
    L_act <- diag(1 + p) %*% T_full
    rn <- c("(Intercept)", paste0("x", seq_len(p)))
    rownames(L_act) <- rn
  }
  
  # Contrast estimates and Wald CIs
  est_theta_act <- theta_act
  est_contrast <- as.numeric(L_act %*% est_theta_act)
  Var_contrast <- L_act %*% (V_act / nT) %*% t(L_act)
  se_contrast <- sqrt(pmax(diag(Var_contrast), 0))
  
  alpha <- 1 - level
  z <- qnorm(1 - alpha/2)
  radius <- z * se_contrast
  
  # Optional bias-aware sensitivity inflation
  if (!is.null(bias_bound_contrast)) {
    bb <- bias_bound_contrast
    if (length(bb) == 1L) bb <- rep(bb, length(radius))
    radius <- radius + bb
  }
  
  ci_l <- est_contrast - radius
  ci_u <- est_contrast + radius
  zstat <- ifelse(se_contrast > 0, est_contrast / se_contrast, NA_real_)
  pval  <- 2 * pnorm(-abs(zstat))
  
  # Back-transform point estimates and covariance
  coef_scaled_full <- c(fit$alpha, beta_hat_full_scaled)
  names(coef_scaled_full) <- c("(Intercept)", paste0("x", seq_len(p)))
  
  V_full_scaled <- .embed_covariance_full(V_act, p, active_idx, rep(0, p), rep(1, p)) / nT  # scaled space embed
  
  if (scale == "original") {
    bt <- .backtransform_coef_full(fit$alpha, beta_hat_full_scaled,
                                   center = built$center, scale = built$scale)
    coef_full_orig <- c(bt$alpha, bt$beta)
    names(coef_full_orig) <- names(coef_scaled_full)
    
    V_full_orig <- .embed_covariance_full(V_act, p, active_idx, built$center, built$scale) / nT
    
    out <- list(
      call = match.call(),
      coef = coef_full_orig,
      V = V_full_orig,
      se = sqrt(pmax(diag(V_full_orig), 0)),
      level = level,
      contrasts = list(L = L_act, estimate = est_contrast, se = se_contrast,
                       z = zstat, p = pval, ci = cbind(lwr = ci_l, upr = ci_u)),
      active = active_idx,
      details = list(J = est$J, invJ = est$invJ, Omega = est$Omega,
                     bandwidth = est$h, fhat = est$fhat, residuals = est$residuals,
                     scale = "original")
    )
  } else {
    out <- list(
      call = match.call(),
      coef = coef_scaled_full,
      V = V_full_scaled,
      se = sqrt(pmax(diag(V_full_scaled), 0)),
      level = level,
      contrasts = list(L = L_act, estimate = est_contrast, se = se_contrast,
                       z = zstat, p = pval, ci = cbind(lwr = ci_l, upr = ci_u)),
      active = active_idx,
      details = list(J = est$J, invJ = est$invJ, Omega = est$Omega,
                     bandwidth = est$h, fhat = est$fhat, residuals = est$residuals,
                     scale = "scaled")
    )
  }
  
  coef_vec <- out$coef
  se_vec   <- out$se
  coef_names <- names(coef_vec)
  
  coef_table <- data.frame(
    term     = coef_names,
    estimate = as.numeric(coef_vec),
    se       = as.numeric(se_vec),
    z        = as.numeric(coef_vec / se_vec),
    p_value  = 2 * pnorm(-abs(coef_vec / se_vec)),
    row.names = NULL
  )
  
  contrast_table <- data.frame(
    contrast = rownames(L_act) %||% paste0("c", seq_len(nrow(L_act))),
    estimate = est_contrast,
    se       = se_contrast,
    z        = zstat,
    p_value  = pval,
    lwr      = ci_l,
    upr      = ci_u,
    row.names = NULL
  )
  
  out$coef_table     <- coef_table
  out$contrast_table <- contrast_table
  
  class(out) <- "atrans_qr_inference"
  out
}

# Print rounded coefficient and applicable contrast tables. Return x invisibly.
# x: an atrans_qr_inference result with coefficient and contrast tables
# digits: nonnegative integer number of printed decimal places
# ...: additional print-method arguments, unused
print.atrans_qr_inference <- function(x, digits = 4, ...) {
  cat("A-Trans-QR Wald inference (", x$details$scale, " scale)\n", sep = "")
  ct <- x$coef_table
  ct[, c("estimate","se","z","p_value")] <- round(ct[, c("estimate","se","z","p_value")], digits)
  names(ct) <- c("term","Estimate","SE","z","Pr(>|z|)")
  print(ct, row.names = FALSE)
  
  L <- x$contrasts$L
  is_identity <- is.matrix(L) && nrow(L) == ncol(L) && isTRUE(all.equal(L, diag(nrow(L))))
  if (!is_identity) {
    cat("\nContrasts (Wald):\n")
    kt <- x$contrast_table
    kt[, c("estimate","se","z","p_value","lwr","upr")] <-
      round(kt[, c("estimate","se","z","p_value","lwr","upr")], digits)
    names(kt)[names(kt) == "p_value"] <- "Pr(>|z|)"
    print(kt, row.names = FALSE)
  }
  invisible(x)
}


## Multiplier bootstrap
# returns bootstrap draw
# Generate multiplier draws for target contrasts. Return B by (p+1) draws, active indices,
# scale, and k estimates, k by 2 percentile intervals and k bootstrap p-values.
# fit: fit list from atrans_qr_full_multi with alpha, p slopes, pooled scaling and
# correction$active
# Xt: numeric nT by p target design, predictors only
# yt: numeric target response, length nT
# tau0: scalar target quantile in (0,1)
# B: positive integer number of multiplier draws
# multipliers: one multiplier law, rademacher or gaussian
# bandwidth: positive scalar kernel bandwidth or NULL for the residual-based rule
# common_scalar: logical scalar selecting one mean density or individual kernel weights
# ridge: nonnegative scalar diagonal stabilization
# scale: one string, original or scaled, selecting output coefficient units
# contrasts: NULL or numeric k by (p+1) matrix in full coefficient order
# level: scalar confidence level in (0,1)
# seed: integer RNG seed or NULL to use the current state
# null: NULL for zeros or numeric length-k null values in contrast row order
atrans_qr_bootstrap <- function(fit, Xt, yt, tau0,
                                B = 1000, multipliers = c("rademacher", "gaussian"),
                                bandwidth = NULL, common_scalar = TRUE, ridge = 1e-6,
                                scale = c("original", "scaled"),
                                contrasts = NULL, level = 0.95, seed = NULL,
                                null = NULL) {
  scale <- match.arg(scale)
  multipliers <- match.arg(multipliers)
  if (!is.null(seed)) set.seed(seed)
  
  built <- .active_design_scaled(fit, Xt)
  X_active <- built$X_active
  active_idx <- built$active_idx
  p <- built$p
  nT <- nrow(X_active)
  
  beta_hat_full_scaled <- fit$beta
  beta_hat_active_scaled <- if (length(active_idx)) beta_hat_full_scaled[active_idx] else numeric(0)
  theta_act_hat <- c(fit$alpha, beta_hat_active_scaled)
  
  est <- .estimate_J_Omega_active(X_active, yt, theta_act_hat, tau0,
                                  bandwidth = bandwidth, common_scalar = common_scalar, ridge = ridge)
  invJ <- est$invJ
  
  # Score at \hat beta (nonrandom weights)
  # beta_act is a numeric q-vector, intercept first. Return the q-component target mean score
  # using the enclosing nT by q design.
  Sfun <- function(beta_act) {
    r_ind <- as.numeric(yt <= as.numeric(X_active %*% beta_act))
    as.numeric(crossprod(X_active, (tau0 - r_ind))) / nT
  }
  psi_hat <- Sfun(theta_act_hat)
  
  # Multiplier draws
  boot_act <- matrix(NA_real_, nrow = B, ncol = length(theta_act_hat))
  for (b in seq_len(B)) {
    xi <- switch(multipliers,
                 rademacher = sample(c(-1, 1), size = nT, replace = TRUE),
                 gaussian   = rnorm(nT))
    psi_star <- as.numeric(crossprod(X_active, xi * (tau0 - as.numeric(yt <= as.numeric(X_active %*% theta_act_hat))))) / nT
    boot_act[b, ] <- theta_act_hat - as.numeric(invJ %*% psi_star)
  }
  colnames(boot_act) <- c("(Intercept)", if (length(active_idx)) paste0("x", active_idx) else NULL)
  
  # Map bootstrap draws to full vector
  boot_full_scaled <- matrix(0, nrow = B, ncol = 1 + p)
  colnames(boot_full_scaled) <- c("(Intercept)", paste0("x", seq_len(p)))
  boot_full_scaled[, 1] <- boot_act[, 1]
  if (length(active_idx)) boot_full_scaled[, 1 + active_idx] <- boot_act[, -1, drop = FALSE]
  
  if (scale == "original") {
    # back-transform each draw
    cen <- built$center; sc <- built$scale
    boot_full <- boot_full_scaled
    # slopes
    boot_full[, -1] <- sweep(boot_full_scaled[, -1, drop = FALSE], 2, sc, "/")
    # intercept: alpha - sum((c/s) * beta_s)
    shift <- rowSums(sweep(boot_full_scaled[, -1, drop = FALSE], 2, cen / sc, "*"))
    boot_full[, 1] <- boot_full_scaled[, 1] - shift
  } else {
    boot_full <- boot_full_scaled
  }
  
  # Contrasts
  if (!is.null(contrasts)) {
    L <- as.matrix(contrasts)
  } else {
    L <- diag(1 + p)
    rownames(L) <- colnames(boot_full)
  }
  
  est_full <- c(fit$alpha, fit$beta)
  if (scale == "original") {
    bt <- .backtransform_coef_full(fit$alpha, fit$beta, built$center, built$scale)
    est_full <- c(bt$alpha, bt$beta)
  }
  stat <- as.numeric(L %*% est_full)
  boot_stat <- boot_full %*% t(L)
  
  alpha <- 1 - level
  ci_l <- apply(boot_stat, 2, quantile, probs = alpha/2, na.rm = TRUE)
  ci_u <- apply(boot_stat, 2, quantile, probs = 1 - alpha/2, na.rm = TRUE)
  
  # Bootstrap two-sided p-values for H0: L beta = null (default 0)
  if (is.null(null)) null <- rep(0, length(stat))
  null <- as.numeric(null)
  if (length(null) != length(stat)) stop("length(null) must match number of contrasts")
  
  thr <- abs(stat - null)
  dev <- sweep(boot_stat, 2, stat, "-")
  p_boot <- colMeans(abs(dev) >= rep(thr, each = nrow(dev)))
  p_boot <- pmin(2 * p_boot, 1)
  
  list(
    call = match.call(),
    scale = scale,
    draws = boot_full,
    contrasts = list(L = L, estimate = stat,
                     ci = cbind(lwr = ci_l, upr = ci_u),
                     p_boot = p_boot, level = level),
    active = active_idx
  )
}




