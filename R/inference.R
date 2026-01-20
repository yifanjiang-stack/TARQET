## =============== helpers ===============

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
.newton_one_step_qr <- function(X, y, tau, beta_init,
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
.obj <- function(b) {
      r <- as.numeric(y - X %*% b)
      mean(ifelse(r >= 0, tau * r, (tau - 1) * r))
    }
    f0 <- .obj(beta_init)
    t  <- 1.0
    for (kk in 1:20) {
      f1 <- .obj(beta_init - t * step)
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
.newton_active_set_inference <- function(Xt, yt, tau0,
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
  
  os <- .newton_one_step_qr(X_active, yt, tau0, beta_init_active,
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
    tmp <- .newton_active_set_inference(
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
    os <- .newton_one_step_qr(X_full, yt, tau0, beta_init,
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



