
library(quantreg)

# Evaluate pinball loss. Returns one numeric loss per residual.
# u: numeric vector of residuals or kernel evaluation points
# tau: scalar quantile in (0,1)
.rho <- function(u, tau) u * (tau - (u <= 0))

# Step 1: match a source quantile to target tau0
# Select a source quantile by profiled target loss. Returns a qr_quantile_match list with
#   tau_hat, selection rule, fitted and raw intercept/slopes (1 and p), G-row losses_table, two
#   p by G slope paths and scaling metadata.
# Xs: numeric source design matrix, nS by p, same predictors as Xt
# ys: numeric response vector of length nS
# Xt: numeric target design matrix, nT by p, without intercept
# yt: numeric response vector of length nT
# tau0: scalar target quantile in (0,1)
# tau_grid: length-G numeric grid of source quantiles in (0,1)
# standardize: logical scalar enabling centering and scaling of predictors
# ensure_tau0_in_grid: logical scalar adding the target quantile to the search grid
# prefer_tau0_on_near_ties: logical scalar preferring the grid level nearest tau0 among near
#   minima
# near_tie_rel: nonnegative scalar relative loss tolerance or NULL for the default branch
# near_tie_abs: nonnegative scalar additive loss tolerance
# rq_method: one quantreg solver name: fn or br
quantile_match_step <- function(Xs, ys, Xt, yt,
                                tau0 = 0.9,
                                tau_grid = seq(0.1, 0.99, by = 0.01),
                                standardize = FALSE,
                                ensure_tau0_in_grid = TRUE,
                                prefer_tau0_on_near_ties = TRUE,
                                near_tie_rel = NULL,   # NULL -> auto: 2*sqrt(log K / nT)
                                near_tie_abs = 0,
                                rq_method = c("fn","br")) {
  
  rq_method <- match.arg(rq_method)
  
  # Coerce to matrices
  if (!is.matrix(Xs)) Xs <- as.matrix(Xs)
  if (!is.matrix(Xt)) Xt <- as.matrix(Xt)
  
  stopifnot(is.numeric(ys), is.numeric(yt),
            length(ys) == nrow(Xs), length(yt) == nrow(Xt),
            ncol(Xs) == ncol(Xt),
            is.numeric(tau0), tau0 > 0, tau0 < 1,
            is.numeric(tau_grid), all(tau_grid > 0 & tau_grid < 1))
  
  # Optionally ensure tau0 is evaluated
  if (ensure_tau0_in_grid) {
    tau_grid <- sort(unique(c(tau_grid, tau0)))
  }
  
  # Optional joint standardization (pooled)
  cen <- rep(0, ncol(Xs)); sc <- rep(1, ncol(Xs))
  if (standardize) {
    cen <- colMeans(Xt)                        
    sc  <- apply(Xt, 2, sd); sc[sc == 0] <- 1   
    Xs  <- scale(Xs, center = cen, scale = sc)     
    Xt  <- scale(Xt, center = cen, scale = sc) 
  }
  
  # Align Xt columns to Xs (if both named)
  if (!is.null(colnames(Xs)) && !is.null(colnames(Xt))) {
    if (!all(colnames(Xs) %in% colnames(Xt))) {
      missing_cols <- setdiff(colnames(Xs), colnames(Xt))
      stop("Xt is missing columns: ", paste(missing_cols, collapse = ", "))
    }
    Xt <- Xt[, colnames(Xs), drop = FALSE]
  }
  
  p <- ncol(Xs); K <- length(tau_grid)
  alpha_s_hat <- numeric(K)
  beta_s_hat  <- matrix(NA_real_, p, K,
                        dimnames = list(colnames(Xs), paste0("tau=", tau_grid)))
  alpha_t_hat <- numeric(K)
  losses      <- numeric(K)
  
  # Main loop over candidate taus
  for (k in seq_len(K)) {
    tk <- tau_grid[k]
    dfS <- data.frame(y = ys, Xs, check.names = FALSE)
    
    # Source fit at tau = tk (get both intercept and slope; we only use slope)
    fitS <- rq(y ~ ., tau = tk, data = dfS, method = rq_method)
    coefs <- coef(fitS)
    alpha_s_hat[k] <- unname(coefs[1])
    
    # Map slope coefficients to Xs column order
    if (is.null(colnames(Xs))) {
      beta_s_hat[, k] <- unname(coefs[-1])
    } else {
      bn <- names(coefs)[-1]
      idx <- match(colnames(Xs), bn)
      if (any(is.na(idx))) {
        stop("Name mismatch at tau=", tk, ". Missing: ",
             paste(colnames(Xs)[is.na(idx)], collapse = ", "))
      }
      beta_s_hat[, k] <- unname(coefs[-1][idx])
    }
    
    # Profile the target intercept at tau0 via sample quantile (deterministic)
    r_k <- as.numeric(yt - Xt %*% beta_s_hat[, k])
    alpha_t_hat[k] <- as.numeric(quantile(r_k, probs = tau0, type = 8, names = FALSE))
    
    # Target profiled loss at tau0
    losses[k] <- mean(.rho(r_k - alpha_t_hat[k], tau0))
  }
  
  # Near-tie selection logic (prefer tau0 if within tolerance)
  minL <- min(losses)
  nT   <- nrow(Xt)
  if (is.null(near_tie_rel)) {
    near_tie_rel <- sqrt(log(K) / max(10L, nT))  # mild, data-driven default
    near_tie_rel <- min(near_tie_rel, 1e-3)
  }
  thresh <- minL * (1 + near_tie_rel) + near_tie_abs
  near   <- which(losses <= thresh)
  
  idx_tau0 <- which.min(abs(tau_grid - tau0))
  
  reason <- "global_min"
  if (prefer_tau0_on_near_ties && length(idx_tau0) == 1 && idx_tau0 %in% near) {
    k_star <- idx_tau0
    reason <- "near_tie_pref_tau0"
  } else {
    # pick the near-minimizer closest to tau0 (stable)
    k_star <- near[ which.min(abs(tau_grid[near] - tau0)) ]
    if (!(k_star %in% which.min(losses))) reason <- "near_min_closest_to_tau0"
  }
  
  # Selected (std-space) coefficients
  beta_hat_std  <- beta_s_hat[, k_star, drop = TRUE]
  alpha_hat_std <- alpha_t_hat[k_star]
  
  # Convert selected coefficients back to raw/original X scale if standardized
  if (standardize) {
    beta_hat_raw  <- beta_hat_std / sc
    alpha_hat_raw <- as.numeric(alpha_hat_std - sum((cen / sc) * beta_hat_std))
    all_slopes_raw <- sweep(beta_s_hat, 1, sc, "/")
  } else {
    beta_hat_raw  <- beta_hat_std
    alpha_hat_raw <- alpha_hat_std
    all_slopes_raw <- beta_s_hat
  }
  
  losses_table <- data.frame(
    tau = tau_grid,
    loss = losses,
    alpha_source = alpha_s_hat,
    alpha_target_profiled = alpha_t_hat
  )
  losses_table$selected <- FALSE
  losses_table$selected[k_star] <- TRUE
  
  out <- list(
    tau_hat        = tau_grid[k_star],
    selection_rule = reason,
    # std-space (used in the optimization)
    alpha_hat      = alpha_hat_std,
    beta_hat       = beta_hat_std,
    # raw-space (safe to use on original, unscaled X)
    alpha_hat_raw  = alpha_hat_raw,
    beta_hat_raw   = beta_hat_raw,
    # diagnostics / bookkeeping
    losses_table   = losses_table,
    all_slopes     = beta_s_hat,
    all_slopes_raw = all_slopes_raw,
    center         = if (standardize) cen else NULL,
    scale          = if (standardize) sc  else NULL,
    standardize    = standardize,
    tau0           = tau0
  )
  class(out) <- c("qr_quantile_match", class(out))
  out
}

# Helper: compare matched slope to target QR slope at tau0
# Compare matched and target-only slopes. Returns a list of selected quantile and scale, both
#   p-vectors, their signed and absolute differences (p), and scalar L1, L2 and maximum norms.
# res: qr_quantile_match list from quantile_match_step fitted on the same p predictors
# Xt: numeric target design matrix, nT by p, without intercept
# yt: numeric response vector of length nT
# tau0: scalar target quantile in (0,1)
# compare_on: one comparison scale: raw, std, or auto (use scales stored in res)
# rq_method: one quantreg solver name: fn or br
beta_diff_metrics <- function(res, Xt, yt, tau0 = res$tau0,
                              compare_on = c("auto","std","raw"),
                              rq_method = c("fn","br")) {
  rq_method <- match.arg(rq_method)
  compare_on <- match.arg(compare_on)
  
  if (!is.matrix(Xt)) Xt <- as.matrix(Xt)
  stopifnot(is.numeric(yt), length(yt) == nrow(Xt))
  
  # Decide space to compare in
  use_std <- if (compare_on == "auto") isTRUE(res$standardize) else (compare_on == "std")
  if (use_std) {
    Xt_use <- scale(Xt, center = res$center, scale = res$scale)
    bhat <- res$beta_hat
  } else {
    Xt_use <- Xt
    bhat <- if (!is.null(res$beta_hat_raw)) res$beta_hat_raw else res$beta_hat
  }
  
  dfT <- data.frame(y = yt, Xt_use, check.names = FALSE)
  beta_tgt <- coef(rq(y ~ ., tau = tau0, data = dfT, method = rq_method))[-1]
  
  # Align by names if possible
  if (!is.null(names(bhat)) && !is.null(names(beta_tgt))) {
    idx <- match(names(bhat), names(beta_tgt))
    if (any(is.na(idx))) stop("Name mismatch between res$beta_hat and Xt columns.")
    beta_tgt <- beta_tgt[idx]
  } else {
    if (length(beta_tgt) != length(bhat)) stop("Dimension mismatch in slope vectors.")
  }
  
  diff <- as.numeric(bhat - beta_tgt)
  names(diff) <- names(bhat)
  
  list(
    tau_star       = if (!is.null(res$tau_hat)) res$tau_hat else NA_real_,
    space          = if (use_std) "standardized" else "raw",
    beta_tau_star  = bhat,
    beta_tau0      = beta_tgt,
    diff           = diff,
    l1_norm        = sum(abs(diff)),
    l2_norm        = sqrt(sum(diff^2)),
    linf_norm      = max(abs(diff)),
    per_coord_abs  = abs(diff)
  )
}



# # Example
# source("simulate_data_inference.R")
# set.seed(42)
# nT <- 150; nS <- 400
# p_cont <- 4
# 
# # True slopes: last entry corresponds to Yes/No
# beta_T <- c(0.15, -0.05, 0.08, 0.10, 0.20)  # target
# beta_S <- beta_T + c(0.03, 0.00, -0.02, 0.01, 0.05) # small shift in source
# 
# # Target and Source data
# T_dat <- simulate_hospital_data(nT, p_cont, yes_prob = 0.6,
#                                 dgp = "lognormal",
#                                 beta = beta_T, alpha = 8.6, sigma = 0.55, tau = 0.9)
# S_dat <- simulate_hospital_data(nS, p_cont, yes_prob = 0.55,
#                                 dgp = "lognormal",
#                                 beta = beta_S, alpha = 8.4, sigma = 0.65, tau = 0.85)
# 
# Xt <- T_dat$X; yt <- T_dat$y
# Xs <- S_dat$X; ys <- S_dat$y
# 
# res <- quantile_match_step(Xs, ys, Xt, yt, tau0 = 0.8,
#                            tau_grid = seq(0.01, 0.99, by = 0.01),
#                            standardize = TRUE)
# options(bitmapType = "cairo")
# 
# plot(res$losses_table$tau, res$losses_table$loss, type="b",
#      xlab="source τ", ylab="profiled target loss at τ0")
# abline(v = res$tau_hat, lty = 2)
# res$tau_hat

# qlaplace <- function(p, scale = 1) ifelse(p < 0.5, scale * log(2*p),
#                                           -scale * log(2*(1-p)))
# 
# rLaplace <- function(n, scale = 1) {
#   u <- runif(n); ifelse(u < 0.5, scale * log(2*u), -scale * log(2*(1-u)))
# }
# 
# # One-site: y = alpha + X %*% beta + X1 * eps
# simulate_site <- function(n, p = 5,
#                           alpha = 0, beta = rep(0, p),
#                           err = c("normal","laplace"), scale = 1,
#                           nonneg_x1 = TRUE, seed = NULL) {
#   err <- match.arg(err)
#   stopifnot(length(beta) == p)
#   if (!is.null(seed)) set.seed(seed)
#   
#   X <- matrix(rnorm(n * p), n, p)
#   colnames(X) <- paste0("x", 1:p)
#   if (nonneg_x1) X[,1] <- runif(n, 0, 1)  # keep X1 >= 0 so QR is linear in X
#   
#   eps <- if (err == "normal") rnorm(n, 0, scale) else rLaplace(n, scale)
#   y <- as.numeric(alpha + X %*% beta + X[,1] * eps)
#   
#   true_beta <- function(tau) {
#     qeps <- if (err == "normal") qnorm(tau, 0, scale) else qlaplace(tau, scale)
#     b <- beta; b[1] <- beta[1] + qeps; b
#   }
#   true_alpha <- function(tau) alpha
#   
#   list(X = X, y = y, alpha = alpha, beta = beta,
#        err = err, scale = scale,
#        true_beta = true_beta, true_alpha = true_alpha)
# }
# 
# set.seed(2025)
# p     <- 5
# nS    <- 800
# nT    <- 300
# 
# beta_S <- c(1.0, -0.5, 0.2, 0.0, 0.4)
# beta_T <- c(0.8, -0.3, 0.1, 0.2, 0.3)
# 
# S <- simulate_site(nS, p, alpha = 0, beta = beta_S, err = "normal",  scale = 1.5, nonneg_x1 = TRUE)
# T <- simulate_site(nT, p, alpha = 0, beta = beta_T, err = "laplace", scale = 1.0, nonneg_x1 = TRUE)
# 
# Xs <- S$X; ys <- S$y
# Xt <- T$X; yt <- T$y
# 
# tau0  <- 0.9
# tau_grid <- seq(0.01, 0.99, by = 0.01)
# # 
# res <- quantile_match_step(Xs, ys, Xt, yt, tau0 = tau0, tau_grid = tau_grid, standardize = FALSE)
# #
# res$tau_hat

