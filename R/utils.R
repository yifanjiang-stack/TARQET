## helpers
check_loss_vec <- function(r, tau_vec) r * (tau_vec - as.numeric(r < 0))
soft_thresh <- function(z, kappa) sign(z) * pmax(abs(z) - kappa, 0)

# Subgradient of mean check-loss for per-row tau
qr_subgrad <- function(X, y, beta, tau_vec) {
  r <- y - as.numeric(X %*% beta)
  -(t(X) %*% (tau_vec - as.numeric(r < 0))) / nrow(X)
}

## Gaussian kernel and default bandwidth for density at 0
.K <- function(u) dnorm(u)

.bandwidth_default <- function(r) {
  n <- length(r); if (n <= 1) return(0.1)
  1.06 * stats::sd(r) * n^(-1/5)
}



## Target-only score and J for quantile regression
## X must already include the intercept as the first column (all 1's)


## target only

fit_target_only <- function(Xt, yt, tau0) {
  df <- data.frame(y = yt, X = I(Xt))
  # rq needs explicit design matrix; include intercept in formula
  fit <- rq(y ~ . , tau = tau0, data = as.data.frame(cbind(y = yt, Xt)))
  coefs <- coef(fit)
  alpha_hat <- unname(coefs[1])
  beta_hat  <- unname(coefs[-1])
  list(alpha = alpha_hat, beta = beta_hat)
}

## Error metrics
vec_l1 <- function(v) sum(abs(v))
vec_l2 <- function(v) sqrt(sum(v^2))

check_loss_pinball <- function(y, X, alpha, beta, tau) {
  r <- as.numeric(y - (alpha + X %*% beta))
  mean(r * (tau - (r < 0)))
}

alpha_refit_for_beta <- function(y_tr, X_tr, beta, tau) {
  r_tr <- as.numeric(y_tr - X_tr %*% beta)
  ## sample τ-quantile of residuals gives argmin over α of Σ ρτ(y - α - x^Tβ)
  unname(quantile(r_tr, probs = tau, type = 8))
}

# target-only Wald-like CI via rq (nid se)
target_only_inference_rq <- function(Xt, yt, tau0, level = 0.95,
                                     se_method = c("nid","ker","boot"),
                                     B_boot = 500) {
  se_method <- match.arg(se_method)
  fit  <- quantreg::rq(y ~ ., tau = tau0, data = as.data.frame(cbind(y = yt, Xt)))
  out  <- .rq_ci_from_summary(fit, level = level, se_method = se_method,
                              B = if (se_method == "boot") B_boot else NULL)
  out
}

.se_method_for_setting <- function(setting) {
  if (identical(setting, "Heteroscedastic")) "ker" else "nid"
}

# extract slope CIs from rq summary (direct or bootstrap SE)
.rq_ci_from_summary <- function(fit, level = 0.95, se_method = "nid", B = NULL) {
  if (identical(se_method, "boot")) {
    # bootstrap SE via quantreg; Wald CI using bootstrap SE
    summ <- if (is.null(B)) summary(fit, se = "boot") else summary(fit, se = "boot", R = B)
  } else {
    summ <- summary(fit, se = se_method)
  }
  coefs <- coef(fit); se <- summ$coefficients[, 2]
  z <- qnorm(1 - (1 - level)/2)
  ci <- cbind(lwr = coefs - z * se, upr = coefs + z * se)
  list(
  beta_hat = coefs,
  coef     = coefs,
  se       = se,
  CI       = ci,
  ci       = ci
)
}

# per-coef coverage accumulator
.new_cov_accum <- function(p) list(covered = integer(p), total = integer(p))
.accum_cov <- function(acc, lwr, upr, beta_true) {
  hit <- as.integer((lwr <= beta_true) & (beta_true <= upr))
  acc$covered <- acc$covered + hit
  acc$total   <- acc$total   + 1L
  acc
}

## CI: (p+1) x 2 matrix, first row = intercept
## beta_true: length p vector of true slopes
slope_coverage_vec <- function(ci, beta_true, eps = 1e-12) {
  # ci: matrix/data.frame with columns (lower, upper) or (lwr, upr)
  # beta_true: numeric vector of true slopes (no intercept)
  if (is.null(ci) || length(ci) == 0) stop("ci is empty.")
  ci <- as.data.frame(ci)
  if (all(c("lower","upper") %in% names(ci))) {
    lower <- ci$lower; upper <- ci$upper
  } else if (all(c("lwr","upr") %in% names(ci))) {
    lower <- ci$lwr; upper <- ci$upr
  } else {
    stop("ci must have columns (lower, upper) or (lwr, upr).")
  }
  beta_true <- as.numeric(beta_true)
  if (length(beta_true) != length(lower)) {
    stop("Length mismatch: beta_true vs CI rows.")
  }
  as.numeric((beta_true >= lower - eps) & (beta_true <= upper + eps))
}



get_slope_CI <- function(CI_mat, p) {
  if (is.null(CI_mat)) return(NULL)
  if (nrow(CI_mat) == p) {
    CI_mat                          # slopes only
  } else if (nrow(CI_mat) == p + 1) {
    CI_mat[2:(p + 1), , drop = FALSE]  # drop intercept
  } else {
    stop("Unexpected CI dimension: nrow(CI) = ", nrow(CI_mat),
         " but p = ", p)
  }
}
