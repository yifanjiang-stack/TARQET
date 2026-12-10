suppressPackageStartupMessages({
  library(MASS)
  library(quantreg)
  library(ggplot2)
  library(dplyr)
})

## helpers
# Evaluate pinball loss. Returns one numeric loss per residual.
# r: length-n numeric residual vector
# tau_vec: numeric probability or vector of n row-specific probabilities
check_loss <- function(r, tau_vec) r * (tau_vec - as.numeric(r < 0))
# Soft-threshold each coordinate. Returns a numeric vector the length of z.
# z: numeric vector of coefficients for thresholding
# kappa: nonnegative scalar soft-threshold
soft_thresh <- function(z, kappa) sign(z) * pmax(abs(z) - kappa, 0)

# Subgradient of mean check-loss for per-row tau
# Compute the mean quantile-loss subgradient. Returns a p by 1 matrix.
# X: numeric design matrix, n by p
# y: numeric response vector of length n
# beta: numeric vector of length p, in design-column order
# tau_vec: numeric probability or vector of n row-specific probabilities
qr_subgrad <- function(X, y, beta, tau_vec) {
  r <- y - as.numeric(X %*% beta)
  -(t(X) %*% (tau_vec - as.numeric(r < 0))) / nrow(X)
}

## Gaussian kernel and default bandwidth for density at 0
# Evaluate the standard Gaussian density. Returns a numeric vector of length(u).
# u: numeric vector of residuals or kernel evaluation points
.K <- function(u) dnorm(u)

# Choose a rule-of-thumb bandwidth from residuals. Returns one number.
# r: length-n numeric residual vector
.bandwidth_default <- function(r) {
  n <- length(r); if (n <= 1) return(0.1)
  1.06 * stats::sd(r) * n^(-1/5)
}



## Target-only score and J for quantile regression
## X must already include the intercept as the first column (all 1's)


## target only

# Fit target-only quantile regression. Returns a list with scalar alpha and p slopes in beta.
# Xt: numeric target design matrix, nT by p, without intercept
# yt: numeric response vector of length nT
# tau0: scalar target quantile in (0,1)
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
# Compute the indicated vector norm. Returns one nonnegative number.
# v: numeric vector of arbitrary length whose norm is required
vec_l1 <- function(v) sum(abs(v))
# Compute the indicated vector norm. Returns one nonnegative number.
# v: numeric vector of arbitrary length whose norm is required
vec_l2 <- function(v) sqrt(sum(v^2))

# Average held-out pinball loss. Returns one number.
# y: numeric response vector of length n
# X: numeric design matrix, n by p
# alpha: scalar intercept
# beta: numeric vector of length p, in design-column order
# tau: scalar quantile in (0,1)
check_loss_pinball <- function(y, X, alpha, beta, tau) {
  r <- as.numeric(y - (alpha + X %*% beta))
  mean(r * (tau - (r < 0)))
}

# Profile the intercept for fixed slopes. Returns the scalar sample residual quantile.
# y_tr: numeric response vector of length nT
# X_tr: numeric target design matrix, nT by p, without intercept
# beta: numeric vector of length p, in design-column order
# tau: scalar quantile in (0,1)
alpha_refit_for_beta <- function(y_tr, X_tr, beta, tau) {
  r_tr <- as.numeric(y_tr - X_tr %*% beta)
  ## sample τ-quantile of residuals gives argmin over α of Σ ρτ(y - α - x^Tβ)
  unname(quantile(r_tr, probs = tau, type = 8))
}

# target-only Wald-like CI via rq (nid se)
# Compute Wald intervals for an rq fit. Returns coef and se of length p+1 and a (p+1) by 2 ci
#   matrix.
# Xt: numeric target design matrix, nT by p, without intercept
# yt: numeric response vector of length nT
# tau0: scalar target quantile in (0,1)
# level: scalar confidence level in (0,1)
# se_method: one quantreg standard-error method: nid, ker, or boot
# B_boot: integer number of bootstrap draws for boot standard errors
target_only_inference_rq <- function(Xt, yt, tau0, level = 0.95,
                                     se_method = c("nid","ker","boot"),
                                     B_boot = 500) {
  se_method <- match.arg(se_method)
  fit  <- quantreg::rq(y ~ ., tau = tau0, data = as.data.frame(cbind(y = yt, Xt)))
  out  <- .rq_ci_from_summary(fit, level = level, se_method = se_method,
                              B = if (se_method == "boot") B_boot else NULL)
  out
}

# Select the standard-error method for a simulation setting. Returns one method string.
# setting: one character string, selects ker for Heteroscedastic and nid otherwise
.se_method_for_setting <- function(setting) {
  if (identical(setting, "Heteroscedastic")) "ker" else "nid"
}

# extract slope CIs from rq summary (direct or bootstrap SE)
# Compute Wald intervals for an rq fit. Returns coef and se of length p+1 and a (p+1) by 2 ci
#   matrix.
# fit: fitted quantreg rq object with one intercept and p slopes
# level: scalar confidence level in (0,1)
# se_method: one quantreg standard-error method: nid, ker, or boot
# B: integer number of bootstrap draws or NULL for the default branch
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
  list(coef = coefs, se = se, ci = ci)
}

# per-coef coverage accumulator
# Initialize a list of two length-p integer vectors: covered and total counts.
# p: positive integer number of predictors
.new_cov_accum <- function(p) list(covered = integer(p), total = integer(p))
# Increment per-slope inclusion and trial counts. Returns acc with updated length-p covered and
#   total vectors.
# acc: list with integer vectors covered and total, each length p
# lwr: p numeric lower interval endpoints, in slope order
# upr: p numeric upper interval endpoints, paired with lwr
# beta_true: p numeric true slopes in interval-row order
.accum_cov <- function(acc, lwr, upr, beta_true) {
  hit <- as.integer((lwr <= beta_true) & (beta_true <= upr))
  acc$covered <- acc$covered + hit
  acc$total   <- acc$total   + 1L
  acc
}

## CI: (p+1) x 2 matrix, first row = intercept
## beta_true: length p vector of true slopes
# Check each true slope against its interval. Returns p numeric indicators.
# CI: numeric (p+1) by 2 interval matrix, intercept first, columns lower and upper
# beta_true: p numeric true slopes in interval-row order
slope_coverage_vec <- function(CI, beta_true) {
  p <- length(beta_true)
  # assume intercept is first row
  CI_slopes <- CI[2:(p + 1), , drop = FALSE]
  as.numeric(
    (beta_true >= CI_slopes[, "lower"]) &
      (beta_true <= CI_slopes[, "upper"])
  )
}

# Extract slope intervals, dropping an intercept row if present. Returns a p by 2 matrix or NULL
#   when CI_mat is NULL.
# CI_mat: numeric interval matrix, two endpoint columns and p slopes with an optional leading
#   intercept row, or NULL
# p: positive integer number of predictors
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

# Aggregate replication rows. Returns a tibble, one row per grouping combination, with group
#   labels and averaged L1, L2, CheckTest, Predicloss metrics as calculated below.
# df: replicate-level data frame with grouping columns setting, zmis, x_axis, method,
#   error_type, source_number, tau0 and L1, L2, CheckTest, Predicloss
summarize_avg_errors <- function(df) {
  # averages across replications for each x point and method
  agg <- df |>
    dplyr::group_by(setting,zmis, x_axis, method, error_type, source_number, tau0) |>
    dplyr::summarise(
      avg_L1 = mean(L1),
      avg_L2 = mean(L2),
      avg_CheckTest = mean(CheckTest),
      avg_Predicloss=mean(Predicloss),
      .groups = "drop"
    ) |>
    dplyr::arrange(setting, x_axis, method)
  print(agg)
  invisible(agg)
}


# Aggregate replication rows. Returns a tibble, one row per grouping combination, with group
#   labels and averaged L1, L2, CheckTest, Predicloss metrics as calculated below.
# df: replicate-level data frame with grouping columns setting, x_axis, method, error_type,
#   source_number, tau0 and L1, L2, CheckTest, Predicloss
summarize_avg_home_errors <- function(df) {
  # averages across replications for each x point and method
  agg <- df |>
    dplyr::group_by(setting,  x_axis, method, error_type, source_number, tau0) |>
    dplyr::summarise(
      avg_L1 = mean(L1),
      avg_L2 = mean(L2),
      avg_CheckTest = mean(CheckTest),
      avg_Predicloss= mean(Predicloss),
      .groups = "drop"
    ) |>
    dplyr::arrange(setting, x_axis, method)
  print(agg)
  invisible(agg)
}


# Aggregate replication rows. Returns a tibble, one row per grouping combination, with a
#   list-column of coordinate-wise mean coverage indicators.
# df: replicate-level data frame with grouping columns setting, x_axis, method, error_type,
#   source_number, tau0 and cover (list-column of equal-length indicator vectors)
summarize_coverage <- function(df) {
  df |>
    dplyr::group_by(setting, x_axis, method, error_type, source_number, tau0) |>
    dplyr::summarise(
      coverage = list({
        cov_mat <- do.call(rbind, cover)
        colMeans(cov_mat)
      }),
      .groups = "drop"
    )
}


