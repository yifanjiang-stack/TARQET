suppressPackageStartupMessages({
  library(MASS)
  library(quantreg)
  library(ggplot2)
  library(dplyr)
})

source("../simulation/inference_fast.R")
source("../simulation/transfer_quantile_multi.R")
source("../simulation/simulate_data_inference.R")
source("../simulation/matching_quantile.R")

## Helpers

# target-only fit using quantreg::rq
# Fit target QR from an n-by-p numeric matrix Xt, length-n numeric
# response yt and scalar quantile tau0. Returns an intercept and p slopes.
fit_target_only <- function(Xt, yt, tau0) {
  fit <- quantreg::rq(y ~ ., tau = tau0, data = as.data.frame(cbind(y = yt, Xt)))
  cf <- coef(fit)
  list(alpha = unname(cf[1]), beta = unname(cf[-1]))
}

# simple error metrics
# Return the scalar L1 norm of numeric vector v.
vec_l1 <- function(v) sum(abs(v))
# Return the scalar Euclidean norm of numeric vector v.
vec_l2 <- function(v) sqrt(sum(v^2))

# target-only Wald-like CI via rq (nid se)
# Fit target QR to n-by-p numeric Xt and length-n yt at probability tau0.
# level is CI coverage, se_method selects the SE calculation and B_boot
# is the bootstrap draw count. Returns p+1 coefficients and SEs and a
# (p+1)-by-2 matrix of interval endpoints, intercept first.
target_only_inference_rq <- function(Xt, yt, tau0, level = 0.95,
                                     se_method = c("nid","ker","boot"),
                                     B_boot = 500) {
  se_method <- match.arg(se_method)
  fit  <- quantreg::rq(y ~ ., tau = tau0, data = as.data.frame(cbind(y = yt, Xt)))
  out  <- .rq_ci_from_summary(fit, level = level, se_method = se_method,
                              B = if (se_method == "boot") B_boot else NULL)
  out
}

# summarizer for averages over replications
# Summarize a replication-level data frame df with grouping columns and
# a list-column of length-p coverage indicators. Returns counts and rates
# by setting, axis value, method and coefficient.
summarize_per_beta_coverage <- function(df) {
  stopifnot(all(c("setting","x_axis","method","cov_each") %in% names(df)))
  # expand list-column cov_each to long form
  # Return integer indices for one coefficient vector v (empty for NULL).
  idx_map <- function(v) if (is.null(v)) integer(0) else seq_along(v)
  df |>
    dplyr::mutate(beta_j = lapply(cov_each, idx_map),
                  covered = cov_each) |>
    tidyr::unnest(c(beta_j, covered)) |>
    dplyr::group_by(setting, x_axis, x_label, method, beta_j) |>
    dplyr::summarise(
      covered_times = sum(covered, na.rm = TRUE),
      total_reps    = dplyr::n(),
      coverage_rate = covered_times / total_reps,
      .groups = "drop"
    ) |>
    dplyr::arrange(setting, x_axis, method, beta_j)
}

# Summarize replication-level data frame df with error metrics and
# length-p lists of bounds and indicators. Returns means by setting, grid
# value, method, coefficient and error family.
summarize_avg <- function(df) {
  stopifnot(all(c("setting","x_axis","x_label","method",
                  "ci_lwr","ci_upr","cov_each") %in% names(df)))
  # Return integer indices for one coefficient vector v (empty for NULL).
  idx_map <- function(v) if (is.null(v)) integer(0) else seq_along(v)
  df |>
    dplyr::mutate(
      beta_j  = lapply(ci_lwr, idx_map),
      lwr     = ci_lwr,
      upr     = ci_upr,
      covered = cov_each
    ) |>
    tidyr::unnest(c(beta_j, lwr, upr, covered)) |>
    dplyr::group_by(setting, x_axis, x_label, method, beta_j, err) |>
    dplyr::summarise(
      avg_L1       = mean(L1),
      avg_L2       = mean(L2),
      avg_ci_width = mean(upr - lwr),
      avg_cov_rate = mean(covered),     # per-β_j coverage rate
      avg_lwr      = mean(lwr),
      avg_upr      = mean(upr),
      .groups = "drop"
    ) |>
    dplyr::arrange(setting, x_axis, method, beta_j)
}

# choose se method for target-only given setting
# Map one setting label (character scalar) to one target QR SE-method string.
.se_method_for_setting <- function(setting) {
  if (identical(setting, "Heteroscedastic")) "ker" else "nid"
}

# extract slope CIs from rq summary (direct or bootstrap SE)
# Construct Wald intervals from an rq fit. level is a probability,
# se_method is a method string and B is an optional bootstrap count.
# Returns coefficient and SE vectors and a two-column CI matrix.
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
# Initialize two length-p integer count vectors for a scalar slope count p.
.new_cov_accum <- function(p) list(covered = integer(p), total = integer(p))
# Update the covered and total counts in list acc using length-p numeric
# lower limits lwr, upper limits upr and truths beta_true. Returns the list.
.accum_cov <- function(acc, lwr, upr, beta_true) {
  hit <- as.integer((lwr <= beta_true) & (beta_true <= upr))
  acc$covered <- acc$covered + hit
  acc$total   <- acc$total   + 1L
  acc
}

## Homogeneous: varying beta_shift_sd
## (nT, nS fixed; target held fixed per replication)

# Generate and fit two methods per setting and replication. reps, nT, nS,
# M and p are scalar counts (replications, target rows, rows per source,
# sources and slopes). tau0 and level are probabilities. beta_T is a
# length-p numeric vector or NULL. Both study calls pass domain_weights = NULL.
# In the model the domain weights form a numeric vector of length M+1:
# target first (nT/N by default), then one per source in Xs_list order (nS/N
# for equal source sizes), where N = nT + M*nS. This wrapper forwards the
# argument unchanged. The fitter normalizes finite nonnegative weights to unit
# total after dividing each domain weight among its rows (positive total required). err selects one source-error family;
# seed is an integer. target_infer and trans_infer select inference modes;
# B_boot is the number of draws for a bootstrap branch. Returns a data
# frame with method-level errors, mean interval width and coverage, and
# length-p lists of slope limits/indicators per method and replication.
# beta_shift_sd_grid is a numeric vector of slope-perturbation SDs and
# match_intercept is a scalar logical passed to the generator.
simulate_homogeneous_beta_shift <- function(
    beta_shift_sd_grid = c(0, 0.01, 0.02, 0.05, 0.10),
    reps = 500,
    nT = 120, nS = 300, M = 3, p = 20, tau0 = 0.9,
    beta_T = NULL,
    match_intercept = FALSE,     # tau*_m = tau0
    domain_weights = NULL,       # NULL => ns/N
    err = c("normal", "uniform", "laplace"), 
    seed = 1,
    # NEW: inference toggles (defaults preserve old behavior)
    target_infer = c("direct","bootstrap"),
    trans_infer  = c("wald","bootstrap"),
    level = 0.95,
    B_boot = 500
) {
  target_infer <- match.arg(target_infer)
  trans_infer  <- match.arg(trans_infer)
  
  set.seed(seed)
  results <- list()
  
  beta_T_use <- if (is.null(beta_T)) classic_beta(p) else beta_T
  stopifnot(is.numeric(beta_T_use), length(beta_T_use) == p)
  
  # NEW: per-coef coverage accumulators (slopes only)
  cov_target <- .new_cov_accum(p)
  cov_trans  <- .new_cov_accum(p)
  err_S <- rep(list(err_family(err, sd = 1)), M)
  
  for (g in seq_along(beta_shift_sd_grid)) {
    bs <- beta_shift_sd_grid[g]
    for (r in 1:reps) {
      set.seed(seed + 100000L * g + r)  # stable per-grid/per-rep seed
      
      H <- gen_homogeneous(
        nT = nT, nS = nS, M = M, p = p, tau0 = tau0,
        beta_T = beta_T_use,
        beta_shift_sd = bs,
        err_S = err_S,
        match_intercept = match_intercept
      )
      Xt <- H$target$X; yt <- H$target$y
      Xs_list <- lapply(H$sources, `[[`, "X")
      ys_list <- lapply(H$sources, `[[`, "y")
      taustars <- if (!is.null(H$tau_star)) H$tau_star else H$oracle$tau_star
      
      beta_true <- H$target$beta  # location model truth (τ-invariant)
      idx_slopes <- 2:(p + 1)
      
      ## Target-only
      to <- fit_target_only(Xt, yt, tau0)
      e_to <- to$beta - beta_true
      l1_to <- vec_l1(e_to); l2_to <- vec_l2(e_to)
      
      # inference + CI from the inference function (direct or bootstrap)
      se_m <- if (target_infer == "bootstrap") "boot" else "nid"
      to_inf <- target_only_inference_rq(Xt, yt, tau0, level = level,
                                         se_method = se_m, B_boot = B_boot)
      to_ci <- to_inf$ci[idx_slopes, , drop = FALSE]
      to_cov <- as.numeric((to_ci[, "lwr"] <= beta_true) & (beta_true <= to_ci[, "upr"]))
      cov_target <- .accum_cov(cov_target, to_ci[, "lwr"], to_ci[, "upr"], beta_true)
      to_cov_rate <- mean(to_cov)
      to_ci_width <- mean(to_ci[, "upr"] - to_ci[, "lwr"])
      
      # TransQR
      # # 
      for(i in 1:M){
        Xs<-Xs_list[[i]]
        ys<-ys_list[[i]]
        res <- quantile_match_step(Xs, ys, Xt, yt, tau0 = tau0, tau_grid = seq(0.01, 0.99, by = 0.01), standardize = TRUE)
        taustars[i]<- res$tau_hat
      }
      
      fit_tr <- atrans_qr_full_multi(
        Xt, yt, Xs_list, ys_list, tau0 = tau0, taustars = taustars,
        domain_weights = domain_weights,
        lambda = 0, standardize = TRUE, common_scalar = TRUE, ridge = 1e-6
      )
      # back-transform slopes to original scale for error
      beta_tr_orig <- fit_tr$beta / fit_tr$pooled$scale
      e_tr <- beta_tr_orig - beta_true
      l1_tr <- vec_l1(e_tr); l2_tr <- vec_l2(e_tr)
      
      if (trans_infer == "wald") {
        # Wald via inference function: use its SEs and build CI at 'level'
        tr_inf <- atrans_qr_inference(fit_tr, Xt, yt, tau0, level = level, scale = "original")
        tr_tab <- tr_inf$coef_table
        z <- qnorm(1 - (1 - level)/2)
        tr_ci <- cbind(lwr = tr_tab$estimate - z * tr_tab$se,
                       upr = tr_tab$estimate + z * tr_tab$se)
      } else {
        # Bootstrap via inference function: ask for per-coef contrasts
        p_sl <- ncol(Xt)
        L <- diag(1 + p_sl)
        rownames(L) <- c("(Intercept)", paste0("x", seq_len(p_sl)))
        boot <- atrans_qr_bootstrap(
          fit_tr, Xt, yt, tau0,
          B = B_boot, multipliers = "rademacher",
          scale = "original", contrasts = L, level = level
        )
        tr_ci <- boot$contrasts$ci
      }
      
      tr_ci_sl <- tr_ci[idx_slopes, , drop = FALSE]
      tr_cov <- as.numeric((tr_ci_sl[, "lwr"] <= beta_true) & (beta_true <= tr_ci_sl[, "upr"]))
      cov_trans <- .accum_cov(cov_trans, tr_ci_sl[, "lwr"], tr_ci_sl[, "upr"], beta_true)
      tr_cov_rate <- mean(tr_cov)
      tr_ci_width <- mean(tr_ci_sl[, "upr"] - tr_ci_sl[, "lwr"])
      
      results[[length(results) + 1]] <- data.frame(
        setting  = "Homogeneous",
        x_axis   = bs,
        err=err,
        x_label  = "beta_shift_sd",
        method   = c("Target-only", "TransQR"),
        L1       = c(l1_to, l1_tr),
        L2       = c(l2_to, l2_tr),
        ci_width = c(to_ci_width, tr_ci_width),
        cov_rate = c(to_cov_rate, tr_cov_rate),
        # NEW: store slope-wise CI bounds and coverage per beta_j
        ci_lwr   = I(list(to_ci[, "lwr"],      tr_ci_sl[, "lwr"])),
        ci_upr   = I(list(to_ci[, "upr"],      tr_ci_sl[, "upr"])),
        cov_each = I(list(
          as.integer((to_ci[, "lwr"] <= beta_true) & (beta_true <= to_ci[, "upr"])),
          as.integer((tr_ci_sl[, "lwr"] <= beta_true) & (beta_true <= tr_ci_sl[, "upr"]))
        ))
      )
    }
  }
  out <- dplyr::bind_rows(results)
  
  # attach per-coef coverage as an attribute (does not change your table)
  attr(out, "per_coef_coverage") <- list(
    Homogeneous = list(
      target_only = cov_target,
      transferred = cov_trans,
      level = level,
      reps = reps
    )
  )
  out
}


## Heteroscedastic varying scalar z-shift
## (nT, nS fixed; target held fixed per replication)

# Generate and fit two methods per setting and replication. reps, nT, nS,
# M and p are scalar counts (replications, target rows, rows per source,
# sources and slopes). tau0 and level are probabilities. beta_T is a
# length-p numeric vector or NULL. Both study calls pass domain_weights = NULL.
# In the model the domain weights form a numeric vector of length M+1:
# target first (nT/N by default), then one per source in Xs_list order (nS/N
# for equal source sizes), where N = nT + M*nS. This wrapper forwards the
# argument unchanged. The fitter normalizes finite nonnegative weights to unit
# total after dividing each domain weight among its rows (positive total required). err selects one source-error family;
# seed is an integer. target_infer and trans_infer select inference modes;
# B_boot is the number of draws for a bootstrap branch. Returns a data
# frame with method-level errors, mean interval width and coverage, and
# length-p lists of slope limits/indicators per method and replication.
# misalign_z_grid is a numeric vector of misalignment shifts. gamma_T is
# one target scale and gamma_S supplies the M source scales.
simulate_hetero_misalignment <- function(
    misalign_z_grid = c(0, 0.05, 0.10, 0.20, 0.30),
    reps = 500,
    nT = 120, nS = 300, M = 3, p = 20, tau0 = 0.9,
    beta_T = NULL,
    gamma_T = 0.8, gamma_S = c(0.8, 1.0, 0.6),
    domain_weights = NULL,
    err = c("normal", "uniform", "laplace"), 
    seed = 2,
    # NEW: inference toggles (defaults preserve old behavior)
    target_infer = c("direct","bootstrap"),
    trans_infer  = c("wald","bootstrap"),
    level = 0.95,
    B_boot = 500
) {
  target_infer <- match.arg(target_infer)
  trans_infer  <- match.arg(trans_infer)
  
  set.seed(seed)
  results <- list()
  
  beta_T_use <- if (is.null(beta_T)) classic_beta(p) else beta_T
  stopifnot(is.numeric(beta_T_use), length(beta_T_use) == p)
  
  cov_target <- .new_cov_accum(p)
  cov_trans  <- .new_cov_accum(p)
  err_S <- rep(list(err_family(err, sd = 1)), M)
  for (g in seq_along(misalign_z_grid)) {
    zmis <- misalign_z_grid[g]
    for (r in 1:reps) {
      set.seed(seed + 100000L * g + r)
      
      H <- gen_hetero(
        nT = nT, nS = nS, M = M, p = p, tau0 = tau0,
        # hetero along x1 for everyone (classic)
        vary_idx_T = 1L,
        vary_idx_S = rep(1L,M),
        tau_star_match = rep(0.9, M),
        gamma_T = gamma_T, gamma_S = gamma_S,
        beta_base_T = beta_T_use,
        
        # errors
        err_T = err_family("normal", sd = 1),
        err_S = err_S,              # your existing list is fine
        # matching / alignment
        force_exact_match = TRUE,  # use classic τ* = Φ((γ_T/γ_m) Φ^{-1}(τ0))
        misalign_z = zmis,
        seed = NULL
      )
      Xt <- H$target$X; yt <- H$target$y
      Xs_list <- lapply(H$sources, `[[`, "X")
      ys_list <- lapply(H$sources, `[[`, "y")
      
      taustars <- if (!is.null(H$tau_star)) H$tau_star else H$alignment$tau_star_misaligned
      tau_orac <- H$alignment$tau_star_oracle
      tau_mis  <- mean(abs(taustars - tau_orac))
      
      beta_true <- H$target$beta_true_at_tau0
      idx_slopes <- 2:(p + 1)
      
      ## Target-only
      to <- fit_target_only(Xt, yt, tau0)
      e_to <- to$beta - beta_true
      l1_to <- vec_l1(e_to); l2_to <- vec_l2(e_to)
      
      se_m <- if (target_infer == "bootstrap") "boot" else "ker"
      to_inf <- target_only_inference_rq(Xt, yt, tau0, level = level,
                                         se_method = se_m, B_boot = B_boot)
      to_ci <- to_inf$ci[idx_slopes, , drop = FALSE]
      to_cov <- as.numeric((to_ci[, "lwr"] <= beta_true) & (beta_true <= to_ci[, "upr"]))
      cov_target <- .accum_cov(cov_target, to_ci[, "lwr"], to_ci[, "upr"], beta_true)
      to_cov_rate <- mean(to_cov)
      to_ci_width <- mean(to_ci[, "upr"] - to_ci[, "lwr"])
      
      # TransQR
      # # 
      for(i in 1:M){
        Xs<-Xs_list[[i]]
        ys<-ys_list[[i]]
        res <- quantile_match_step(Xs, ys, Xt, yt, tau0 = tau0, tau_grid = seq(0.01, 0.99, by = 0.01), standardize = TRUE)
        taustars[i]<- res$tau_hat
      }
      
      fit_tr <- atrans_qr_full_multi(
        Xt, yt, Xs_list, ys_list, tau0 = tau0, taustars = taustars,
        domain_weights = domain_weights,
        lambda = 0, standardize = TRUE, common_scalar = TRUE, ridge = 1e-6
      )
      beta_tr_orig <- fit_tr$beta / fit_tr$pooled$scale
      e_tr <- beta_tr_orig - beta_true
      l1_tr <- vec_l1(e_tr); l2_tr <- vec_l2(e_tr)
      
      if (trans_infer == "wald") {
        tr_inf <- atrans_qr_inference(fit_tr, Xt, yt, tau0, level = level, scale = "original")
        tr_tab <- tr_inf$coef_table
        z <- qnorm(1 - (1 - level)/2)
        tr_ci <- cbind(lwr = tr_tab$estimate - z * tr_tab$se,
                       upr = tr_tab$estimate + z * tr_tab$se)
      } else {
        p_sl <- ncol(Xt)
        L <- diag(1 + p_sl)
        rownames(L) <- c("(Intercept)", paste0("x", seq_len(p_sl)))
        boot <- atrans_qr_bootstrap(
          fit_tr, Xt, yt, tau0,
          B = B_boot, multipliers = "rademacher",
          scale = "original", contrasts = L, level = level
        )
        tr_ci <- boot$contrasts$ci
      }
      
      tr_ci_sl <- tr_ci[idx_slopes, , drop = FALSE]
      tr_cov <- as.numeric((tr_ci_sl[, "lwr"] <= beta_true) & (beta_true <= tr_ci_sl[, "upr"]))
      cov_trans <- .accum_cov(cov_trans, tr_ci_sl[, "lwr"], tr_ci_sl[, "upr"], beta_true)
      tr_cov_rate <- mean(tr_cov)
      tr_ci_width <- mean(tr_ci_sl[, "upr"] - tr_ci_sl[, "lwr"])
      
      results[[length(results) + 1]] <- data.frame(
        setting  = "Heteroscedastic",
        x_axis   = gamma_T,
        err=err,
        x_label  = "tau misalignment (mean |Δτ|)",
        method   = c("Target-only", "TransQR"),
        L1       = c(l1_to, l1_tr),
        L2       = c(l2_to, l2_tr),
        ci_width = c(to_ci_width, tr_ci_width),
        cov_rate = c(to_cov_rate, tr_cov_rate),
        # NEW: store slope-wise CI bounds and coverage per beta_j
        ci_lwr   = I(list(to_ci[, "lwr"],      tr_ci_sl[, "lwr"])),
        ci_upr   = I(list(to_ci[, "upr"],      tr_ci_sl[, "upr"])),
        cov_each = I(list(
          as.integer((to_ci[, "lwr"] <= beta_true) & (beta_true <= to_ci[, "upr"])),
          as.integer((tr_ci_sl[, "lwr"] <= beta_true) & (beta_true <= tr_ci_sl[, "upr"]))
        ))
      )
      
    }
  }
  out <- dplyr::bind_rows(results)
  attr(out, "per_coef_coverage") <- list(
    Heteroscedastic = list(
      target_only = cov_target,
      transferred = cov_trans,
      level = level,
      reps = reps
    )
  )
  out
}

# Final design: 500 replications per setting. The displayed table retains the earlier 100-replication results.
res_homog<-NULL
for(err in c("normal", "uniform", "laplace")){
res <- simulate_homogeneous_beta_shift(
  beta_shift_sd_grid = c(0, 0.05, 0.1, 0.15, 0.20),
  reps = 500,
  nT = 150, nS = 300, M = 3, p = 20, tau0 = 0.1,
  domain_weights = NULL,
  target_infer = "direct",
  trans_infer  = "wald",
  level = 0.95, B_boot = 500,
  err=err
)
res_homog<-rbind(res_homog, res)
}

err<-c("normal")
res_hetero<-NULL
for(gamma_T in c(0.8, 0.9, 1, 1.1, 1.2)){
res <- simulate_hetero_misalignment(
  misalign_z_grid = c(0),
  reps = 500,
  nT = 150, nS = 300, M = 3, p = 20, tau0 = 0.1,
  gamma_T =gamma_T , gamma_S = rep(0.5,3),
  domain_weights = NULL,
  target_infer = "direct",
  trans_infer  = "wald",
  level = 0.95, B_boot = 500,
  err=err
)
res_hetero<-rbind(res_hetero,res)
}



df_summary <-res_homog %>%
   group_by(x_axis, method, err) %>%
   summarise(mean_cov_rate = mean(cov_rate, na.rm = TRUE), mean_CI_width=mean(ci_width, na.rm = TRUE)) %>%
   ungroup()
 
 print(df_summary,n=30)
 panel_homogeneous <- df_summary
 

 df_summary <-res_hetero %>%
   group_by(x_axis, method, err) %>%
   summarise(mean_cov_rate = mean(cov_rate, na.rm = TRUE), mean_CI_width=mean(ci_width, na.rm = TRUE)) %>%
   ungroup()
 
 print(df_summary,n=30) 
 
# Table S.2 display assembly from the two original summaries (one row per condition).
panel_heteroscedastic <- df_summary
table_s2 <- dplyr::bind_rows(Homogeneous = panel_homogeneous,
                             Heteroscedastic = panel_heteroscedastic, .id = "setting") |>
  tidyr::pivot_wider(names_from = method, values_from = c(mean_cov_rate, mean_CI_width)) |>
  dplyr::arrange(factor(setting, c("Homogeneous", "Heteroscedastic")),
                 factor(err, c("laplace", "normal", "uniform")), x_axis) |>
  dplyr::select(setting, err, x_axis, `mean_cov_rate_Target-only`, mean_cov_rate_TransQR,
                `mean_CI_width_Target-only`, mean_CI_width_TransQR)
print(table_s2, n = Inf)
