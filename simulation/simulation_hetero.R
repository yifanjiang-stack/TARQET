setwd(getOption("tarqet.simulation_dir", "."))
source("helpers_all.R")
source("simulate_data_heter.R")
source("matching_quantile.R")
source("QRTL_fast.R")
source("inference_fast.R")

## Heteroscedastic simulation. The final grids vary target scale or source count.
# Compare four estimators over the specified grid. Intended result is a data frame with four
#   rows per replication per grid point, design and method columns, scalar error metrics, and
#   CI, SE and coverage list-columns. See README for archived driver limitations.
# misalign_z_grid: numeric vector of normal-score shifts, one per design point
# reps: positive integer number of replications per grid point (500 in the final study)
# nT: integer target sample size
# nS: integer observations per source
# M: positive integer number of sources
# p: positive integer number of predictors
# tau0: scalar target quantile in (0,1)
# beta_T: p numeric target slopes or NULL for the default branch
# gamma_T: scalar target heteroscedastic scale coefficient
# gamma_S: numeric vector of length M, one scale per source
# domain_weights: unused argument, NULL or numeric vector of length M+1
# seed: integer random seed
simulate_hetero_misalignment <- function(
    misalign_z_grid = c(0, 0.05, 0.1, 0.2, 0.3),
    reps  = 500,
    nT    = 120, nS = 300, M = 3, p = 20, tau0 = 0.9,
    beta_T = NULL,
    gamma_T = 0.8, gamma_S = c(0.8, 1.0, 0.6),
    domain_weights = rep(1, M + 1),
    seed  = 2
) {
  set.seed(seed)
  results <- list()
  
  beta_T_use <- if (is.null(beta_T)) classic_beta(p) else beta_T
  stopifnot(is.numeric(beta_T_use), length(beta_T_use) == p)
  
  err_S <- NULL  # as before
  
  for (zmis in misalign_z_grid) {
    for (r in 1:reps) {
      set.seed(seed + r)
      
      
      vary_idx_S <- rep(1L, M)   # all sites hetero on x1
      tau_star_match <- NULL
      
      H <- gen_hetero(
        nT = nT, nS = nS, M = M, p = p, tau0 = tau0,
        # hetero along x1 for everyone (classic)
        vary_idx_T = 1L,
        vary_idx_S = vary_idx_S,
        tau_star_match = tau_star_match,
        gamma_T = gamma_T, gamma_S = gamma_S,
        beta_base_T = beta_T_use,
        # errors
        err_T = err_family("normal", sd = 1),
        err_S = err_S,
        # matching / alignment
        force_exact_match = TRUE,
        misalign_z = zmis,
        seed = NULL
      )
      
      Xt <- H$target$X
      yt <- H$target$y
      Xs_list <- lapply(H$sources, `[[`, "X")
      ys_list <- lapply(H$sources, `[[`, "y")
      
      taustars_true <- H$alignment$tau_star_misaligned
      tau_base      <- H$alignment$tau_star_match
      tau_mis       <- mean(abs(taustars_true - tau_base))  # x-axis
      
      beta_true <- H$target$beta_true_at_tau0  # reference intercept and slopes at tau0
      
      ## Train/test split
      n   <- nrow(Xt)
      ntr <- floor(0.8 * n)
      set.seed(seed + r + 999)
      idx_tr <- sample.int(n, ntr)
      Xt_tr <- Xt[idx_tr, , drop = FALSE]; yt_tr <- yt[idx_tr]
      Xt_te <- Xt[-idx_tr, , drop = FALSE]; yt_te <- yt[-idx_tr]
      
      p_slopes <- length(beta_true)
      
      #### Target-only ####
      to <- fit_target_only(Xt_tr, yt_tr, tau0)
      e_to  <- c(to$alpha, to$beta) - beta_true
      l1_to <- vec_l1(e_to); l2_to <- vec_l2(e_to)
      cl_to <- check_loss_pinball(yt_te, Xt_te, to$alpha, to$beta, tau0)
      pl_to<-mean(abs(cbind(1, Xt_te)%*%e_to))
      ## Inference: target-only via rq (original scale)
      inf_to <- target_only_inference_rq(
        Xt_tr, yt_tr, tau0,
        level     = 0.95,
        se_method = "nid"
      )
      ci_target <- inf_to$ci
      colnames(ci_target) <- c("lower", "upper")
      
      #### Oracle-TransQR ####
      fit_oracle <- atrans_qr_multi_fast(
        Xt_tr, yt_tr,
        Xs_list, ys_list,
        tau0        = tau0,
        taustar_vec = taustars_true,
        lambda_delta = NULL,
        nfolds = 5,
        standardize = FALSE,
        max_iter = 2000,
        tol = 1e-6, verbose = FALSE
      )
      
      beta_hat_or <- fit_oracle$beta
      cen_oracle  <- fit_oracle$pooled$center
      sc_oracle    <- fit_oracle$pooled$scale
      
      e_or   <- beta_hat_or - beta_true
      l1_Otr <- vec_l1(e_or); l2_Otr <- vec_l2(e_or)
      
      cl_Otr <- check_loss_pinball(yt_te, Xt_te, beta_hat_or[1], beta_hat_or[-1], tau0)
      pl_Otr<-mean(abs(cbind(1, Xt_te)%*%e_or))
      
      # Inference: Oracle-TransQR
      inf_oracle <- atrans_inference_fast(
        Xt_tr, yt_tr, tau0,
        fit_multi = fit_oracle ,
        level = 0.95,
        standardize = FALSE,             
        center = cen_oracle,
        scale  = sc_oracle,
        bandwidth = NULL,        
        common_scalar = TRUE,   
        ridge = 1e-6,
        thresh_active = 0       
      )
      
      #### TransQR (matched) ####
      taustars_hat <- taustars_true
      for (i in 1:M) {
        Xs_i <- Xs_list[[i]]
        ys_i <- ys_list[[i]]
        res_match <- quantile_match_step(
          Xs_i, ys_i, Xt_tr, yt_tr,
          tau0 = tau0,
          tau_grid = seq(0.01, 0.99, by = 0.01),
          standardize = TRUE
        )
        taustars_hat[i] <- res_match$tau_hat
      }
      
      
      fit_match <- atrans_qr_multi_fast(
        Xt_tr, yt_tr,
        Xs_list, ys_list,
        tau0        = tau0,
        taustar_vec = taustars_hat,
        lambda_delta = NULL,
        nfolds = 5,
        standardize = FALSE,
        max_iter = 2000,
        tol = 1e-6, verbose = FALSE
      )
      
      beta_hat_tr  <- fit_match$beta
      cen_match       <- fit_match$pooled$center
      sc_match        <- fit_match$pooled$scale
      
      e_tr  <- beta_hat_tr - beta_true
      l1_tr <- vec_l1(e_tr); l2_tr <- vec_l2(e_tr)
      
      cl_tr        <- check_loss_pinball(yt_te, Xt_te, beta_hat_tr[1], beta_hat_tr[-1], tau0)
      pl_tr<-mean(abs(cbind(1, Xt_te)%*%e_tr))
      ### INFERENCE: TransQR via atrans_inference
      inf_trans <- atrans_inference_fast(
        Xt_tr, yt_tr, tau0,
        fit_multi =fit_match,
        level = 0.95,
        standardize = FALSE,             
        center = cen_match ,
        scale  = sc_match,
        bandwidth = NULL,        
        common_scalar = TRUE,   
        ridge = 1e-6,
        thresh_active = 0       
      )
      
      #### Unmatched-TransQR ####
      taustars_unmatched <- rep(tau0, M)
      
      
      fit_unmatch <- atrans_qr_multi_fast(
        Xt_tr, yt_tr,
        Xs_list, ys_list,
        tau0        = tau0,
        taustar_vec = taustars_unmatched,
        lambda_delta = NULL,
        nfolds = 5,
        standardize = FALSE,
        max_iter = 2000,
        tol = 1e-6, verbose = FALSE
      )
      
      beta_hat_un <- fit_unmatch$beta
      cen_unmatch     <- fit_unmatch$pooled$center
      sc_unmatch      <- fit_unmatch$pooled$scale
      
      e_un   <- beta_hat_un - beta_true
      l1_Utr <- vec_l1(e_un); l2_Utr <- vec_l2(e_un)
      
      cl_Utr       <- check_loss_pinball(yt_te, Xt_te,  beta_hat_un[1], beta_hat_un[-1], tau0)
      pl_Utr<-mean(abs(cbind(1, Xt_te)%*%e_un))
      ### INFERENCE: Unmatched-TransQR via atrans_inference
      inf_unmatch <- atrans_inference_fast(
        Xt_tr, yt_tr, tau0,
        fit_multi =fit_unmatch,
        level = 0.95,
        standardize = FALSE,             
        center = cen_unmatch,
        scale  = sc_unmatch,
        bandwidth = NULL,        
        common_scalar = TRUE,   
        ridge = 1e-6,
        thresh_active = 0       
      )
      
      
      
      # #### Coverage: slopes only ####
      
      #### Coverage: slopes only ####
      
      # Target-only (already original scale)
      CI_to_slopes <- get_slope_CI(ci_target, p_slopes)
      cov_to <- as.numeric(
        (beta_true >= CI_to_slopes[, "lower"]) &
          (beta_true <= CI_to_slopes[, "upper"])
      )
      
      # Oracle-TransQR (std scale inside inference; rescale if needed)
      CI_or_slopes_std <- get_slope_CI(inf_oracle$CI_coef, p_slopes)
      CI_or_slopes_orig <- CI_or_slopes_std
      CI_or_slopes_orig[, "lower"] <- CI_or_slopes_std[, "lower"] 
      CI_or_slopes_orig[, "upper"] <- CI_or_slopes_std[, "upper"] 
      
      cov_oracle <- as.numeric(
        (beta_true >= CI_or_slopes_orig[, "lower"]) &
          (beta_true <= CI_or_slopes_orig[, "upper"])
      )
      
      # TransQR (matched)
      CI_tr_slopes_std <- get_slope_CI(inf_trans$CI_coef, p_slopes)
      CI_tr_slopes_orig <- CI_tr_slopes_std
      CI_tr_slopes_orig[, "lower"] <- CI_tr_slopes_std[, "lower"] 
      CI_tr_slopes_orig[, "upper"] <- CI_tr_slopes_std[, "upper"] 
      
      cov_trans <- as.numeric(
        (beta_true >= CI_tr_slopes_orig[, "lower"]) &
          (beta_true <= CI_tr_slopes_orig[, "upper"])
      )
      
      # Unmatched-TransQR
      CI_un_slopes_std <- get_slope_CI(inf_unmatch$CI_coef, p_slopes)
      CI_un_slopes_orig <- CI_un_slopes_std
      CI_un_slopes_orig[, "lower"] <- CI_un_slopes_std[, "lower"] 
      CI_un_slopes_orig[, "upper"] <- CI_un_slopes_std[, "upper"]
      
      cov_unmatch <- as.numeric(
        (beta_true >= CI_un_slopes_orig[, "lower"]) &
          (beta_true <= CI_un_slopes_orig[, "upper"])
      )
      
      
      #### Collect results ####
      methods_vec <- c("Target-only", "Oracle-TransQR", "TransQR", "Unmatched-TransQR")
      L1_vec      <- c(l1_to, l1_Otr, l1_tr, l1_Utr)
      L2_vec      <- c(l2_to, l2_Otr, l2_tr, l2_Utr)
      CL_vec      <- c(cl_to, cl_Otr, cl_tr, cl_Utr)
      PL_vec      <- c(pl_to, pl_Otr, pl_tr, pl_Utr)
      
      CI_list <- list(
        ci_target,
        inf_oracle$CI_coef,
        inf_trans$CI_coef,
        inf_unmatch$CI_coef
      )
      
      SE_list <- list(
        inf_to$se,
        inf_oracle$se,
        inf_trans$se,
        inf_unmatch$se
      )
      
      cover_list <- list(
        cov_to,
        cov_oracle,
        cov_trans,
        cov_unmatch
      )
      
      results[[length(results) + 1]] <- data.frame(
        setting       = "Heteroscedastic",
        zmis          =zmis,
        x_axis        = gamma_T,   # target scale in the final grids
        tau0          = tau0,
        source_number = M,
        error_type    = "normal",
        method        = methods_vec,
        L1            = L1_vec,
        L2            = L2_vec,
        CheckTest     = CL_vec,
        Predicloss    = PL_vec,
        CI            = I(CI_list),
        SE            = I(SE_list),
        cover         = I(cover_list)
      )
    }
  }
  
  dplyr::bind_rows(results)
}


setwd(getOption("tarqet.results_dir", "../results"))
# Heteroscedastic: varying source count, then target scale
# 
res_hetero_M<-NULL
beta_T<-c(rep(1,4), rep(0, 16))
for(M in c(1:5)){
  cat("M=",M)
  res<- simulate_hetero_misalignment(
    misalign_z_grid = c(0),
    reps = 500,
    beta_T = beta_T,
    nT = 2000, nS = 6000, M = M, p = 20, tau0 = 0.1,
    gamma_T = 2, gamma_S = runif(M, 2.5, 3),seed = 12
  )
  res_hetero_M<-rbind(res_hetero_M, res)
}

saveRDS(res_hetero_M, file = "res_hetero_M.rds")

avg_hetero_M <- summarize_avg_errors(res_hetero_M)
# 
# 
# 
res_hetero_g<-NULL
for(gamma_T in c(1.2, 1.4, 1.6, 1.8, 2)){
  cat("gamma_T=", gamma_T)
  res<- simulate_hetero_misalignment(
    misalign_z_grid = c(0),
    reps = 500,
    beta_T = beta_T,
    nT = 2000, nS = 6000, M = 3, p = 20, tau0 = 0.1,
    gamma_T =gamma_T, gamma_S = c(2.5, 3, 3), seed = 11
  )
  res_hetero_g<-rbind(res_hetero_g,res)
}
# 
saveRDS(res_hetero_g, file = "res_hetero_g.rds")
avg_hetero_g <- summarize_avg_errors(res_hetero_g)
