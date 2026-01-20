library(tarqet)
source(system.file("scripts", "simulate_data_homo.R", package = "tarqet"))
simulate_homogeneous_ns <- function(
    beta_shift_sd_grid = c(0, 0.01, 0.02, 0.05, 0.10),
    reps = 100,
    nT = 120, nS = 300, M = 3, p = 20, tau0 = 0.9,
    beta_T = NULL,
    match_intercept = FALSE,    # tau_star = tau0
    domain_weights = NULL,      # equal per-domain
    err = c("normal", "uniform", "laplace"), 
    seed = 1
) {
  set.seed(seed)
  results <- list()
  
  beta_T_use <- if (is.null(beta_T)) classic_beta(p) else beta_T
  stopifnot(is.numeric(beta_T_use), length(beta_T_use) == p)
  err_S <- rep(list(err_family(err, sd = 1)), M)
  
  for (bs in beta_shift_sd_grid) {
    for (r in 1:reps) {
      set.seed(seed + r + 10000L * bs) 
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
      taustars_true <- H$oracle$tau_star
      beta_true <- H$target$beta  # constant across tau in location model
      
      ## Train/test split
      n  <- nrow(Xt)
      ntr <- floor(0.8 * n)
      set.seed(seed + r + 999)
      idx_tr <- sample.int(n, ntr)
      Xt_tr <- Xt[idx_tr, , drop = FALSE]; yt_tr <- yt[idx_tr]
      Xt_te <- Xt[-idx_tr, , drop = FALSE]; yt_te <- yt[-idx_tr]
      
      
      ## Target-only
      
      to <- fit_target_only(Xt_tr, yt_tr, tau0)
      e_to <- c(to$alpha, to$beta) - beta_true
      l1_to <- vec_l1(e_to); l2_to <- vec_l2(e_to)
      cl_to <- check_loss_pinball(yt_te, Xt_te, to$alpha, to$beta, tau0)
      
      ### INFERENCE: target-only via rq (original scale)
      inf_to <- target_only_inference_rq(Xt_tr, yt_tr, tau0,
                                         level = 0.95,
                                         se_method = "nid")
      
      
      ## Oracle-TransQR
      
      fit_oracle <- atrans_qr_multi_fast(
        Xt_tr, yt_tr,
        Xs_list, ys_list,
        tau0        = tau0,
        taustar_vec = taustars_true,
        lambda_delta = NULL,
        nfolds = 5,
        standardize = FALSE,
        max_iter = 10000,
        tol = 1e-6, verbose = FALSE
      )
      
      beta_hat_or <- fit_oracle$beta
      cen_oracle  <- fit_oracle$pooled$center
      sc_oracle    <- fit_oracle$pooled$scale
      
      e_or   <- beta_hat_or - beta_true
      l1_Otr <- vec_l1(e_or); l2_Otr <- vec_l2(e_or)
      
      cl_Otr <- check_loss_pinball(yt_te, Xt_te, beta_hat_or[1], beta_hat_or[-1], tau0)
      
      ### INFERENCE: Oracle-TransQR via atrans_inference (standardized)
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
      
      
      ## TransQR
      
      taustars_hat <- taustars_true
      for (i in 1:M) {
        Xs <- Xs_list[[i]]; ys <- ys_list[[i]]
        res_match <- quantile_match_step(
          Xs, ys, Xt_tr, yt_tr, tau0 = tau0,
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
        max_iter = 10000,
        tol = 1e-6, verbose = FALSE
      )
      
      beta_hat_tr  <- fit_match$beta
      cen_match       <- fit_match$pooled$center
      sc_match        <- fit_match$pooled$scale
      
      e_tr  <- beta_hat_tr - beta_true
      l1_tr <- vec_l1(e_tr); l2_tr <- vec_l2(e_tr)
      
      cl_tr        <- check_loss_pinball(yt_te, Xt_te, beta_hat_tr[1], beta_hat_tr[-1], tau0)
      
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
      
     
      ## Unmatch-TransQR
      
      taustars_unmatched <- rep(tau0, M)
      
      
      fit_unmatch <- atrans_qr_multi_fast(
        Xt_tr, yt_tr,
        Xs_list, ys_list,
        tau0        = tau0,
        taustar_vec = taustars_unmatched,
        lambda_delta = NULL,
        nfolds = 5,
        standardize = FALSE,
        max_iter = 10000,
        tol = 1e-6, verbose = FALSE
      )
      
      beta_hat_un <- fit_unmatch$beta
      cen_unmatch     <- fit_unmatch$pooled$center
      sc_unmatch      <- fit_unmatch$pooled$scale
      
      e_un   <- beta_hat_un - beta_true
      l1_Utr <- vec_l1(e_un); l2_Utr <- vec_l2(e_un)

      cl_Utr       <- check_loss_pinball(yt_te, Xt_te,  beta_hat_un[1], beta_hat_un[-1], tau0)
      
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
      

      
      ## coverage for target-only (already original scale)
      CI_to  <- inf_to$CI                        # (p+1) x 2
      CI_to_slopes <- CI_to[1:(p+1), , drop = FALSE]
      cov_to <- as.numeric(
        (beta_true >= CI_to_slopes[, "lower"]) &
          (beta_true <= CI_to_slopes[, "upper"])
      )
      
      ## Oracle-TransQR: rescale CI from standardized to original
      CI_or_std  <- inf_oracle$CI_coef           # (p+1) x 2, std scale
      
      CI_or_slopes_std  <- CI_or_std[1:(p+1), , drop = FALSE]
      CI_or_slopes_orig <- CI_or_slopes_std
      CI_or_slopes_orig[, "lower"] <- CI_or_slopes_std[, "lower"] 
      CI_or_slopes_orig[, "upper"] <- CI_or_slopes_std[, "upper"] 
      
      cov_oracle <- as.numeric(
        (beta_true >= CI_or_slopes_orig[, "lower"]) &
          (beta_true <= CI_or_slopes_orig[, "upper"])
      )
      
      ## TransQR (matched)
      CI_tr_std  <- inf_trans$CI_coef
      
      CI_tr_slopes_std  <- CI_tr_std[1:(p+1), , drop = FALSE]
      CI_tr_slopes_orig <- CI_tr_slopes_std
      CI_tr_slopes_orig[, "lower"] <- CI_tr_slopes_std[, "lower"] 
      CI_tr_slopes_orig[, "upper"] <- CI_tr_slopes_std[, "upper"] 
      
      cov_trans <- as.numeric(
        (beta_true >= CI_tr_slopes_orig[, "lower"]) &
          (beta_true <= CI_tr_slopes_orig[, "upper"])
      )
      
      ## Unmatched-TransQR
      CI_un_std  <- inf_unmatch$CI_coef
      
      CI_un_slopes_std  <- CI_un_std[1:(p+1), , drop = FALSE]
      CI_un_slopes_orig <- CI_un_slopes_std
      CI_un_slopes_orig[, "lower"] <- CI_un_slopes_std[, "lower"] 
      CI_un_slopes_orig[, "upper"] <- CI_un_slopes_std[, "upper"] 
      
      cov_unmatch <- as.numeric(
        (beta_true >= CI_un_slopes_orig[, "lower"]) &
          (beta_true <= CI_un_slopes_orig[, "upper"])
      )
      
      
      ## Collect results (estimation + inference)
      methods_vec <- c("Target-only", "Oracle-TransQR", "TransQR", "Unmatched-TransQR")
      L1_vec      <- c(l1_to, l1_Otr, l1_tr, l1_Utr)
      L2_vec      <- c(l2_to, l2_Otr, l2_tr, l2_Utr)
      CL_vec      <- c(cl_to, cl_Otr, cl_tr, cl_Utr)
      
      CI_list <- list(
        inf_to$CI,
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
        setting       = "Homogeneous",
        x_axis        = bs,
        tau0          = tau0,
        source_number = M,
        error_type    = err,
        method        = methods_vec,
        L1            = L1_vec,
        L2            = L2_vec,
        CheckTest     = CL_vec,
        CI            = I(CI_list),    # list-column of CI matrices
        SE            = I(SE_list),    # list-column of SE vectors
        cover         = I(cover_list)  # list-column of coverage vectors (0/1 per slope)
      )
      
    }
  }
  dplyr::bind_rows(results)
}


#####################simulation result ##################

#setwd("~/Dropbox/postdoc/Yifan/simulation code/code5/results")

## Homogeneous: varying err of source
res_homog<-NULL
for(err in c("normal", "uniform", "laplace")){
  res <- simulate_homogeneous_ns(
    beta_shift_sd_grid = c(0, 0.05, 0.10, 0.15, 0.2),
    reps =100,
    nT = 200, nS = 600, M = 3, p = 20, tau0 = 0.1,
    match_intercept = TRUE,   # tau* = tau0
    domain_weights = NULL,
    err = err
  )
  res_homog<-rbind(res_homog, res)
}

saveRDS(res_homog, file = "res_homog_sd_grid.rds")
avg_homog  <- summarize_avg_home_errors(res_homog)


## Homogeneous: varying number of source
res_homog_M<-NULL
for(err in c("normal", "uniform", "laplace")){
  for(M in c(1:5)){
    res <- simulate_homogeneous_ns(
      beta_shift_sd_grid = c(0.1),
      reps = 100,
      nT = 200, nS = 600, M = M, p = 20, tau0 = 0.1,
      match_intercept = TRUE,   # tau* = tau0
      domain_weights = NULL,
      err = err, seed = 1
    )
    res_homog_M<-rbind(res_homog_M, res)
  }
}
saveRDS(res_homog_M, file = "res_homog_M.rds")

avg_homog_M  <- summarize_avg_home_errors(res_homog_M)
