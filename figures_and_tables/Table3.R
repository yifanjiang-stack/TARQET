source("../simulation/matching_quantile.R")
source("../simulation/QRTL_fast.R")
source("../simulation/inference_fast.R")

args <- as.numeric(Sys.getenv("TARQET_TARGET_TAU", unset = "0.10"))
stopifnot(length(args) == 1L, is.finite(args), args > 0, args < 1)

#### real data analysis ###
# Load required packages
library(dplyr)
library(readr)
library(forcats)
library(rqPen)
#--------------------------
# Load data
#--------------------------

source("../scripts/read_review_cohort.R", local = TRUE)
cohort1 <- read_review_cohort(require_portal = TRUE)


##log transform
cohort <- cohort1 %>%
  filter(included_charges_30d > -1) %>%
  mutate(included_charges_30d = -log(included_charges_30d+1))


# Define covariates
covariates <- c("tele_flag","AGE_ENC",
                "Gender", "Race_Ethnicity", "Marital_Status_new",
                "Primary_Insurance_cat", "patient_portal_activated",
                "income_cat", "CCI_cat", "distance_cat", "CCSR")

cohort_all <- cohort %>%
  select(Hospital_Name, included_charges_30d, all_of(covariates)) %>%
  mutate(across(all_of(covariates), ~ if (is.character(.x)) as.factor(.x) else .x)) %>%
  mutate(across(all_of(covariates), ~ if (is.factor(.x)) fct_relevel(.x, names(sort(table(.x), decreasing = TRUE))[1]) else .x))

#--------------------------
# Step 2: Function to build design matrix with interaction term
#--------------------------

# Encode one hospital's encounter rows. df is an n-row data frame; covariates
# is a character vector of column names and ccsr_mental names mental-health
# indicator columns. Returns an n-by-p numeric design without an intercept,
# assuming complete covariate rows and common factor levels across sites.
build_design<- function(df, covariates,
                        ccsr_mental = c("CCSRMBD002", "CCSRMBD005", "CCSRMBD014")) {
  X_raw <- df %>% select(all_of(covariates))
  X <- model.matrix(~ ., data = X_raw)
  
  # drop intercept
  if ("(Intercept)" %in% colnames(X)) {
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  }
  colnames(X) <- make.names(colnames(X))
  
  # find tele_flag col
  tele_col <- if ("tele_flag" %in% colnames(X)) {
    "tele_flag"
  } else {
    grep("^tele_flag", colnames(X), value = TRUE)[1]
  }
  if (is.na(tele_col) || length(tele_col) == 0) {
    stop("can't find tele_flag in design matrix")
  }
  
  #--------------------------
  # Mental binary
  #--------------------------
  mental_col <- rowSums(X[, intersect(ccsr_mental, colnames(X)), drop = FALSE])
  mental_col <- ifelse(mental_col > 0, 1, 0)  # binary
  X <- cbind(X, mental = mental_col)
  
  # Delete CCSR col
  ccsr_cols <- grep("^CCSR", colnames(X), value = TRUE)
  X <- X[, setdiff(colnames(X), ccsr_cols), drop = FALSE]
  
  
  inter_mat <- X[, tele_col, drop = FALSE] * X[, "mental", drop = FALSE]
  colnames(inter_mat) <- "tele_flag_x_mental"
  X <- cbind(X, inter_mat)
  
  
  drop_cci <- grep("CCI_cat1.2", colnames(X), value = TRUE)
  X <- X[, setdiff(colnames(X), drop_cci), drop = FALSE]
  
  return(X)
}






#--------------------------
# Target dataset: Hospital 1
#--------------------------
target_data <- cohort_all %>% filter(Hospital_Name == "Hospital 1")
Xt <- build_design(target_data, covariates)
yt <- target_data$included_charges_30d

#--------------------------
# Source dataset: Hospital 2
#--------------------------
source_data <- cohort_all %>% filter(Hospital_Name == "Hospital 2")
Xs_hospital2 <- build_design(source_data, covariates)
ys_hospital2 <- source_data$included_charges_30d


#--------------------------
# Source dataset: Hospital 3
#--------------------------
source_data <- cohort_all %>% filter(Hospital_Name == "Hospital 3")
Xs_hospital3 <- build_design(source_data, covariates)
ys_hospital3 <- source_data$included_charges_30d


#--------------------------
# Source dataset: Hospital 4
#--------------------------
source_data <- cohort_all %>% filter(Hospital_Name == "Hospital 4")
Xs_hospital4 <- build_design(source_data, covariates)
ys_hospital4 <- source_data$included_charges_30d
Xs_list <- list(Xs_hospital2,  Xs_hospital3, Xs_hospital4)
ys_list <- list(ys_hospital2,  ys_hospital3, ys_hospital4)
### Transfer quantile matching ###

#--- run the matching function and TL function ###
tau0 <- args[1]
cat("\n tau0:\n", tau0)
res_hospital2 <- quantile_match_step(Xs_hospital2, ys_hospital2, Xt, yt,
                              tau0 = tau0, tau_grid = seq(0.01, 0.5, by = 0.01),
                              standardize = FALSE)

tau_hospital2 <- res_hospital2$tau_hat

#--- run the matching function and TL function ###
res_hospital3 <- quantile_match_step(Xs_hospital3, ys_hospital3, Xt, yt,
                              tau0 = tau0, tau_grid = seq(0.01, 0.5, by = 0.01),
                              standardize = FALSE)

tau_hospital3 <- res_hospital3$tau_hat #0.06

#--- run the matching function and TL function ###
res_hospital4 <- quantile_match_step(Xs_hospital4, ys_hospital4, Xt, yt,
                               tau0 = tau0, tau_grid = seq(0.01, 0.5, by = 0.01),
                               standardize = FALSE)

tau_hospital4 <- res_hospital4$tau_hat
## Target-only QR on original scale (baseline)

dat_hospital1 <- data.frame(yt = yt, Xt)

fit_TO <- quantreg::rq(yt ~ ., data = dat_hospital1, tau = tau0)

coef_TO <- coef(fit_TO)
summ_TO <- summary(fit_TO)$coefficients



### QR-TL 
taustars <- c(tau_hospital2,  tau_hospital3, tau_hospital4)
cat("\n taustars:\n", taustars)

set.seed(1)

fitM <- atrans_qr_multi_fast(
  Xt, yt,
  Xs_list, ys_list,
  tau0        = tau0,
  taustar_vec = taustars,
  lambda_delta = NULL,
  nfolds = 5,
  standardize = FALSE,
  max_iter = 10000,
  tol = 1e-6, verbose = FALSE
)



cen_match       <- fitM$pooled$center
sc_match        <- fitM$pooled$scale


infM <- atrans_inference_fast(
  Xt, yt, tau0,
  fit_multi = fitM,
  level = 0.95,
  standardize = FALSE,             
  center = cen_match,
  scale  = sc_match,
  bandwidth = 0.01,        
  common_scalar = TRUE,
  ridge = 1e-6,
  thresh_active = 0       
)



coef_TL <- fitM$beta

names(coef_TL)<-c("(Intercept)", colnames(Xt))
## Map TL SEs to original scale

beta_hat_std <- infM$beta_hat
names(beta_hat_std)<-names(coef_TL)
se_TL_orig     <- infM$se

names(se_TL_orig) <- names(coef_TL)


### unmatched QR-TL 
taustars <- rep(tau0, 3)
cat("\n taustars:\n", taustars)

set.seed(1)

fitM_unmatch <- atrans_qr_multi_fast(
  Xt, yt,
  Xs_list, ys_list,
  tau0        = tau0,
  taustar_vec = taustars,
  lambda_delta = NULL,
  nfolds = 5,
  standardize = FALSE,
  max_iter = 10000,
  tol = 1e-6, verbose = FALSE
)



cen_match       <- fitM_unmatch$pooled$center
sc_match        <- fitM_unmatch$pooled$scale


infM_unmatch <- atrans_inference_fast(
  Xt, yt, tau0,
  fit_multi = fitM_unmatch,
  level = 0.95,
  standardize = FALSE,             
  center = cen_match,
  scale  = sc_match,
  bandwidth = NULL,        
  common_scalar = TRUE,
  ridge = 1e-6,
  thresh_active = 0       
)



coef_TL_unmatch <- fitM_unmatch$beta

names(coef_TL_unmatch)<-c("(Intercept)", colnames(Xt))
## Map TL SEs to original scale

beta_hat_std_unmatch <- infM_unmatch$beta_hat
names(beta_hat_std_unmatch)<-names(coef_TL_unmatch)
se_TL_orig_unmatch     <- infM_unmatch$se

names(se_TL_orig_unmatch) <- names(coef_TL_unmatch)




# helper to align coefficient vectors to a common name set
# Align a named numeric vector coef_vec using character names nm. Returns
# a named numeric vector initialized with NA; new names extend it.
align_vec <- function(coef_vec, nm) {
  out <- rep(NA_real_, length(nm))
  names(out) <- nm
  out[names(coef_vec)] <- coef_vec
  out
}

## Intercept + all coefficients

all_names <- union(names(coef_TO), names(coef_TL))

## Estimates and SEs, intercept first

# Target-only SEs (from summary(rq))
TO_se_vec <- summ_TO[, "Std. Error"]
names(TO_se_vec) <- rownames(summ_TO)

all_slope_names <- all_names

comp_slopes <- cbind(
  Target_only_Est = align_vec(coef_TO,    all_slope_names),
  Target_only_SE  = align_vec(TO_se_vec,  all_slope_names),
  inf_Est_unmatch         = align_vec(beta_hat_std_unmatch ,    all_slope_names),
  TL_SE_unmatch          = align_vec(se_TL_orig_unmatch , all_slope_names),
  inf_Est         = align_vec(beta_hat_std,    all_slope_names),
  TL_SE           = align_vec(se_TL_orig, all_slope_names)
)

cat("\n===== Slopes & SE: Target-only vs TL (same scale) =====\n")
print(comp_slopes)
# Reconstructed Table 3 display cells, using the thresholds in its caption.
# estimate, se and p_value are aligned numeric length-k coefficient, standard error
# and two-sided p-value vectors. Return k formatted estimate (SE) strings.
format_effect <- function(estimate, se, p_value) {
  stars <- ifelse(p_value < 0.001, "***", ifelse(p_value < 0.01, "**", ifelse(p_value < 0.05, "*", "")))
  sprintf("%.4f%s (%.4f)", estimate, stars, se)
}
table3 <- data.frame(term = all_names,
  target = format_effect(comp_slopes[, 1], comp_slopes[, 2], summ_TO[all_names, 4]),
  unmatched = format_effect(comp_slopes[, 3], comp_slopes[, 4], infM_unmatch$p[match(all_names, names(coef_TL_unmatch))]),
  matched = format_effect(comp_slopes[, 5], comp_slopes[, 6], infM$p[match(all_names, names(coef_TL))]))
print(table3, row.names = FALSE)

# Section 4.4. Wald interval for the telemedicine effect in mental-health encounters
# and fitted charges for the two published age-40 reference profiles.
tele <- grep("^tele_flag", colnames(Xt), value = TRUE)
tele <- setdiff(tele, "tele_flag_x_mental")
stopifnot(length(tele) == 1L, all(c("mental", "AGE_ENC", "tele_flag_x_mental") %in% all_names))
v <- setNames(numeric(length(coef_TL)), names(coef_TL))
v[c(tele, "tele_flag_x_mental")] <- 1
net <- sum(v * beta_hat_std)
net_se <- sqrt(drop(t(v) %*% infM$V_hat %*% v))
print(c(effect = net, lower = net - qnorm(0.975) * net_se, upper = net + qnorm(0.975) * net_se))
reference <- setNames(numeric(length(v)), names(v))
reference[c("(Intercept)", "AGE_ENC", "mental")] <- c(1, 40, 1)
print(expm1(-c(in_person = sum(reference * beta_hat_std),
               telemedicine = sum((reference + v) * beta_hat_std))))


## Check fitted quantiles & back-transform

# fitted linear predictor on transformed scale
eta_TO <- as.numeric( as.matrix(cbind(1,Xt)) %*% coef_TO )
eta_TL <- as.numeric( as.matrix(cbind(1,Xt)) %*% coef_TL)

# back-transform to charges: y = -log(charge+1)  =>  charge = exp(-y) - 1
charge_hat_TO <- exp(-eta_TO) - 1
charge_hat_TL <- exp(-eta_TL) - 1

cat("\n===== Summary of back-transformed charges =====\n")
print(summary(data.frame(
  Target_only = charge_hat_TO,
  TL          = charge_hat_TL
)))


######## check loss #######


## ---- Quantile check loss function ----
# y_true and y_pred contain paired numeric responses and predictions for the n held-out rows.
# tau is one probability in (0,1). Return their scalar mean quantile check loss.
quantile_check_loss <- function(y_true, y_pred, tau) {
  # ρ_tau(u) = u * (tau - I(u < 0))
  u <- y_true - y_pred
  loss <- mean(u * (tau - (u < 0)))
  return(loss)
}

## ---- Random splitting and evaluation ----
set.seed(12)  # for reproducibility
n_splits <- 100
results <- data.frame(
  TargetOnly     = numeric(n_splits),
  Native_pooling = numeric(n_splits),
  Target         = numeric(n_splits),
  Target_unalign = numeric(n_splits),
  hospital2_out        = numeric(n_splits),
  hospital3_out        = numeric(n_splits),
  hospital4_out       = numeric(n_splits),
  hospital2_only       = numeric(n_splits),
  hospital3_only       = numeric(n_splits),
  hospital4_only      = numeric(n_splits)
)

n <- nrow(Xt)
prob<-0.8
cat("\n prob: \n", prob)

Xs_all <- do.call(rbind, Xs_list)
ys_all <- unlist(ys_list)

for (i in 1:n_splits) {
  
  set.seed(123+i)
  idx_train <- sample(1:n, size = floor(prob * n))
  idx_test  <- setdiff(1:n, idx_train)
  
  Xt_train <- Xt[idx_train, , drop = FALSE]
  yt_train <- yt[idx_train]
  Xt_test  <- Xt[idx_test, , drop = FALSE]
  yt_test  <- yt[idx_test]
  
  
  
  ## ---- Target-only quantile regression ----
  dat_train <- data.frame(yt = yt_train, Xt_train)
  fit_TO <- quantreg::rq(yt ~ ., data = dat_train, tau = tau0)
  
  coef_TO <-as.numeric( coef(fit_TO))
  yhat_TO <- as.matrix(cbind(1, Xt_test)) %*% coef_TO
  checkloss_TO <- quantile_check_loss(yt_test, yhat_TO, tau0)
  
  #### native pooling####
  X_all<-rbind(Xt_train, Xs_all)
  y_all<-c(yt_train, ys_all)
  dat_all <- data.frame(yall = y_all, X_all)
  fit_TO <- quantreg::rq(yall ~ ., data = dat_all, tau = tau0)
  coef_TO <-as.numeric( coef(fit_TO))
  yhat_TO <- as.matrix(cbind(1, Xt_test)) %*% coef_TO
  checkloss_TO_native <- quantile_check_loss(yt_test, yhat_TO, tau0)
  
  
  
  set.seed(2+i)
  ## ---- Transfer learning quantile regression ----
  fitM <- atrans_qr_multi_fast(
    Xt_train, yt_train,
    Xs_list, ys_list,
    tau0        = tau0,
    taustar_vec = taustars,
    lambda_delta = rep(0.001,2),
    nfolds = 5,
    standardize = FALSE,
    max_iter = 2000,
    tol = 1e-6, verbose = FALSE
  )
  
  coef_TL <- fitM$beta
  yhat_TL <- as.matrix(cbind(1, Xt_test)) %*% coef_TL
  checkloss_TL <- quantile_check_loss(yt_test, yhat_TL, tau0)
  
  
  ######## TL - unalignment #######
  
  fitM <- atrans_qr_multi_fast(
    Xt_train, yt_train,
    Xs_list, ys_list,
    tau0        = tau0,
    taustar_vec = rep(tau0, 3),
    lambda_delta = rep(0.045,2),
    nfolds = 5,
    standardize = FALSE,
    max_iter = 2000,
    tol = 1e-6, verbose = FALSE
  )
  
  coef_TL <- fitM$beta
  yhat_TL <- as.matrix(cbind(1, Xt_test)) %*% coef_TL
  checkloss_TL_unalign <- quantile_check_loss(yt_test, yhat_TL, tau0)
  
  
  
  ## ---- Transfer learning quantile regression leave Hospital 2 out ----
  fitM <- atrans_qr_multi_fast(
    Xt_train, yt_train,
    Xs_list[-1], ys_list[-1],
    tau0        = tau0,
    taustar_vec = taustars[-1],
    lambda_delta = rep(0.005,2),
    nfolds = 5,
    standardize = FALSE,
    max_iter = 2000,
    tol = 1e-6, verbose = FALSE
  )
  
  coef_TL <- fitM$beta
  yhat_TL <- as.matrix(cbind(1, Xt_test)) %*% coef_TL
  checkloss_TL_hospital2_out <- quantile_check_loss(yt_test, yhat_TL, tau0)
  
  
  ## ---- Transfer learning quantile regression leave Hospital 3 out ----
  fitM <- atrans_qr_multi_fast(
    Xt_train, yt_train,
    Xs_list[-2], ys_list[-2],
    tau0        = tau0,
    taustar_vec = taustars[-2],
    lambda_delta = rep(0.01,2),
    nfolds = 5,
    standardize = FALSE,
    max_iter = 2000,
    tol = 1e-6, verbose = FALSE
  )
  
  coef_TL <- fitM$beta
  yhat_TL <- as.matrix(cbind(1, Xt_test)) %*% coef_TL
  checkloss_TL_hospital3_out <- quantile_check_loss(yt_test, yhat_TL, tau0)
  
  
  ## ---- Transfer learning quantile regression leave Hospital 4 out ----
  fitM <- atrans_qr_multi_fast(
    Xt_train, yt_train,
    Xs_list[-3], ys_list[-3],
    tau0        = tau0,
    taustar_vec = taustars[-3],
    lambda_delta = rep(0.01,2),
    nfolds = 5,
    standardize = FALSE,
    max_iter = 2000,
    tol = 1e-6, verbose = FALSE
  )
  
  coef_TL <- fitM$beta
  yhat_TL <- as.matrix(cbind(1, Xt_test)) %*% coef_TL
  checkloss_TL_hospital4_out <- quantile_check_loss(yt_test, yhat_TL, tau0)
  
  
  ## ---- Transfer learning quantile regression leave Hospital 2 out ----
  fitM <- atrans_qr_multi_fast(
    Xt_train, yt_train,
    Xs_list[1], ys_list[1],
    tau0        = tau0,
    taustar_vec = taustars[1],
    lambda_delta = rep(0.03,2),
    nfolds = 5,
    standardize = FALSE,
    max_iter = 2000,
    tol = 1e-6, verbose = FALSE
  )
  
  coef_TL <- fitM$beta
  yhat_TL <- as.matrix(cbind(1, Xt_test)) %*% coef_TL
  checkloss_TL_hospital2 <- quantile_check_loss(yt_test, yhat_TL, tau0)
  
  
  ## ---- Transfer learning quantile regression leave Hospital 3 out ----
  fitM <- atrans_qr_multi_fast(
    Xt_train, yt_train,
    Xs_list[2], ys_list[2],
    tau0        = tau0,
    taustar_vec = taustars[2],
    lambda_delta = rep(0.05,2),
    nfolds = 5,
    standardize = FALSE,
    max_iter = 2000,
    tol = 1e-6, verbose = FALSE
  )
  
  coef_TL <- fitM$beta
  yhat_TL <- as.matrix(cbind(1, Xt_test)) %*% coef_TL
  checkloss_TL_hospital3 <- quantile_check_loss(yt_test, yhat_TL, tau0)
  
  
  ## ---- Transfer learning quantile regression leave Hospital 4 out ----
  fitM <- atrans_qr_multi_fast(
    Xt_train, yt_train,
    Xs_list[3], ys_list[3],
    tau0        = tau0,
    taustar_vec = taustars[3],
    lambda_delta = c(0.05,0.2),
    nfolds = 5,
    standardize = FALSE,
    max_iter = 2000,
    tol = 1e-6, verbose = FALSE
  )
  
  coef_TL <- fitM$beta
  yhat_TL <- as.matrix(cbind(1, Xt_test)) %*% coef_TL
  checkloss_TL_hospital4 <- quantile_check_loss(yt_test, yhat_TL, tau0)
  
  results[i, ] <- c(
    checkloss_TO,
    checkloss_TO_native,
    checkloss_TL,
    checkloss_TL_unalign,
    checkloss_TL_hospital2_out,
    checkloss_TL_hospital3_out,
    checkloss_TL_hospital4_out,
    checkloss_TL_hospital2,
    checkloss_TL_hospital3,
    checkloss_TL_hospital4
  )
}


# Preserve the supplied inputs for Figure 4. Write new clinical losses separately.
dir.create("clinical_output", showWarnings = FALSE)
saveRDS(results, file.path("clinical_output", sprintf("checkloss_results%d.rds", round(tau0 * 100))))
print(summary(results))
