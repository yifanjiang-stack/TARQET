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
  
  # 找 tele_flag 列
  tele_col <- if ("tele_flag" %in% colnames(X)) {
    "tele_flag"
  } else {
    grep("^tele_flag", colnames(X), value = TRUE)[1]
  }
  if (is.na(tele_col) || length(tele_col) == 0) {
    stop("找不到 tele_flag 在 design matrix 中")
  }
  
  #--------------------------
  # Mental binary
  #--------------------------
  mental_col <- rowSums(X[, intersect(ccsr_mental, colnames(X)), drop = FALSE])
  mental_col <- ifelse(mental_col > 0, 1, 0)  # binary
  X <- cbind(X, mental = mental_col)
  
  # 删除原来的 CCSR 列
  ccsr_cols <- grep("^CCSR", colnames(X), value = TRUE)
  X <- X[, setdiff(colnames(X), ccsr_cols), drop = FALSE]
  
  #--------------------------
  # 构造 tele_flag x mental 交互
  #--------------------------
  inter_mat <- X[, tele_col, drop = FALSE] * X[, "mental", drop = FALSE]
  colnames(inter_mat) <- "tele_flag_x_mental"
  X <- cbind(X, inter_mat)
  
  #--------------------------
  # 处理 CCI_cat，只保留 CCI_cat..3 vs 非
  #--------------------------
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


library(dplyr)
library(moments)
library(knitr)

############################################################
## Hill tail index: Pareto tail index alpha
############################################################

# Estimate a Hill tail index from the finite positive entries of numeric
# vector y. k is the number of upper order statistics or NULL for the
# square-root rule. Returns one numeric estimate or NA.
hill_index <- function(y, k = NULL) {
  y <- y[is.finite(y) & y > 0]
  y <- sort(y, decreasing = TRUE)
  n <- length(y)
  
  if (n < 2) return(NA_real_)
  
  if (is.null(k)) {
    k <- floor(sqrt(n))
  }
  
  k <- min(k, n - 1)
  
  gamma_hat <- mean(log(y[1:k]) - log(y[k + 1]))
  alpha_hat <- 1 / gamma_hat
  
  return(alpha_hat)
}

############################################################
## Outcome summary
############################################################

# Summarize a numeric vector y for the scalar label outcome_name. k is
# passed to hill_index. Returns one row of descriptive statistics.
summary_outcome <- function(y, outcome_name, k = NULL) {
  y <- y[is.finite(y)]
  
  data.frame(
    Outcome = outcome_name,
    N = length(y),
    Mean = mean(y),
    Median = median(y),
    SD = sd(y),
    IQR = IQR(y),
    Skewness = moments::skewness(y),
    `Excess Kurtosis` = moments::kurtosis(exp(y)-1)-3,
    `99th Percentile` = as.numeric(quantile(y, 0.99, na.rm = TRUE)),
    Max = max(y),
    `Hill Tail Index` = hill_index(y, k)
  )
}

############################################################
## Main table: original charge and log-transformed charge (Table 1)
############################################################

table_outcome <- bind_rows(
  summary_outcome(-yt, "Hospital 1 log(1 + charge)"),
  summary_outcome(-ys_hospital2, "Hospital 2 log(1 + charge)"),
  summary_outcome(-ys_hospital3, "Hospital 3 log(1 + charge)"),
  summary_outcome(-ys_hospital4, "Hospital 4 log(1 + charge)")
)

kable(table_outcome, digits = 3)

###################

###################


# Fit a quantile regression to numeric y (length n) and design X (n by p).
# tau is a probability, n_bins a positive group count and outcome_name a
# scalar label. Returns the fit, overall coverage and a data frame by bin.
diagnose_qr <- function(y, X, tau = 0.1, n_bins = 10, outcome_name = "Outcome") {
  
  dat <- data.frame(y = y, X)
  dat <- dat[complete.cases(dat), ]
  
  fit <- quantreg::rq(y ~ ., data = dat, tau = tau)
  qhat <- as.numeric(predict(fit, newdata = dat))
  
  diag_dat <- data.frame(
    y = dat$y,
    qhat = qhat,
    below = as.numeric(dat$y <= qhat)
  )
  
  overall <- mean(diag_dat$below)
  
  binned <- diag_dat %>%
    mutate(bin = ntile(qhat, n_bins)) %>%
    group_by(bin) %>%
    summarise(
      n = n(),
      mean_qhat = mean(qhat),
      empirical_prob = mean(below),
      .groups = "drop"
    ) %>%
    mutate(
      tau = tau,
      outcome = outcome_name,
      overall_calibration = overall
    )
  
  return(list(
    fit = fit,
    overall = overall,
    binned = binned
  ))
}


###########Table 2###########


diag_origina_hospital1 <- diagnose_qr(
  y = -exp(-yt)+1 ,
  X = Xt,
  tau = 0.1,
  n_bins = 5,
  outcome_name = "Original charge"
)

diag_log_hospital1 <- diagnose_qr(
  y = yt,
  X = Xt,
  tau = 0.1,
  n_bins = 5,
  outcome_name = "-log(1 + charge)"
)

plot_dat_hospital1 <- bind_rows(
  diag_origina_hospital1$binned,
  diag_log_hospital1$binned
)


diag_origina_hospital2 <- diagnose_qr(
  y = -exp(-ys_hospital2)+1 ,
  X = Xs_hospital2,
  tau = 0.1,
  n_bins = 5,
  outcome_name = "Original charge"
)

diag_log_hospital2 <- diagnose_qr(
  y = ys_hospital2,
  X = Xs_hospital2,
  tau = 0.1,
  n_bins = 5,
  outcome_name = "-log(1 + charge)"
)

plot_dat_hospital2 <- bind_rows(
  diag_origina_hospital2$binned,
  diag_log_hospital2$binned
)


diag_origina_hospital3 <- diagnose_qr(
  y = -exp(-ys_hospital3)+1 ,
  X = Xs_hospital3,
  tau = 0.1,
  n_bins = 5,
  outcome_name = "Original charge"
)

diag_log_hospital3 <- diagnose_qr(
  y = ys_hospital3,
  X = Xs_hospital3,
  tau = 0.1,
  n_bins = 5,
  outcome_name = "-log(1 + charge)"
)

plot_dat_hospital3 <- bind_rows(
  diag_origina_hospital3$binned,
  diag_log_hospital3$binned
)

diag_origina_hospital4 <- diagnose_qr(
  y = -exp(-ys_hospital4)+1 ,
  X = Xs_hospital4,
  tau = 0.1,
  n_bins = 5,
  outcome_name = "Original charge"
)

diag_log_hospital4 <- diagnose_qr(
  y = ys_hospital4,
  X = Xs_hospital4,
  tau = 0.1,
  n_bins = 5,
  outcome_name = "-log(1 + charge)"
)




plot_dat_hospital4 <- bind_rows(
  diag_origina_hospital4$binned,
  diag_log_hospital4$binned
)





# Reconstructed Table 2 aggregation from the unrounded five-bin clinical summaries.
figure2_bins <- bind_rows("Hospital 1" = plot_dat_hospital1, "Hospital 2" = plot_dat_hospital2,
                          "Hospital 3" = plot_dat_hospital3, "Hospital 4" = plot_dat_hospital4,
                          .id = "hospital")
table2 <- figure2_bins |>
  group_by(hospital, outcome) |>
  summarise(ACE = mean(abs(empirical_prob - tau)), .groups = "drop")
print(table2)
