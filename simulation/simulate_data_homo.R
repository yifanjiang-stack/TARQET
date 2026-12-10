## Simulate hospital charges
# Simulate responses with continuous and binary predictors. Returns n by (p_cont+1) X, length-n
#   y and an n-row data frame.
# n: positive integer number of observations or draws
# p_cont: positive integer number of continuous predictors, preceding one binary predictor
# yes_prob: scalar probability of the binary predictor equaling one
# dgp: one response model name: lognormal or ald
# seed: integer random seed or NULL for the default branch
# beta: length-(p_cont+1) numeric slopes, binary predictor last
# alpha: scalar intercept
# sigma: positive scalar noise scale
# tau: scalar quantile in (0,1)
simulate_hospital_data <- function(n,
                                   p_cont = 5,
                                   yes_prob = 0.6, # P(Yes) for the binary covariate
                                   dgp = c("lognormal", "ald"),
                                   seed = NULL,
                                   beta, # length = p_cont + 1, last is for Yes/No
                                   alpha = 8.5, 
                                   sigma = 0.6, 
                                   tau = 0.9) {
  dgp <- match.arg(dgp)
  if (!is.null(seed)) set.seed(seed)
  
  # covariates
  Xc <- matrix(rnorm(n * p_cont), n, p_cont)          # continuous
  yes <- rbinom(n, 1, yes_prob)                       # 0/1
  X <- cbind(Xc, yes)                                 # last column is binary
  colnames(X) <- c(paste0("x", 1:p_cont), "YesNo")
  
  # outcomes (positive)
  if (dgp == "lognormal") {
    # log-charge model: log Y = alpha + X beta + sigma * Z, Z ~ N(0,1)
    eta <- as.numeric(alpha + X %*% beta)
    y <- exp(eta + sigma * rnorm(n)) # strictly positive
  } else {
    U1 <- rexp(n, rate = tau)
    U2 <- rexp(n, rate = 1 - tau)
    eps <- sigma * (U1 - U2)
    y_raw <- as.numeric(alpha + X %*% beta + eps)
    buffer <- max(1, 0.05 * sd(y_raw))
    y <- y_raw - min(y_raw) + buffer
  }
  
  df <- data.frame(y = y, Xc)
  df$YesNo <- factor(ifelse(yes == 1, "Yes", "No"), levels = c("No", "Yes"))
  
  list(y = y, X = X, df = df)
}

# A simulated data with τ-dependent slopes across sites
# Generate a site with covariate-dependent noise. Returns n by (p_cont+1) X and length-n y.
# n: positive integer number of observations or draws
# p_cont: positive integer number of continuous predictors, preceding one binary predictor
# yes_prob: scalar probability of the binary predictor equaling one
# alpha: scalar intercept
# beta: length-(p_cont+1) numeric slopes, binary predictor last
# s0: scalar baseline noise scale
# s1: scalar contribution of the first continuous predictor to the noise scale
# s_yes: scalar contribution of the binary predictor to the noise scale
# seed: integer random seed or NULL for the default branch
simulate_crossing_hosp <- function(n, p_cont = 3, yes_prob = 0.6,
                                   alpha = 5000,
                                   beta,
                                   s0 = 600,
                                   s1 = 800,
                                   s_yes = 500,
                                   seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  Xc  <- matrix(rnorm(n * p_cont), n, p_cont)
  yes <- rbinom(n, 1, yes_prob)
  X   <- cbind(Xc, yes)
  colnames(X) <- c(paste0("x", 1:p_cont), "YesNo")
  
  # heteroskedastic additive noise with Normal quantile driver
  z <- qnorm(runif(n))
  scale_vec <- pmax(50, s0 + s1 * Xc[,1] + s_yes * yes)  # keep positive
  y <- as.numeric(alpha + X %*% beta + scale_vec * z)
  
  # ensure positive (just in case heavy left tail)
  if (min(y) <= 0) y <- y - min(y) + 50
  list(X = X, y = y)
}

# Simulated data with known beta_tau

# Simulate a normal location-scale response. Returns X (n by p_cont+1), y (n), generating alpha,
#   b, s0 and gamma, and true_beta(tau) / true_alpha(tau) closures.
# n: positive integer number of observations or draws
# p_cont: positive integer number of continuous predictors, preceding one binary predictor
# yes_prob: scalar probability of the binary predictor equaling one
# alpha: scalar intercept
# b: numeric baseline slopes, length p_cont+1; binary predictor last
# s0: scalar baseline noise scale
# gamma: p_cont+1 numeric scale coefficients; s0 + X %*% gamma must be positive for every row
# seed: integer random seed or NULL for the default branch
simulate_known_qr <- function(n, p_cont = 4, yes_prob = 0.6,
                              alpha = 5000,
                              b,
                              s0 = 2.0,
                              gamma,
                              seed = NULL) {
  stopifnot(length(b) == p_cont + 1, length(gamma) == p_cont + 1)
  if (!is.null(seed)) set.seed(seed)
  
  Xc  <- matrix(runif(n * p_cont, -1, 1), n, p_cont)
  yes <- rbinom(n, 1, yes_prob)
  X   <- cbind(Xc, yes)
  colnames(X) <- c(paste0("x", 1:p_cont), "YesNo")
  
  scale_vec <- as.numeric(s0 + X %*% gamma)
  if (any(scale_vec <= 0)) stop("Scale turned nonpositive; increase s0 or shrink gamma.")
  
  z <- rnorm(n)                               # Normal driver
  y <- as.numeric(alpha + X %*% b + scale_vec * z)
  
  list(X = X, y = y,
       alpha = alpha, b = b, s0 = s0, gamma = gamma,
       # Evaluate the true slopes at a fixed probability. Returns p_cont+1 coefficients.
       # tau: scalar quantile in (0,1)
       true_beta = function(tau) { b + qnorm(tau) * gamma },
       # Evaluate the true intercept at a fixed probability. Returns one number.
       # tau: scalar quantile in (0,1)
       true_alpha = function(tau) { alpha + qnorm(tau) * s0 })
}


## Simulate homogeneous and Heteroscedastic data

# covariance + X
# Construct AR(1) covariance. Returns a p by p numeric matrix.
# p: positive integer number of predictors
# rho: scalar AR(1) correlation with absolute value below 1
ar1_sigma <- function(p, rho = 0.35) toeplitz(rho^(0:(p-1)))

# Sample correlated Gaussian predictors. Returns n by p design (length p when n=1).
# n: positive integer observations; use at least 2 where a matrix is required downstream
# p: positive integer number of predictors
# rho: scalar AR(1) correlation with absolute value below 1
draw_X <- function(n, p, rho = 0.35) {
  MASS::mvrnorm(n, mu = rep(0, p), Sigma = ar1_sigma(p, rho))
}

# error samplers & CDF/quantiles

# Normal(0, sd^2)
# Sample errors from the selected family. Returns n numeric draws.
# n: positive integer number of observations or draws
# sd: positive scalar error standard deviation
r_err_norm <- function(n, sd = 1) rnorm(n, sd = sd)
# Evaluate the implemented error quantile mapping. Returns one numeric value per probability.
# tau: numeric vector of probabilities in (0,1), one per evaluation
# sd: positive scalar error standard deviation
q_err_norm <- function(tau, sd = 1) qnorm(tau) * sd
# Evaluate the implemented cumulative probability mapping. Returns length(x) numeric
#   probabilities.
# x: numeric evaluation vector, length n
# sd: positive scalar error standard deviation
F_err_norm <- function(x, sd = 1)  pnorm(x / sd)

# Laplace(0, b) sub-exponential, not sub-Gaussian (use only if desired)
# Sample errors from the selected family. Returns n numeric draws.
# n: positive integer number of observations or draws
# b: positive scalar Laplace scale
r_err_lap <- function(n, b = 1) { u <- runif(n) - 0.5; -b * sign(u) * log1p(-2*abs(u)) }
# Evaluate the implemented error quantile mapping. Returns one numeric value per probability.
# tau: numeric vector of probabilities in (0,1), one per evaluation
# b: positive scalar Laplace scale
q_err_lap <- function(tau, b = 1) { b * sign(tau - 0.5) * log(1 - 2*abs(tau - 0.5)) }
# Evaluate the implemented cumulative probability mapping. Returns length(x) numeric
#   probabilities.
# x: numeric evaluation vector, length n
# b: positive scalar Laplace scale
F_err_lap <- function(x, b = 1) { ifelse(x < 0, 0.5 * exp(x/b), 1 - 0.5 * exp(-x/b)) }

# Uniform sub-Gaussian: scaled to Var = sd^2
# Sample errors from the selected family. Returns n numeric draws.
# n: positive integer number of observations or draws
# sd: positive scalar error standard deviation
r_err_unif <- function(n, sd = 1) runif(n, min = -sqrt(3)*sd, max = sqrt(3)*sd)
# Rademacher sub-Gaussian: ±sd with prob 1/2
# Sample errors from the selected family. Returns n numeric draws.
# n: positive integer number of observations or draws
# sd: positive scalar error standard deviation
r_err_radem <- function(n, sd = 1) sd * sample(c(-1, 1), n, TRUE)

# Registry: each error "kind" supplies r, q, F (for mapping τ*)
# Build a distribution interface. Returns a named list of sampler r, quantile mapping q and CDF
#   mapping F.
# kind: one family name: normal, uniform, rademacher, or laplace
# ...: named numeric scalar settings passed to the family, e.g. sd or b
err_family <- function(kind, ...) {
  kind <- match.arg(kind,
                    c("normal", "uniform", "rademacher", "laplace"),
                    several.ok = FALSE
  )
  switch(kind,
         normal = list(
           # Sample errors from the selected family. Returns n numeric draws.
           # n: positive integer number of observations or draws
           # sd: scalar scale formal; the function uses the scale captured from err_family(...)
           r = function(n, sd = 1) r_err_norm(n, sd = list(...)$sd %||% 1),
           # Evaluate the implemented error quantile mapping. Returns one numeric value per
           #   probability.
           # tau: numeric vector of probabilities in (0,1), one per evaluation
           # sd: scalar scale formal; the function uses the scale captured from err_family(...)
           q = function(tau, sd = 1) q_err_norm(tau, sd = list(...)$sd %||% 1),
           # Evaluate the implemented cumulative probability mapping. Returns length(x) numeric
           #   probabilities.
           # x: numeric evaluation vector, length n
           # sd: scalar scale formal; the function uses the scale captured from err_family(...)
           F = function(x, sd = 1)  F_err_norm(x, sd = list(...)$sd %||% 1)
         ),
         uniform = list( # sub-Gaussian
           # Sample errors from the selected family. Returns n numeric draws.
           # n: positive integer number of observations or draws
           # sd: scalar scale formal; the function uses the scale captured from err_family(...)
           r = function(n, sd = 1) r_err_unif(n, sd = list(...)$sd %||% 1),
           # For mapping τ*, use Normal(0,sd^2) *as proxy* for q/F if you want exact mapping, stick to normal.
           # Evaluate the implemented error quantile mapping. Returns one numeric value per
           #   probability.
           # tau: numeric vector of probabilities in (0,1), one per evaluation
           # sd: scalar scale formal; the function uses the scale captured from err_family(...)
           q = function(tau, sd = 1) qnorm(tau) * (list(...)$sd %||% 1),
           # Evaluate the implemented cumulative probability mapping. Returns length(x) numeric
           #   probabilities.
           # x: numeric evaluation vector, length n
           # sd: scalar scale formal; the function uses the scale captured from err_family(...)
           F = function(x, sd = 1)  pnorm(x / (list(...)$sd %||% 1))
         ),
         rademacher = list( # sub-Gaussian
           # Sample errors from the selected family. Returns n numeric draws.
           # n: positive integer number of observations or draws
           # sd: scalar scale formal; the function uses the scale captured from err_family(...)
           r = function(n, sd = 1) r_err_radem(n, sd = list(...)$sd %||% 1),
           # Evaluate the implemented error quantile mapping. Returns one numeric value per
           #   probability.
           # tau: numeric vector of probabilities in (0,1), one per evaluation
           # sd: scalar scale formal; the function uses the scale captured from err_family(...)
           q = function(tau, sd = 1) qnorm(tau) * (list(...)$sd %||% 1),
           # Evaluate the implemented cumulative probability mapping. Returns length(x) numeric
           #   probabilities.
           # x: numeric evaluation vector, length n
           # sd: scalar scale formal; the function uses the scale captured from err_family(...)
           F = function(x, sd = 1)  pnorm(x / (list(...)$sd %||% 1))
         ),
         laplace = list( # NOT sub-Gaussian; include only if you choose so
           # Sample errors from the selected family. Returns n numeric draws.
           # n: positive integer number of observations or draws
           # b: scalar scale formal; the function uses the scale captured from err_family(...)
           r = function(n, b = 1)  r_err_lap(n, b = list(...)$b %||% 1),
           # Evaluate the implemented error quantile mapping. Returns one numeric value per
           #   probability.
           # tau: numeric vector of probabilities in (0,1), one per evaluation
           # b: scalar scale formal; the function uses the scale captured from err_family(...)
           q = function(tau, b = 1) q_err_lap(tau, b = list(...)$b %||% 1),
           # Evaluate the implemented cumulative probability mapping. Returns length(x) numeric
           #   probabilities.
           # x: numeric evaluation vector, length n
           # b: scalar scale formal; the function uses the scale captured from err_family(...)
           F = function(x, b = 1)   F_err_lap(x,  b = list(...)$b %||% 1)
         )
  )
}

# Construct the default sparse slope vector. Returns p numeric coefficients.
# p: positive integer number of predictors
classic_beta <- function(p) {
  base <- rep(2,4)   # classic pattern
  if (p <= length(base)) base[1:p] else c(base, rep(0, p - length(base)))
}

# Select a non-NULL value. Returns a if present, otherwise b, retaining its type and dimensions.
# a: any R object, including NULL
# b: fallback R object of any size or type
`%||%` <- function(a, b) if (!is.null(a)) a else b

## homogeneous
# Generate a target and M sources. Each site has X (site rows by p) and y (one per row). Target
#   beta has p+1 entries, intercept first; each source beta has p slopes. oracle holds tau0 and
#   M source probabilities; meta holds design settings.
# nT: integer target sample size
# nS: integer observations per source
# M: positive integer number of sources
# p: positive integer number of predictors
# rho: scalar AR(1) correlation with absolute value below 1
# tau0: scalar target quantile in (0,1)
# beta_T: p numeric target slopes or NULL for the default branch
# beta_shift_sd: one nonnegative numeric standard deviation
# err_T: named list of sampler r(n), quantile q(tau), and CDF F(x) functions for the target
# err_S: M error-family lists in source order with functions r, q, F or NULL for the default
#   branch
# seed: integer random seed or NULL for the default branch
# match_intercept: logical scalar mapping the target error quantile through each source CDF
gen_homogeneous <- function(
    nT = 100,
    nS = 300,
    M  = 3,                  # number of sources
    p  = 20,
    rho = 0.35,
    tau0 = 0.9,
    # target slope
    beta_T = NULL,
    # small source perturbations around target beta:
    beta_shift_sd = 0.05,    # set 0 for identical slopes
    # error families (lists): each list element is err_family(...)
    # defaults: target N(0,1); first source N(0,1); others uniform sub-Gaussian
    err_T = err_family("normal", sd = 1),
    err_S = NULL,            # length M; if NULL, built as described above
    seed = NULL,
    match_intercept = FALSE
) {
  if (!is.null(seed)) set.seed(seed)
  if (is.null(beta_T)) beta_T <- classic_beta(p)
  
  # build error families for sources if not provided
  if (is.null(err_S)) {
    err_S <- vector("list", M)
    err_S[[1]] <- err_family("normal", sd = 1)            # one Normal(0,1)
    if (M >= 2) for (m in 2:M) err_S[[m]] <- err_family("uniform", sd = 1)  # sub-Gaussian
  }
  stopifnot(length(err_S) == M)
  
  # draw X, eps, y
  Xt <- draw_X(nT, p, rho)
  et <- err_T$r(nT)
  yt <- as.numeric(Xt %*% beta_T + et)
  
  Xs_list <- vector("list", M)
  ys_list <- vector("list", M)
  beta_S_list <- vector("list", M)
  
  for (m in 1:M) {
    Xm <- draw_X(nS, p, rho)
    # small slope difference (optional)
    beta_Sm <- beta_T + rnorm(p, sd = beta_shift_sd)
    em <- err_S[[m]]$r(nS)
    ym <- as.numeric(Xm %*% beta_Sm + em)
    
    Xs_list[[m]] <- Xm
    ys_list[[m]] <- ym
    beta_S_list[[m]] <- beta_Sm
  }
  
  # Oracle matching τ*_m (exact, using provided CDFs) ---
  tau_star <-
    if (!match_intercept) {
      rep(tau0, M)
    } else {
      # Evaluate the enclosing target error quantile. Returns one numeric quantile.
      # tau: scalar quantile in (0,1)
      qA <- function(tau) err_T$q(tau)
      # Apply source m CDF to the target error quantile. Returns one numeric probability.
      # m: one integer source index in 1:M
      sapply(1:M, function(m) err_S[[m]]$F(qA(tau0)))
    }
  
  list(
    target   = list(X = Xt, y = yt, beta =c(qnorm(tau0), beta_T), error = "custom_target_norm"),
    # Collect one generated source into a list with nS by p design, nS responses and the
    #   generating source parameters.
    # m: one integer source index in 1:M
    sources  = lapply(1:M, function(m)
      list(X = Xs_list[[m]], y = ys_list[[m]], beta = beta_S_list[[m]], error = paste0("src", m))
    ),
    oracle   = list(tau0 = tau0, tau_star = tau_star),
    meta     = list(M = M, nT = nT, nS = nS, p = p, rho = rho,
                    err_T = err_T, err_S = err_S, beta_shift_sd = beta_shift_sd)
  )
}

## Heteroscedastic
# Generate heteroscedastic target and M source samples. List contains site X matrices (nT or nS
#   by p), y vectors of matching length, base slopes (p), target beta_true_at_tau0 (p slopes),
#   source coefficient paths, alignment probabilities (M) and settings.
# nT: integer target sample size
# nS: integer observations per source
# M: positive integer number of sources
# p: positive integer number of predictors
# rho: scalar AR(1) correlation with absolute value below 1
# tau0: scalar target quantile in (0,1)
# beta_base_T: p numeric baseline target slopes or NULL for the default branch
# beta_base_S: list of M numeric slope vectors, length p each or NULL for the default branch
# vary_idx_T: one integer in 1:p indexing the target scale covariate
# vary_idx_S: integer vector of length M with entries in 1:p or NULL for the default branch
# gamma_T: scalar target heteroscedastic scale coefficient
# gamma_S: numeric vector of length M, one scale per source; nonzero when used to derive
#   matching probabilities or NULL for the default branch
# err_T: named list of sampler r(n), quantile q(tau), and CDF F(x) functions for the target
# err_S: M error-family lists in source order with functions r, q, F or NULL for the default
#   branch
# force_exact_match: logical scalar calibrating source base slopes for exact slope alignment
# tau_star_match: M numeric matching probabilities in source order, required if scale directions
#   differ or NULL for the default branch
# misalign_z: numeric shift, length one or M
# seed: integer random seed or NULL for the default branch
gen_hetero <- function(
    nT = 100,
    nS = 300,
    M  = 3,
    p  = 4,
    rho = 0.35,
    tau0 = 0.9,
    beta_base_T = NULL,
    beta_base_S = NULL,
    vary_idx_T = 1L,
    vary_idx_S = NULL,
    gamma_T   = 0.8,
    gamma_S   = NULL,
    err_T = err_family("normal", sd = 1),
    err_S = NULL,
    force_exact_match = TRUE,
    tau_star_match = NULL,
    misalign_z = 0,
    seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  
  
  if (is.null(beta_base_T)) beta_base_T <- classic_beta(p)
  stopifnot(length(beta_base_T) == p)
  
  if (is.null(gamma_S)) gamma_S <- rep(gamma_T, M) + rnorm(M, sd = 0.1)
  stopifnot(length(gamma_S) == M)
  
  if (is.null(err_S)) err_S <- replicate(M, err_family("normal", sd = 1), simplify = FALSE)
  stopifnot(length(err_S) == M)
  
  if (is.null(vary_idx_S)) vary_idx_S <- rep(vary_idx_T, M)
  stopifnot(length(vary_idx_S) == M, vary_idx_T %in% seq_len(p), all(vary_idx_S %in% seq_len(p)))
  
  z0 <- qnorm(tau0)
  
  # If directions are the same across target & a source and force_exact_match=FALSE,
  # classic oracle τ*_m = Φ((γ_T/γ_m) z0). Otherwise we need tau_star_match if we want exact matching.
  same_dir <- (vary_idx_S == vary_idx_T)
  
  # Prepare tau* (before optional misalignment)
  if (isTRUE(force_exact_match)) {
    if (is.null(tau_star_match)) {
      if (all(same_dir)) {
        # classic oracle when directions match
        tau_star_match <- pnorm((gamma_T / gamma_S) * z0)
      } else {
        stop("tau_star_match must be provided when some vary_idx_S != vary_idx_T: ",
             "the match is defined at your chosen tau* (not inferred).")
      }
    }
  } else {
    # even if not forcing, we still need tau* to compute beta_S from beta_T.
    # Keep classic oracle when same direction; otherwise, require user input.
    if (is.null(tau_star_match)) {
      if (all(same_dir)) {
        tau_star_match <- pnorm((gamma_T / gamma_S) * z0)
      } else {
        stop("tau_star_match must be provided when force_exact_match=FALSE and directions differ.")
      }
    }
  }
  stopifnot(length(tau_star_match) == M, all(tau_star_match > 0 & tau_star_match < 1))
  
  z_star <- qnorm(tau_star_match)
  
  if (length(misalign_z) == 1) misalign_z <- rep(misalign_z, M)
  stopifnot(length(misalign_z) == M)
  
  z_star_tilde <- z_star + misalign_z
  tau_star_tilde <- pnorm(z_star_tilde)
  
  # (so the τ-varying piece is linear in X[, vary_idx])
  Zt <- draw_X(nT, p, rho); Xt <- Zt
  Xt[, vary_idx_T] <- abs(Zt[, vary_idx_T])
  
  et <- err_T$r(nT)
  yt <- as.numeric(Xt %*% beta_base_T + gamma_T * Xt[, vary_idx_T] * et)
  
  Xs_list <- vector("list", M)
  ys_list <- vector("list", M)
  
  # build source base slopes (optionally forcing exact match)
  if (is.null(beta_base_S)) beta_base_S <- replicate(M, beta_base_T, simplify = FALSE)
  stopifnot(length(beta_base_S) == M, all(vapply(beta_base_S, length, 1L) == p))
  
  if (force_exact_match) {
    # Construct b_Sm so that:  b_Sm + γ_m z_star[m] e_{j_m} = b_T + γ_T z0 e_{i_T}
    beta_base_S <- vector("list", M)
    for (m in seq_len(M)) {
      bS <- beta_base_T
      bS[vary_idx_T]    <- bS[vary_idx_T]    + gamma_T    * z0
      # subtract source’s τ*-part on its varying coordinate
      bS[vary_idx_S[m]] <- bS[vary_idx_S[m]] - gamma_S[m] * z_star[m]
      beta_base_S[[m]]  <- bS
    }
  }
  # else: leave beta_base_S as provided (default copies of beta_base_T)
  
  # simulate sources
  for (m in seq_len(M)) {
    Zm <- draw_X(nS, p, rho); Xm <- Zm
    Xm[, vary_idx_S[m]] <- abs(Zm[, vary_idx_S[m]])
    em <- err_S[[m]]$r(nS)
    ym <- as.numeric(Xm %*% beta_base_S[[m]] + gamma_S[m] * Xm[, vary_idx_S[m]] * em)
    Xs_list[[m]] <- Xm
    ys_list[[m]] <- ym
  }
  
  # “true” slope vectors at relevant quantiles
  # Target at τ0:
  beta_T_tau0 <- beta_base_T
  beta_T_tau0[vary_idx_T] <- beta_T_tau0[vary_idx_T] + gamma_T * z0
  
  # Source m at matched τ* (before misalignment):
  # Compute source m slopes at its specified probability. Returns p coefficients.
  # m: one integer source index in 1:M
  beta_S_tau_star <- lapply(seq_len(M), function(m) {
    b <- beta_base_S[[m]]
    b[vary_idx_S[m]] <- b[vary_idx_S[m]] + gamma_S[m] * z_star[m]
    b
  })
  # Source m at misaligned τ~* (after misalignment):
  # Compute source m slopes at its specified probability. Returns p coefficients.
  # m: one integer source index in 1:M
  beta_S_tau_tilde <- lapply(seq_len(M), function(m) {
    b <- beta_base_S[[m]]
    b[vary_idx_S[m]] <- b[vary_idx_S[m]] + gamma_S[m] * z_star_tilde[m]
    b
  })
  
  # In the special case same_dir & no forcing, this equals classic oracle.
  tau_star_oracle <- ifelse(same_dir, pnorm((gamma_T / gamma_S) * z0), NA_real_)
  
  list(
    target  = list(
      X = Xt, y = yt,
      beta_base = beta_base_T,
      gamma = gamma_T,
      vary_idx = vary_idx_T,
      beta_true_at_tau0 = beta_T_tau0
    ),
    # Collect one generated source into a list with nS by p design, nS responses and the
    #   generating source parameters.
    # m: one integer source index in 1:M
    sources = lapply(seq_len(M), function(m)
      list(
        X = Xs_list[[m]], y = ys_list[[m]],
        beta_base = beta_base_S[[m]],
        gamma = gamma_S[m],
        vary_idx = vary_idx_S[m],
        beta_true_at_tau_star = beta_S_tau_star[[m]],
        beta_true_at_tilde_tau = beta_S_tau_tilde[[m]]
      )
    ),
    alignment = list(
      tau0 = tau0,
      z0 = z0,
      tau_star_oracle = tau_star_oracle, 
      tau_star_match = tau_star_match, 
      tau_star_misaligned = tau_star_tilde,
      misalign_z = misalign_z,
      same_direction = same_dir
    ),
    meta = list(
      M = M, nT = nT, nS = nS, p = p, rho = rho,
      err_T = err_T, err_S = err_S,
      force_exact_match = force_exact_match
    )
  )
}


## You can define sources and targets by:
# err_S = list(err_family("uniform", sd=1),
#              err_family("rademacher", sd=1),
#              err_family("uniform", sd=1))

## Example

# H1 <- gen_homogeneous(
#   nT = 120, nS = 400, M = 3, p = 20, tau0 = 0.9,
#   beta_shift_sd = 0.03,
#   match_intercept = FALSE     # << force tau*_m = tau0
# )
# 
# H2 <- gen_hetero(nT=120, nS=400, M=3, p=30, tau0=0.9,
#                  gamma_T = 0.8, gamma_S = c(0.8, 1.0, 0.6),
#                  misalign_z = c(0, -0.15, 0.20), seed = 2)

