test_that("quantile_match_step runs on small synthetic data", {
  set.seed(1)
  nT <- 30; nS <- 40; p <- 3
  Xt <- matrix(rnorm(nT*p), nT, p)
  Xs <- matrix(rnorm(nS*p), nS, p)
  beta <- c(0.5, -0.25, 0.1)
  yt <- as.numeric(Xt %*% beta + rnorm(nT))
  ys <- as.numeric(Xs %*% beta + rnorm(nS))

  res <- quantile_match_step(Xs, ys, Xt, yt, tau0 = 0.5, tau_grid = seq(0.2, 0.8, by = 0.2))
  expect_true(is.list(res))
  expect_true(!is.null(res$tau_star))
})

test_that("target_only_inference_rq returns CI", {
  set.seed(2)
  nT <- 40; p <- 2
  Xt <- matrix(rnorm(nT*p), nT, p)
  beta <- c(1, -1)
  yt <- as.numeric(Xt %*% beta + rnorm(nT))
  out <- target_only_inference_rq(Xt, yt, tau0 = 0.5, level = 0.9, se_method = "nid")
  expect_true(is.list(out))
  expect_true(!is.null(out$CI))
})
