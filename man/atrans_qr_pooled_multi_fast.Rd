\name{atrans_qr_pooled_multi_fast}
\alias{atrans_qr_pooled_multi_fast}
\title{Pooled multi-source quantile regression initializer}
\description{Computes a pooled (target + sources) quantile regression initializer via an ADMM-style solver, optionally after standardization.}
\usage{
atrans_qr_pooled_multi_fast(
  Xt, yt, Xs_list, ys_list, tau0, taustar_vec,
  standardize = FALSE, rho = 1, max_iter = 2000, tol = 1e-05, verbose = FALSE
)
}
\arguments{
\item{Xt}{Target design matrix.}
\item{yt}{Target response.}
\item{Xs_list}{List of source design matrices.}
\item{ys_list}{List of source responses.}
\item{tau0}{Target quantile level.}
\item{taustar_vec}{Vector of matched source quantiles.}
\item{standardize}{Logical; whether to standardize covariates using target moments.}
\item{rho}{ADMM penalty parameter.}
\item{max_iter}{Maximum number of iterations.}
\item{tol}{Convergence tolerance.}
\item{verbose}{Logical; whether to print progress.}
}
\value{A list including pooled coefficients and solver diagnostics.}
\keyword{models}
