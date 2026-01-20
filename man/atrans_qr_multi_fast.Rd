\name{atrans_qr_multi_fast}
\alias{atrans_qr_multi_fast}
\title{End-to-end transfer quantile estimation}
\description{Runs quantile matching (if needed), pooled initialization, and penalized correction to produce a transfer estimator on the target quantile.}
\usage{atrans_qr_multi_fast(Xt, yt, Xs_list, ys_list, tau0, taustar_vec, lambda_delta = NULL, nfolds = 5, standardize = FALSE, rho = 1, max_iter = 2000, tol = 1e-05, verbose = FALSE)}
\arguments{
\item{Xt}{Target design matrix.}
\item{yt}{Target response.}
\item{Xs_list}{List of source design matrices.}
\item{ys_list}{List of source responses.}
\item{tau0}{Target quantile level.}
\item{taustar_vec}{Matched source quantiles.}
\item{lambda_delta}{Penalty level for transfer mismatch (if applicable); if \code{NULL}, selected internally.}
\item{nfolds}{Number of folds for cross-validation (if used).}
\item{standardize}{Logical; whether to standardize covariates using target moments.}
\item{rho}{ADMM penalty parameter.}
\item{max_iter}{Maximum number of iterations.}
\item{tol}{Convergence tolerance.}
\item{verbose}{Logical; whether to print progress.}

}
\value{A list including estimated coefficients and intermediate objects.}
\keyword{models}
