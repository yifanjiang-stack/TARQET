\name{atrans_qr_correction_lasso_with_offset}
\alias{atrans_qr_correction_lasso_with_offset}
\title{Penalized correction step with offset}
\description{Fits a quantile LASSO correction model using an offset (e.g., transfer initializer) and returns corrected coefficients.}
\usage{atrans_qr_correction_lasso_with_offset(Xt, yt, tau0, beta_tilde, lambda_delta = NULL, nfolds = 5, standardize = FALSE, center = NULL, scale = NULL, verbose = TRUE)}
\arguments{
\item{Xt}{Target design matrix.}
\item{yt}{Target response.}
\item{tau0}{Target quantile level.}
\item{beta_tilde}{Initializer slopes (no intercept).}
\item{lambda_delta}{Penalty level(s) for LASSO; if NULL or a vector, cross-validation is used.}
\item{nfolds}{Number of folds for cross-validation (if used).}
\item{standardize}{Logical; whether to standardize covariates using target moments.}
\item{center}{Optional centering vector used when \code{standardize=TRUE}.}
\item{scale}{Optional scaling vector used when \code{standardize=TRUE}.}
\item{verbose}{Logical; whether to print progress messages.}

}
\value{A list including corrected coefficients, selected lambda (if CV), and fit objects.}
\keyword{models}
