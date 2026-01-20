\name{atrans_inference_fast}
\alias{atrans_inference_fast}
\title{Fast one-step inference for transfer estimator}
\description{Computes standard errors and confidence intervals for a target quantile regression estimator, using a Newton-style one-step update and kernel density estimation at zero.}
\usage{atrans_inference_fast(Xt, yt, tau0, fit_multi, level = 0.95, bandwidth = NULL, common_scalar = TRUE, beta_has_intercept = NULL, standardize = FALSE, center = NULL, scale = NULL, ridge = 1e-06, thresh_active = 0, v = NULL)}
\arguments{
\item{Xt}{Target design matrix.}
\item{yt}{Target response.}
\item{tau0}{Target quantile level.}
\item{fit_multi}{Fitted object from \code{atrans_qr_multi_fast} (or compatible list containing coefficients).}
\item{level}{Confidence level for intervals.}
\item{bandwidth}{Optional bandwidth for density estimation at 0; if \code{NULL}, a default rule is used.}
\item{common_scalar}{Logical; whether to use a common scalar when forming the variance estimate.}
\item{beta_has_intercept}{Logical; whether \code{fit_multi} includes an intercept; if \code{NULL}, infer from dimensions.}
\item{standardize}{Logical; whether \code{Xt} is standardized using \code{center}/\code{scale}.}
\item{center}{Optional numeric vector of centers used for standardization.}
\item{scale}{Optional numeric vector of scales used for standardization.}
\item{ridge}{Small ridge term added for numerical stability.}
\item{thresh_active}{Threshold for defining active coordinates (e.g., for diagnostics).}
\item{v}{Optional precomputed direction vector used by the inference routine.}

}
\value{A list including coefficients, standard errors, and confidence intervals.}
\keyword{models}
