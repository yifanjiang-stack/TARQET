\name{beta_diff_metrics}
\alias{beta_diff_metrics}
\title{Diagnostics for slope differences after matching}
\description{Computes diagnostics comparing target slopes at tau0 against source slopes at matched quantiles.}
\usage{beta_diff_metrics(res, Xt, yt, tau0 = res$tau0, compare_on = c("auto", "std", "raw"), rq_method = c("fn", "br"))}
\arguments{
\item{res}{Result from \code{quantile_match_step}.}
\item{Xt}{Target design matrix.}
\item{yt}{Target response.}
\item{tau0}{Target quantile level.}
\item{compare_on}{Which scale to compare on: \code{"std"} (standardized), \code{"raw"} (original), or \code{"auto"}.}
\item{rq_method}{Method passed to \code{quantreg::rq}, e.g., \code{"fn"} or \code{"br"}.}
}
\value{A list of diagnostic summaries.}
\keyword{models}
