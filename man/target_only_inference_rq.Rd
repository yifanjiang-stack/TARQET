\name{target_only_inference_rq}
\alias{target_only_inference_rq}
\title{Target-only inference via quantreg summary}
\description{Computes confidence intervals for target-only quantile regression using built-in standard error methods from \code{quantreg}.}
\usage{target_only_inference_rq(Xt, yt, tau0, level = 0.95, se_method = c("nid", "ker", "boot"), B_boot = 500)}
\arguments{
\item{Xt}{Target design matrix.}
\item{yt}{Target response.}
\item{tau0}{Target quantile level.}
\item{se_method}{Standard error method passed to \code{summary.rq}.}
\item{level}{Confidence level.}
\item{B_boot}{Number of bootstrap replications when \code{se_method="boot"}.}
}
\value{A list containing coefficient estimates, standard errors, and confidence intervals.}
\keyword{models}
