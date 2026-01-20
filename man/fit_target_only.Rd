\name{fit_target_only}
\alias{fit_target_only}
\title{Target-only quantile regression fit}
\description{Fits a target-only quantile regression at a given quantile level using \code{quantreg::rq}.}
\usage{fit_target_only(Xt, yt, tau0)}
\arguments{
\item{Xt}{Target design matrix.}
\item{yt}{Target response.}
\item{tau0}{Target quantile level.}
}
\value{A fitted \code{quantreg} model object.}
\keyword{models}
