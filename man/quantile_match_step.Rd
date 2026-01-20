\name{quantile_match_step}
\alias{quantile_match_step}
\title{Quantile matching between a source and a target}
\description{Matches a source quantile level to a target quantile level by comparing quantile regression slope estimates over a grid of candidate quantiles.}
\usage{quantile_match_step(Xs, ys, Xt, yt, tau0 = 0.9, tau_grid = seq(0.1, 0.99, by = 0.01), standardize = FALSE, ensure_tau0_in_grid = TRUE, prefer_tau0_on_near_ties = TRUE, near_tie_rel = NULL, near_tie_abs = 0, rq_method = c("fn", "br"))}
\arguments{
\item{Xs}{Source design matrix.}
\item{ys}{Source response vector.}
\item{Xt}{Target design matrix.}
\item{yt}{Target response vector.}
\item{tau0}{Target quantile level.}
\item{tau_grid}{Candidate quantile grid.}
\item{standardize}{Logical; whether to standardize covariates using target moments.}
\item{ensure_tau0_in_grid}{Logical; ensure \code{tau0} is included in \code{tau_grid}.}
\item{prefer_tau0_on_near_ties}{Logical; if near ties occur, prefer \code{tau0} when within tolerance.}
\item{near_tie_rel}{Relative tolerance for defining near ties; if \code{NULL}, a data-driven default is used.}
\item{near_tie_abs}{Absolute tolerance added to the near-tie threshold.}
\item{rq_method}{Method passed to \code{quantreg::rq}, e.g., \code{"fn"} or \code{"br"}.}
}
\value{A list including the matched quantile level and associated diagnostics.}
\keyword{models}
