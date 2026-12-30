% Generated manually to match roxygen2 documentation in R/io.R
\name{summary.mzrt}
\alias{summary.mzrt}
\title{Summarize Curated mzrt Substance, Background, and Dark-Matter Accounting}
\usage{
\method{summary}{mzrt}(object, annotated = NULL, ...)
}
\arguments{
\item{object}{An \code{mzrt} object, typically returned by \code{\link{cleanmzrt}}.}

\item{annotated}{Optional logical vector (same length as surviving features in
\code{object$anno}) or integer vector of feature row indices indicating which
features have structural/spectral annotations. Default \code{NULL}.}

\item{...}{Further arguments ignored (for S3 method compatibility).}
}
\value{
Invisibly returns a structured list containing component counts,
  percentages, and summary data.frame(s).
}
\description{
Summarizes an \code{mzrt} object produced by \code{\link{cleanmzrt}}, breaking
down features into authentic substance precursors and derivatives versus
run-level background (including background-derived isotopes, adducts, and
in-source fragments) and chemically infeasible artifacts. When optional
annotation flags are provided via \code{annotated}, also resolves apparent
unannotated dark matter into true unknown chemical dark matter versus
technical/background components.
}
\examples{
data(list)
res <- cleanmzrt(list, adduct = "[M+H]+", ppm = 10, remove_artifacts = FALSE)
summary(res)
}
\seealso{
\code{\link{cleanmzrt}}
}
