\name{literature_matrix}
\alias{literature_matrix}
\title{Build Feature-by-Study Matrices of Associations and Weights}
\description{
Arrange matched findings in a matrix, rescale signed normal scores by
sample size, and discount evidence reported at broader ranks.
}
\usage{
literature_matrix(reports, features = NULL, studies = NULL, lambda = 1)
}
\arguments{
  \item{reports}{Data frame with identifiers \code{feature} and \code{study},
  signed normal score \code{z}, positive sample size \code{n} and optional
  nonnegative rank distance \code{gap} (default zero). Use one record per
  feature and study. Numeric fields may contain \code{NA}.}
  \item{features, studies}{Ordered vectors of unique identifiers. These
  must include the identifiers in \code{reports} and may also include
  unmatched features or studies. Each defaults to order of appearance.}
  \item{lambda}{Finite, nonnegative discount rate. Zero gives all usable
  reports their full sample size as weight.}
}
\details{
For a report with signed score \eqn{z}, sample size \eqn{n} and distance
\eqn{d}, the entry is \eqn{z/\sqrt{n}} and the weight is
\eqn{n\exp(-\lambda d)}. A direct match has distance zero.
An absent report or a missing numeric field leaves the entry missing with
weight zero. A reported score of zero retains a positive weight.
Resolve multiple reports and overlapping study samples before use.
}
\value{
A list containing numeric matrices \code{x} and \code{weights} and logical
vectors \code{supported} and \code{column_supported}, indicating rows and
columns with at least one positive weight.
}
\seealso{\code{\link{weighted_pca}}, \code{\link{zhu_example}}}
\examples{
r <- data.frame(feature = c("a", "b", "a", "c"),
                study = c(1, 1, 2, 2), z = c(2, -1, 0, 1.5),
                n = c(80, 80, 100, 100), gap = c(0, 1, 0, 0))
m <- literature_matrix(r, features = letters[1:4])
m$weights
weighted_pca(m$x, m$weights, rank = 1, nstart = 2)
}
