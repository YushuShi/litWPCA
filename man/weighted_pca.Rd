\name{weighted_pca}
\alias{weighted_pca}
\alias{print.lit_wpca}
\alias{fitted.lit_wpca}
\title{Fit Regularised Principal Components with Cell-Specific Weights}
\description{
Summarise features measured across studies using a low-rank model with a
separate intercept for each study. Both the measured values and their
weights can vary by feature and study.
}
\usage{
weighted_pca(x, weights, rank = 5L, penalty = 0.05, nstart = 20L,
  seed = 1L, maxit = 600L, tol = 1e-7)

\method{fitted}{lit_wpca}(object, ...)

\method{print}{lit_wpca}(x, ...)
}
\arguments{
  \item{x}{Numeric matrix with features in rows and studies in columns.
  Entries equal to \code{NA} or \code{NaN} are omitted. For the print
  method, an object returned by \code{weighted_pca}.}
  \item{weights}{Numeric matrix of nonnegative weights with the same
  dimensions and ordering as \code{x}. A zero weight omits an entry.
  Missing weights are allowed only for missing values of \code{x}.
  Infinite values are rejected in either matrix.}
  \item{rank}{Number of components, between one and the smaller matrix
  dimension. Set this explicitly for matrices with fewer than five rows
  or columns.}
  \item{penalty}{Positive multiplier for the ridge penalty.}
  \item{nstart}{Positive integer number of starts, including one spectral
  start. Further starts use random initialisations.}
  \item{seed}{Nonnegative integer seed for random starts. The caller's
  random-number stream is restored on return.}
  \item{maxit}{Initial maximum iterations per start. If no start converges,
  all starts are repeated with four times this limit.}
  \item{tol}{Relative change in penalised loss required for convergence.
  Must be strictly between zero and one.}
  \item{object}{An object returned by \code{weighted_pca}.}
  \item{...}{Reserved for generic compatibility.}
}
\details{
The algorithm alternates ridge regressions for the feature factors
\eqn{U} and the study factors \eqn{V}, updating unpenalised study
intercepts \eqn{\mu_j} jointly with the study factors. The objective is
\deqn{\sum_{ij:w_{ij}>0} w_{ij} (x_{ij}-\mu_j-u_i^T v_j)^2
  + \gamma(\|U\|_F^2 + \|V\|_F^2).}
Here \eqn{\gamma} equals \code{penalty} times the largest singular value of
the matrix with entries \eqn{w_{ij}(x_{ij}-\bar x_{wj})}, using weighted
column means. At least one study must have two distinct values with
positive weight. Omitting a value is different from giving a measured
zero a positive weight.

The fit uses the converged start with the smallest penalised loss.
The component scores are the left singular vectors of \eqn{UV^T}
multiplied by their corresponding singular values. As in ordinary PCA,
component signs are arbitrary. For tied singular values only the
corresponding subspace is identified.

A row without any positive weights has zero scores because of the ridge
penalty. Use \code{supported} to distinguish these rows from rows with
observed evidence. Fitted values for an unsupported row equal the study
intercepts. A column without positive weights has an unidentified
intercept and its fitted values are \code{NA}. Other zero-weight entries
have model predictions but contribute nothing to the fitting loss.

The procedure accommodates incomplete reporting. Selective reporting
can still bias the fitted associations.
}
\value{
\code{weighted_pca} returns an object of class \code{lit_wpca} with
the following elements.
\item{scores}{Feature by component matrix of scores.}
\item{loadings}{Study by component matrix of right singular vectors.}
\item{singular_values}{Singular values of the fitted low-rank term.}
\item{intercept}{Fitted study intercepts.}
\item{fitted}{Reconstructed matrix, including the intercepts. Also returned
by \code{fitted(object)}.}
\item{supported, column_supported}{Logical vectors identifying rows and
columns with at least one positive-weight observation.}
\item{r_squared}{One minus the weighted residual sum of squares divided by
the weighted residual sum of squares for a model with column intercepts
alone. Both use the same observed cells and omit the ridge penalty.}
\item{loss, ridge}{Penalised loss and the fitted penalty scale
\eqn{\gamma}.}
\item{iterations, n_converged, winner}{Iteration count of the selected
fit, number of converged starts, and one-based index of the selected start.}
\item{diagnostics}{Data frame with the initialisation, convergence,
iteration count and final loss for each start.}
The print method returns the input invisibly.
}
\examples{
x <- rbind(c(1, NA, 2), c(-2, 1, 0), c(2, 3, 1), c(NA, NA, NA))
w <- matrix(rep(c(80, 120, 200), each = 4), nrow = 4)
fit <- weighted_pca(x, w, rank = 2, nstart = 3, seed = 42)
fit
fit$scores[fit$supported, , drop = FALSE]
fitted(fit)
}
