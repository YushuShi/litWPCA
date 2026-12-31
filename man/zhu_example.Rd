\name{zhu_example}
\alias{zhu_example}
\title{Load the Schizophrenia Literature and Zhu Taxon Statistics}
\description{
Load the curated associations matched to 480 taxa from the ZhuF_2020
cohort and construct the weighted PCA inputs. No download is necessary.
}
\usage{zhu_example(lambda = 1)}
\arguments{
  \item{lambda}{Nonnegative discount rate passed to \code{\link{literature_matrix}}.
  The primary analysis used 1.}
}
\value{
The list returned by \code{\link{literature_matrix}} plus five data frames.
\code{matches} records matched reports, \code{studies} lists the publications,
\code{taxa} contains LinDA results, \code{reference} contains archived
primary scores and selections, and \code{audit} records cohort decisions.
Changing \code{lambda} changes the input weights only. The archived results
always correspond to the primary analysis.
}
\details{
There are 47 study columns in the original order. Only 42 contribute
nonzero weights. Seven taxa have no usable historical evidence. The
downstream analysis uses the marginal density for these taxa.
The reference selections are supplied for comparison only.
}
\references{
Zhu F et al. (2020). Metagenome-wide association of gut microbiome
features for schizophrenia. \emph{Nature Communications} 11, 1612.
\doi{10.1038/s41467-020-15457-9}.
}
\examples{
d <- zhu_example()
dim(d$x)
sum(d$weights > 0)
d$taxa$species[!d$supported]
}
