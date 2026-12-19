\name{paired_counts}
\alias{paired_counts}
\title{Estimate replication risk from paired expression count matrices}
\usage{
paired_counts(end, start, discovery, blocks, mask = integer(),
              selection = .05, validation = .05)
}
\arguments{
\item{end,start}{Numeric count matrices, features by participants. Supply identical row and column labels in identical order. Use unique participant columns.}
\item{discovery}{Twelve indices of discovery participants.}
\item{blocks}{List of vectors of twelve indices each. The first six positions are the pilot. All indices including discovery must be disjoint.}
\item{mask}{Indices excluded from the discovery list and zeroed before filtering in outcome fits.}
\item{selection,validation}{Benjamini--Hochberg thresholds for selection and replication.}
}
\description{Fits paired edgeR quasi-likelihood models and a fixed historical forecasting function.}
\details{Requires edgeR 4.4.1 or later. Check the contrast, pairing and input count scale before running. No clinical interpretation or general performance guarantee is supplied.}
\value{A list with the number of eligible rows, pilot and outcome vectors if nonempty, and the output of \code{pair_risk}.}
\seealso{\code{\link{pair_risk}}}
\examples{
\dontrun{
x <- matrix(rpois(1000*36,20),1000,36,
            dimnames=list(paste0("g",1:1000),paste0("d",1:36)))
z <- x
z[1:80,] <- z[1:80,]*4
paired_counts(z,x,1:12,list(13:24,25:36))
}
}

