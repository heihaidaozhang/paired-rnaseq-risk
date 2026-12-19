\name{pair_risk}
\alias{pair_risk}
\title{Score fixed-list replication forecasts on disjoint participant blocks}
\usage{
pair_risk(p, y, discoveries, target = c("mean", "next"))
}
\arguments{
\item{p}{Numeric vector of pilot forecasts, one per block.}
\item{y}{Vector of fractions replicated on the same blocks in the same order.}
\item{discoveries}{Number of eligible rows before any fallback. Zero makes the main outcome undefined.}
\item{target}{Use mean for risk against the expected fraction or next for expected loss on a new realised panel.}
}
\description{Each block must contain a distinct set of participants. The same discovery experiment is held fixed. Supply one partition per call.}
\details{The raw mean crosses forecasts with different outcomes. The signed estimate subtracts outcome variance and can be negative. Both estimates use all blocks. With at least four blocks, comparisons use disjoint complementary references. All gain, loss and curve diagnostics refer to the mean target even when target is next. Positive gain favours subtraction over raw. This function does not choose an optimal method or provide confidence intervals.}
\value{A list with status, estimate and, for nonempty lists, raw, signed, variance, target and blocks. From four blocks, coefficient contains overlap estimates, loss2 reports mean squared disagreements, gain2 reports their difference and curve gives the estimated gain by budget. From eight blocks, split compares the first four with the rest.}
\examples{
pair_risk(c(.3,.6), c(.2,.8), 50)
pair_risk(c(.3,.6,.1,.9), c(.2,.8,.1,.3), 50)$gain2
pair_risk(numeric(), numeric(), 0)
}
