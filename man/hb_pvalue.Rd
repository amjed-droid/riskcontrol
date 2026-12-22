\name{hb_pvalue}
\alias{hb_pvalue}
\title{Hoeffding-Bentkus p-value for a risk hypothesis}
\usage{
hb_pvalue(risk_hat, n, alpha, binary = FALSE)
}
\arguments{
\item{risk_hat}{Empirical risk(s), each in \eqn{[0, 1]}.}

\item{n}{Calibration sample size (a single positive integer).}

\item{alpha}{Target risk level, a single number in \eqn{(0, 1)}.}

\item{binary}{Set to \code{TRUE} when the loss is binary (0/1): the Bentkus
term then needs no factor \code{e} and the p-value is tighter
(Angelopoulos et al., 2022, Section 3.2). Using it for non-binary
losses invalidates the p-value.}
}
\value{
A numeric vector of p-values in \eqn{[0, 1]}, the same length as
\code{risk_hat}.
}
\description{
Computes a finite-sample valid p-value for the null hypothesis
\eqn{H: R(\lambda) > \alpha}, where \eqn{R(\lambda)} is the expected loss,
from the empirical risk on \code{n} i.i.d. calibration observations with
losses in \eqn{[0, 1]} (Angelopoulos, Bates, Candes, Jordan and Lei, 2022,
Proposition 1). Small p-values are evidence that the risk is controlled at
level \code{alpha}.
}
\examples{
hb_pvalue(risk_hat = c(0.02, 0.05, 0.09, 0.12), n = 500, alpha = 0.1)
}
\references{
Angelopoulos, A. N., Bates, S., Candes, E. J., Jordan, M. I. and Lei, L.
(2022). Learn then Test: Calibrating Predictive Algorithms to Achieve Risk
Control. \doi{10.48550/arXiv.2110.01052}
}
