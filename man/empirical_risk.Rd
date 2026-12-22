\name{empirical_risk}
\alias{empirical_risk}
\title{Empirical risk over a lambda grid}
\usage{
empirical_risk(losses)
}
\arguments{
\item{losses}{Numeric matrix of calibration losses; rows are calibration
observations and columns correspond to candidate parameter values.}
}
\value{
A numeric vector with one empirical risk per column of \code{losses}.
}
\description{
Computes the mean calibration loss for each candidate value of the
tuning parameter.
}
\examples{
losses <- matrix(c(1, 0, 0,
                   1, 1, 0,
                   0, 0, 0,
                   1, 0, 0), nrow = 4, byrow = TRUE)
empirical_risk(losses)
}
