\name{diagnose_calibration}
\alias{diagnose_calibration}
\title{Diagnose a calibration loss matrix before calibrating}
\usage{
diagnose_calibration(losses, lambda = NULL, alpha = NULL, delta = 0.1, B = 1)
}
\arguments{
\item{losses}{Numeric matrix of calibration losses; rows are
calibration observations, columns correspond to \code{lambda}.}

\item{lambda}{Candidate parameter values, ordered from most
aggressive (least conservative) to safest (most conservative).}

\item{alpha}{Optional target risk level. When supplied, feasibility
of \code{\link[=crc_calibrate]{crc_calibrate()}}, \code{\link[=rcps_calibrate]{rcps_calibrate()}} and
\code{\link[=ltt_calibrate]{ltt_calibrate()}} at this level is reported.}

\item{delta}{Guarantee-failure probability used for the
high-probability feasibility checks.}

\item{B}{Upper bound on the loss.}
}
\value{
An object of class \code{riskcontrol_diagnosis}: a list with
\code{checks}, a data frame with one row per check (\code{check}, \code{status}
one of \code{"ok"}, \code{"warning"} or \code{"problem"}, and \code{detail}), plus
\code{n}, \code{grid_size}, \code{empirical_risk} and \code{monotone}.
}
\description{
Checks a calibration loss matrix against the assumptions and
practical requirements of the calibration functions, and reports
what would happen at a given target level before any guarantee is
claimed. This is a diagnostic, not a calibration: it never selects
a value of \code{lambda} for use, it only tells you whether the input is
well formed, whether the monotonicity and boundedness assumptions
hold, whether the calibration sample is large enough for
high-probability certification at \code{alpha} and \code{delta}, and whether
each method would find a feasible value.
}
\examples{
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
diagnose_calibration(losses, lambda, alpha = 0.1)
}
