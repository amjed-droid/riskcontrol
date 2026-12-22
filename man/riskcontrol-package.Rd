\name{riskcontrol-package}
\alias{riskcontrol}
\alias{riskcontrol-package}
\title{riskcontrol: Distribution-Free Risk Control for Predictive Algorithms}
\description{
Calibrates a one-parameter family of predictive algorithms on held-out
data so that a user-chosen expected loss is controlled at a target level.
Three complementary guarantees are provided: \code{\link{crc_calibrate}}
controls the expected test loss under exchangeability (conformal risk
control); \code{\link{rcps_calibrate}} controls the risk with high
probability over the calibration sample (risk-controlling prediction
sets); and \code{\link{ltt_calibrate}} certifies a set of parameter values
simultaneously without requiring the loss to be monotone in the parameter
(Learn then Test).
}
\details{
All functions take a matrix of calibration losses whose rows are
calibration observations and whose columns correspond to candidate
parameter values.
}
\keyword{internal}
