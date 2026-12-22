\name{plot.riskcontrol}
\alias{plot.riskcontrol}
\alias{plot.riskcontrol_crc}
\alias{plot.riskcontrol_rcps}
\alias{plot.riskcontrol_ltt}
\alias{plot.riskcontrol_ltt_multi}
\alias{plot.riskcontrol_groups}
\title{Plot a calibration result}
\usage{
\method{plot}{riskcontrol_crc}(x, ...)

\method{plot}{riskcontrol_rcps}(x, ...)

\method{plot}{riskcontrol_ltt}(x, ...)

\method{plot}{riskcontrol_ltt_multi}(x, ...)

\method{plot}{riskcontrol_groups}(x, ...)
}
\arguments{
\item{x}{A calibration result from \code{\link[=crc_calibrate]{crc_calibrate()}},
\code{\link[=rcps_calibrate]{rcps_calibrate()}}, \code{\link[=ltt_calibrate]{ltt_calibrate()}} or
\code{\link[=ltt_calibrate_multi]{ltt_calibrate_multi()}}.}

\item{...}{Further graphical parameters passed to
\code{\link[graphics:plot]{graphics::plot()}}.}
}
\value{
The result \code{x}, invisibly.
}
\description{
Plots the empirical risk over the lambda grid together with the
quantity each method compares against the target level \code{alpha}:
the adjusted risk for conformal risk control, the upper confidence
bound for risk-controlling prediction sets, and the certified
values for Learn then Test. For multiple risks, each risk is
plotted relative to its own target level, so values below the
horizontal line at 1 meet their target.
}
\examples{
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
plot(crc_calibrate(losses, lambda, alpha = 0.1))
plot(rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1))
plot(ltt_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
                   method = "holm"))
}
