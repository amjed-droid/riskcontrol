\name{calibrate_by_group}
\alias{calibrate_by_group}
\title{Group-conditional risk control}
\usage{
calibrate_by_group(
  losses,
  lambda = NULL,
  group,
  alpha,
  delta = 0.1,
  B = 1,
  method = c("crc", "rcps", "ltt"),
  simultaneous = TRUE,
  ...
)
}
\arguments{
\item{losses}{Numeric matrix of calibration losses, or a
\code{riskcontrol_losses} object.}

\item{lambda}{Candidate parameter values ordered from most
aggressive to safest; taken from \code{losses} when it is a
\code{riskcontrol_losses} object.}

\item{group}{Group membership of each calibration observation: a
vector of length \code{nrow(losses)} (factor, character or numeric).}

\item{alpha}{Target risk level, the same for every group, or a
named vector with one level per group.}

\item{delta}{Guarantee-failure probability for RCPS and LTT.}

\item{B}{Upper bound on the loss.}

\item{method}{Calibration method: \code{"crc"}, \code{"rcps"} or \code{"ltt"}.}

\item{simultaneous}{Split \code{delta} over groups for a simultaneous
guarantee (RCPS and LTT only).}

\item{...}{Further arguments passed to the calibration function,
such as \code{bound} for RCPS or \code{method}/\code{binary} for LTT. For LTT
the multiple-testing method is passed as \code{ltt_method} to avoid
clashing with \code{method} here.}
}
\value{
An object of class \code{riskcontrol_groups}: a list with
\code{results} (the per-group calibration objects, named by group),
\code{table} (one row per group with its size, selected lambda and
feasibility), \code{method}, \code{alpha}, \code{delta} and \code{simultaneous}.
}
\description{
Calibrates separately within each group, so the risk guarantee
holds inside every group rather than only on average over the
pooled population. This is the risk-control analogue of Mondrian
conformal prediction: groups with harder prediction problems
receive more conservative parameter values than easier groups.
}
\details{
Each group is calibrated with \code{\link[=crc_calibrate]{crc_calibrate()}},
\code{\link[=rcps_calibrate]{rcps_calibrate()}} or \code{\link[=ltt_calibrate]{ltt_calibrate()}} on its own calibration
rows, so each group's guarantee is exactly that method's guarantee
conditional on group membership, provided calibration and test
observations are exchangeable (CRC) or i.i.d. (RCPS, LTT) within
each group. For the high-probability methods, \code{simultaneous = TRUE}
(the default) splits \code{delta} evenly over the groups by Bonferroni,
so all groups' guarantees hold simultaneously with probability at
least \code{1 - delta}; with \code{simultaneous = FALSE} each group uses the
full \code{delta} and the guarantees hold group by group. For CRC the
guarantee is in expectation within each group and needs no split.

Small groups may not certify any value under RCPS or LTT; this is
reported per group in the summary table rather than hidden.
}
\examples{
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
group <- rep(c("easy", "hard"), each = 500)
scores <- c(runif(500, 0, 0.8), runif(500, 0.2, 1))
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
calibrate_by_group(losses, lambda, group, alpha = 0.1, method = "crc")
calibrate_by_group(losses, lambda, group, alpha = 0.1,
                   method = "rcps", delta = 0.1)
}
