% Generated from R/bubble.dates.KNP.R
\name{bubble.dates.KNP}
\alias{bubble.dates.KNP}
\title{Date bubbles with abrupt collapses using the KNP procedure}
\usage{
bubble.dates.KNP(y, time = NULL, breaks = 2L, trim = 0.1)
}
\arguments{
\item{y}{A finite numeric vector, univariate \code{ts}, or one-column numeric
matrix with at least four observations in chronological order.}

\item{time}{Optional strictly increasing numeric, Date or POSIXct vector,
with one value per observation. Defaults to the time index of a \code{ts}
or to row numbers. Dates label observations. All windows use row counts.}

\item{breaks}{Positive integer giving the number of regime changes.
Count two per complete bubble and one for a final bubble still in progress.}

\item{trim}{Minimum regime length as a fraction of the sample, strictly
between zero and one half. Defaults to 0.1.}
}
\value{
An object of class \code{bt_bubbleDatesKNP} with:
\itemize{
\item \code{episodes}: a data frame with the first row of each bubble (\code{start}),
the first row after it (\code{collapse}), their corresponding times
(\code{start.time}, \code{collapse.time}) and the estimated AR coefficient
in levels (\code{delta}). An ongoing bubble has \code{ongoing = TRUE} and
an NA collapse date.
\item \code{break.points}: the last row of each regime before a change, as in
the paper. Add one to obtain the event rows in \code{episodes}.
\item \code{SSR}: the minimised sum of squared residuals with collapse changes omitted.
\item \code{breaks}, \code{trim}: the settings used.
}
}
\description{
Estimate bubble start and collapse dates using the joint search
algorithm with omission proposed by Kejriwal, Nguyen and Perron (2025).
}
\details{
The series starts in a unit-root regime. Each bubble has its own AR(1)
coefficient and intercept. After a collapse, the series resumes a random
walk from a new level. The search omits the change on the collapse date
and uses the new level as the lag for the next observation.

The number of changes is supplied by the user. For example, use
\code{\link[=bubble.dates.PSY]{bubble.dates.PSY()}} to identify possible episodes before dating them.
The regressions allow any slope, so the fitted dates alone do not
establish explosive growth.

For \code{N} observed levels, the first break and the gaps between consecutive
breaks must be at least \code{floor(trim * N)}. The last break is at most
\code{floor((1 - trim) * N)}, following the admissible set in equation (11).
Each regime must contain at least two observations. A candidate bubble
with a constant lagged level is excluded. Ties are resolved by choosing
the earliest last break, then the earliest preceding break, and so on.
}
\examples{
set.seed(42)
y <- 40 + cumsum(rnorm(100))
for (t in 31:50) y[t] <- 1.08 * y[t - 1] + rnorm(1)
dates <- seq(as.Date("2000-01-01"), by = "month", length.out = length(y))
bubble.dates.KNP(y, time = dates)$episodes
}
\references{
Kejriwal, M., L. Nguyen, and P. Perron (2025).
An Improved Procedure for Retrospectively Dating the Emergence and
Collapse of Bubbles. Journal of Time Series Analysis 46, 867--883.
\url{https://doi.org/10.1111/jtsa.12810}.
}
\seealso{
\code{\link[=bubble.dates.PSY]{bubble.dates.PSY()}},
\code{\link[=bubble.dates.HLW]{bubble.dates.HLW()}}
}
