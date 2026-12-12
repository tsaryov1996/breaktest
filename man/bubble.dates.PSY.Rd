% Generated from R/bubble.dates.PSY.R
\name{bubble.dates.PSY}
\alias{bubble.dates.PSY}
\title{Date multiple explosive episodes with the PSY procedure}
\usage{
bubble.dates.PSY(
  y,
  time = NULL,
  min.window = NULL,
  min.duration = NULL,
  alpha = 0.05,
  iter = 999L
)
}
\arguments{
\item{y}{A finite numeric vector, univariate \code{ts}, or one-column numeric
matrix with at least four observations in chronological order.}

\item{time}{Optional strictly increasing numeric, Date or POSIXct vector,
with one value per observation. Defaults to the time index of a \code{ts}
or to row numbers. Dates label observations; all windows use row counts.}

\item{min.window}{Minimum number of regression equations in a window.
The default is \code{floor((0.01 + 1.8 / sqrt(N)) * N)}, where \code{N} is the
number of levels. The first tested endpoint is row \code{min.window + 1}.}

\item{min.duration}{Minimum number of consecutive threshold exceedances
to report an episode. Defaults to \code{round(log(N))}.}

\item{alpha}{Significance level in (0, 1). Default is 0.05.}

\item{iter}{Number of Monte Carlo simulations. Use \code{\link[=set.seed]{set.seed()}}
before calling the function to reproduce the simulated critical values.}
}
\value{
An object of class \code{bt_bubbleDatesPSY} containing:
\itemize{
\item \code{episodes}: a data frame with \code{start}, \code{end}, \code{start.time},
\code{end.time}, \code{duration}, and \code{ongoing}. It has zero rows when no episode is reported.
\item \code{profile}: a data frame with \code{row}, \code{time}, \code{statistic} (BSADF), and
\code{critical.value}. Untested rows are retained with NA entries.
\item \code{GSADF.value}, \code{GSADF.cr.value}, \code{is.explosive}: the global statistic,
its critical value, and the decision.
\item \code{min.window}, \code{min.duration}, \code{alpha}, \code{iter}: the settings used.
}
}
\description{
Apply the right-tailed GSADF test and date episodes using the backward SADF
(BSADF) sequence of Phillips, Shi and Yu (2015).
}
\details{
Each window fits a regression of first differences on an intercept and
the lagged level, without additional lags. BSADF is the maximum
right-tailed t-statistic over the windows ending at a given observation.
GSADF is its maximum over all tested endpoints. Windows with unidentified
coefficients or numerically zero residual variance are omitted. An
endpoint with no usable windows has an NA statistic.

Independent Gaussian random walks with the same sample size and window
rule provide the global GSADF critical value and one BSADF critical value
for each tested endpoint. This calibration assumes uncorrelated,
homoskedastic innovations. An episode is reported only if the global test
rejects and its run of strict BSADF exceedances is long enough.

\code{start} is the first row above the threshold, and \code{end} is the first row
at or below it after the run. \code{duration} counts the rows above the threshold.
An episode reaching the last observation is marked \code{ongoing} and has an
NA end. If the endpoint after a run is untestable, its end is also NA.
An episode describes explosive dynamics in the supplied series.
}
\examples{
set.seed(42)
y <- numeric(100)
y[1] <- 40
phi <- rep(c(1, 1.06, 0.90, 1, 1.06), c(30, 20, 10, 19, 20))
for (t in seq_along(phi)) y[t + 1] <- phi[t] * y[t] + rnorm(1)
dates <- seq(as.Date("2000-01-01"), by = "month", length.out = length(y))
fit <- bubble.dates.PSY(y, time = dates, iter = 199)
fit$episodes
}
\references{
Phillips, P. C. B., S. Shi, and J. Yu (2015).
Testing for Multiple Bubbles: Historical Episodes of Exuberance and
Collapse in the S&P 500. International Economic Review 56, 1043--1078.
\url{https://doi.org/10.1111/iere.12132}.
}
