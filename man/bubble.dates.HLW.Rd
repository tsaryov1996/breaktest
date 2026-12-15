% Generated from R/bubble.dates.HLW.R
\name{bubble.dates.HLW}
\alias{bubble.dates.HLW}
\title{Date multiple bubble regimes with the HLW procedure}
\usage{
bubble.dates.HLW(
  y,
  time = NULL,
  min.window = NULL,
  min.duration = NULL,
  trim = 0.1,
  lag = 1L,
  join = 3L,
  alpha = 0.05,
  iter = 999L,
  boot.type = c("mc", "sieve", "wild"),
  max.lag = NULL
)
}
\arguments{
\item{y}{A finite numeric vector, univariate \code{ts}, or one-column numeric
matrix in chronological order. At least six observations are required
for \code{lag = 1} and four for \code{lag = 0}.}

\item{time}{Optional strictly increasing numeric, Date or POSIXct vector,
with one value per observation. Defaults to the time index of a \code{ts}
or to row numbers. Dates label observations. All windows use row counts.}

\item{min.window}{Minimum number of regression equations in a window.
The first tested endpoint is row \code{min.window + lag + 1}. The default
uses \code{floor((0.01 + 1.8 / sqrt(N)) * N)} equations for \code{N} levels.
With the sieve bootstrap the default counts levels instead, matching
\code{\link[=uroot.GSADF]{uroot.GSADF()}}. An explicit \code{min.window} always counts equations.}

\item{min.duration}{Minimum number of consecutive BSADF exceedances.
Defaults to \code{ceiling(log(length(y)))}.}

\item{trim}{Fraction of each window in (0, 0.5). Defaults to 0.1.
This sets the minimum length of the initial unit-root regime and any
intermediate explosive regime. An intermediate collapse uses half this
fraction. Both minima are rounded down and bounded below by two.
The final regime may be as short as one observation.}

\item{lag}{Number of lagged differences in the preliminary ADF regression.
The default is one as in HLW. Set \code{lag = NULL} with the sieve bootstrap
for BIC selection. The minimum window must supply at least \code{3 + lag} equations.}

\item{join}{Maximum number of consecutive non-rejections between two
qualifying preliminary runs to treat them as one episode. Default is 3.}

\item{alpha}{Significance level in (0, 1). Default is 0.05.}

\item{iter}{Number of simulations. Default is 999.}

\item{boot.type}{Calibration for both global and endpoint critical values.
Use \code{"mc"} for Gaussian random walks (default), \code{"sieve"} for serially
correlated changes or \code{"wild"} for changes with time-varying variance.}

\item{max.lag}{Upper bound for BIC selection when \code{boot.type = "sieve"}
and \code{lag = NULL}. See \code{\link[=uroot.GSADF]{uroot.GSADF()}}.}
}
\value{
An object of class \code{bt_bubbleDatesHLW} with:
\itemize{
\item \code{episodes}: a data frame with window bounds, selected model, and the
first rows and corresponding times of the explosive regime (\code{start}),
post-explosive regime (\code{end}), collapse, and return to a unit root
(\code{recovery}). In model 2, \code{end} and \code{recovery} coincide. In models
3 and 4, \code{end} and \code{collapse} coincide. Dates for absent regimes
are NA. \code{ongoing} indicates an explosive regime at the sample end.
An episode with no admissible fit has an NA model and dates. The next
window then starts at the observation after the preliminary split.
\item \code{bic}: the four model scores for each date window. Models not fitted
have NA scores, and models without admissible dates have infinite scores.
\item \code{preliminary}: the upward BSADF episodes after joining nearby runs.
The end is the first row strictly below the threshold, or NA if the
sample ends or the statistic becomes unavailable first.
Its duration counts the rows from the start through the last row before
the preliminary end, including any joined gaps.
\item \code{profile}: BSADF statistics and critical values by observation.
\item \code{GSADF.value}, \code{GSADF.cr.value}, \code{is.explosive}: the global test result.
\item \code{min.window}, \code{min.duration}, \code{trim}, \code{lag}, \code{join},
\code{alpha}, \code{iter}, \code{boot.type}: settings used.
}
}
\description{
Use BSADF to locate explosive episodes, then estimate regime dates and
select a model within each episode's window.
}
\details{
The first step runs the global GSADF test and the BSADF dating procedure.
It uses the same calibration options as \code{\link[=bubble.dates.PSY]{bubble.dates.PSY()}}.
Use \code{\link[=set.seed]{set.seed()}} for reproducible results.

Windows with linearly dependent regressors or zero residual variance
are skipped. The function stops if no window yields a test statistic.

BSADF can also detect sharp declines. HLW exclude downward episodes in
their empirical analysis. Here a run qualifies if the level at its last
exceedance is higher than the level just before its first exceedance.
This check precedes joining nearby runs. The global test and BSADF
profile cover both directions.

The second step dates each episode by minimising residual sums of squares
over the candidate dates for each model and selecting the model by BIC.
Windows end midway between consecutive preliminary episodes, or at the last
observation for the final window. After fitting an episode, the next window
starts at the fitted return to the unit-root regime. A single preliminary
episode is fitted over the full sample.

Model 1 is an ongoing explosive regime. Model 2 returns directly to a unit
root. Model 3 enters a collapse regime that is still in progress at the end
of the sample. Model 4 enters a collapse regime and then returns to a unit
root. Only models 2 and 4 are fitted before the final window. The candidate
dates require a rise in the price over the explosive phase and a fall over
the collapse phase.
}
\examples{
set.seed(42)
y <- numeric(101)
y[1] <- 40
phi <- rep(c(1, 1.08, 0.90, 1), c(30, 20, 15, 35))
for (t in seq_along(phi)) y[t + 1] <- phi[t] * y[t] + rnorm(1)
bubble.dates.HLW(y, iter = 49)$episodes
}
\references{
Harvey, D. I., S. J. Leybourne, and E. J. Whitehouse (2020).
Date-stamping multiple bubble regimes. Journal of Empirical Finance
58, 226--246. \url{https://doi.org/10.1016/j.jempfin.2020.06.004}.
}
\seealso{
\code{\link[=bubble.dates.PSY]{bubble.dates.PSY()}},
\code{\link[=bubble.dates.NBCN]{bubble.dates.NBCN()}}
}
