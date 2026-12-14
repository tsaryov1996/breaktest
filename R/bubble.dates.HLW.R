#' Date multiple bubble regimes with the HLW procedure
#'
#' Use BSADF to locate explosive episodes, then estimate regime dates and
#' select a model within each episode's window.
#'
#' @inheritParams bubble.dates.PSY
#' @param y A finite numeric vector, univariate `ts`, or one-column numeric
#'   matrix in chronological order. At least six observations are required
#'   for `lag = 1` and four for `lag = 0`.
#' @param min.window Minimum number of usable regression equations in a window.
#'   The default is `floor((0.01 + 1.8 / sqrt(N)) * N)` for `N` levels.
#'   The first tested endpoint is row `min.window + lag + 1`.
#' @param min.duration Minimum number of consecutive BSADF exceedances.
#'   Defaults to `ceiling(log(length(y)))`.
#' @param trim Fraction of each window in (0, 0.5). Defaults to 0.1.
#'   This sets the minimum length of the initial unit-root regime and any
#'   intermediate explosive regime. An intermediate collapse uses half this
#'   fraction. Both minima are rounded down and bounded below by two.
#'   The final regime may be as short as one observation.
#' @param lag Number of lagged differences in the preliminary ADF regression.
#'   Use one (the default) for the specification in HLW, or zero. The minimum
#'   window counts usable regression equations and must be at least `3 + lag`.
#' @param join Maximum number of consecutive non-rejections between two
#'   qualifying preliminary runs to treat them as one episode. Default is 3.
#' @param iter Number of Monte Carlo simulations. Default is 999.
#'
#' @details
#' The first step runs the global GSADF test and the BSADF dating procedure.
#' Critical values are simulated from independent Gaussian random walks with
#' the same lag and window rule. This calibration assumes uncorrelated,
#' homoskedastic innovations. Use [set.seed()] for reproducible results.
#'
#' Windows with linearly dependent regressors or zero residual variance
#' are skipped. The function stops if no window yields a test statistic.
#'
#' BSADF can also detect sharp declines. HLW exclude downward episodes in
#' their empirical analysis. Here a run qualifies if the level at its last
#' exceedance is higher than the level just before its first exceedance.
#' This check precedes joining nearby runs. The global test and BSADF
#' profile cover both directions.
#'
#' The second step dates each episode by minimising residual sums of squares
#' over the candidate dates for each model and selecting the model by BIC.
#' Windows end midway between consecutive preliminary episodes, or at the last
#' observation for the final window. After fitting an episode, the next window
#' starts at the fitted return to the unit-root regime. A single preliminary
#' episode is fitted over the full sample.
#'
#' Model 1 is an ongoing explosive regime. Model 2 returns directly to a unit
#' root. Model 3 enters a collapse regime that is still in progress at the end
#' of the sample. Model 4 enters a collapse regime and then returns to a unit
#' root. Only models 2 and 4 are fitted before the final window. The candidate
#' dates require a rise in the price over the explosive phase and a fall over
#' the collapse phase.
#'
#' @return An object of class `bt_bubbleDatesHLW` with:
#' * `episodes`: a data frame with window bounds, selected model, and the
#'   first rows and corresponding times of the explosive regime (`start`),
#'   post-explosive regime (`end`), collapse, and return to a unit root
#'   (`recovery`). In model 2, `end` and `recovery` coincide. In models
#'   3 and 4, `end` and `collapse` coincide. Dates for absent regimes
#'   are NA. `ongoing` indicates an explosive regime at the sample end.
#'   An episode with no admissible fit has an NA model and dates. The next
#'   window then starts at the observation after the preliminary split.
#' * `bic`: the four model scores for each date window. Models not fitted
#'   have NA scores, and models without admissible dates have infinite scores.
#' * `preliminary`: the upward BSADF episodes after joining nearby runs.
#'   The end is the first row strictly below the threshold, or NA if the
#'   sample ends or the statistic becomes unavailable first.
#'   Its duration counts the rows from the start through the last row before
#'   the preliminary end, including any joined gaps.
#' * `profile`: BSADF statistics and critical values by observation.
#' * `GSADF.value`, `GSADF.cr.value`, `is.explosive`: the global test result.
#' * `min.window`, `min.duration`, `trim`, `lag`, `join`, `alpha`,
#'   `iter`: settings used.
#'
#' @references
#' Harvey, D. I., S. J. Leybourne, and E. J. Whitehouse (2020).
#' Date-stamping multiple bubble regimes. Journal of Empirical Finance
#' 58, 226--246. \url{https://doi.org/10.1016/j.jempfin.2020.06.004}.
#'
#' @examples
#' set.seed(42)
#' y <- numeric(101)
#' y[1] <- 40
#' phi <- rep(c(1, 1.08, 0.90, 1), c(30, 20, 15, 35))
#' for (t in seq_along(phi)) y[t + 1] <- phi[t] * y[t] + rnorm(1)
#' bubble.dates.HLW(y, iter = 49)$episodes
#'
#' @seealso [bubble.dates.PSY()], [bubble.dates.NBCN()]
#' @export
bubble.dates.HLW <- function(
  y,
  time = NULL,
  min.window = NULL,
  min.duration = NULL,
  trim = 0.1,
  lag = 1L,
  join = 3L,
  alpha = 0.05,
  iter = 999L
) {
  if (!is.numeric(trim) || is.complex(trim) || length(trim) != 1L ||
      !is.finite(trim) || trim <= 0 || trim >= 0.5) {
    stop("'trim' must be a single number in (0, 0.5).")
  }
  if (!is.numeric(lag) || is.complex(lag) || length(lag) != 1L ||
      !lag %in% c(0L, 1L)) {
    stop("'lag' must be zero or one.")
  }
  if (!is.numeric(join) || is.complex(join) || length(join) != 1L ||
      !is.finite(join) || join < 0 || join > .Machine$integer.max ||
      join != floor(join)) {
    stop("'join' must be a nonnegative integer.")
  }
  N <- length(y)
  lag <- as.integer(lag)
  join <- as.integer(join)
  if (is.null(min.duration)) min.duration <- ceiling(log(N))
  fit <- .psy.date(y, time, min.window, min.duration, alpha, iter, lag)
  y <- as.numeric(y)
  time <- fit$profile$time
  runs <- fit$episodes
  last <- runs$start + runs$duration - 1L
  upward <- y[last] > y[runs$start - 1L]
  preliminary <- .hlw.runs(runs[upward, ], fit$profile, join)
  n <- nrow(preliminary)

  window.end <- rep.int(N, n)
  if (n > 1L) {
    # Split halfway between episodes, rounding down to a sample position.
    ends <- preliminary$start[-n] + preliminary$duration[-n]
    window.end[-n] <- ends + (preliminary$start[-1L] - ends) %/% 2L
  }
  episodes <- data.frame(
    window.start = rep(NA_integer_, n),
    window.end = window.end,
    model = rep(NA_integer_, n),
    start = rep(NA_integer_, n),
    end = rep(NA_integer_, n),
    collapse = rep(NA_integer_, n),
    recovery = rep(NA_integer_, n)
  )
  bic <- matrix(NA_real_, nrow = n, ncol = 4L,
                dimnames = list(NULL, paste0("model", 1:4)))
  left <- 1L
  for (j in seq_len(n)) {
    right <- window.end[j]
    episodes$window.start[j] <- left
    models <- if (j < n) c(2L, 4L) else 1:4
    estimate <- .hlw.fit(y[left:right], trim, models)
    bic[j, ] <- estimate$bic
    episodes$model[j] <- estimate$model
    if (is.na(estimate$model)) {
      # Use the preliminary partition when there is no fitted return.
      left <- right + 1L
      next
    }
    dates <- left - 1L + estimate$breaks
    episodes$start[j] <- dates[["emerge"]]
    episodes$collapse[j] <- dates[["collapse"]]
    episodes$recovery[j] <- dates[["recovery"]]
    episodes$end[j] <- if (estimate$model == 2L) dates[["recovery"]] else dates[["collapse"]]
    left <- dates[["recovery"]]
  }
  episodes$start.time <- time[episodes$start]
  episodes$end.time <- time[episodes$end]
  episodes$collapse.time <- time[episodes$collapse]
  episodes$recovery.time <- time[episodes$recovery]
  episodes$ongoing <- episodes$model == 1L
  fit$episodes <- episodes
  fit$bic <- bic
  fit$preliminary <- preliminary
  fit$trim <- trim
  fit$lag <- lag
  fit$join <- join
  class(fit) <- "bt_bubbleDatesHLW"
  fit
}

# Keep qualifying runs, joining only gaps of observed non-rejections.
.hlw.runs <- function(runs, profile, join) {
  time <- profile$time
  N <- length(time)
  exceeds <- profile$statistic > profile$critical.value
  below <- profile$statistic < profile$critical.value

  # Look for the first strict crossing below the threshold after each run.
  # A missing statistic or the end of the sample leaves the end date unknown.
  stops <- c(which(is.na(below) | below), N + 1L)
  last <- runs$start + runs$duration - 1L
  next.stop <- stops[findInterval(last, stops) + 1L]
  starts <- ends <- integer()
  for (i in seq_len(nrow(runs))) {
    start <- runs$start[i]
    end <- next.stop[i]
    previous <- length(starts)
    if (previous > 0L) {
      last.end <- ends[previous]
      if (start <= last.end) next
      if (start - last.end <= join && isTRUE(all(!exceeds[last.end:(start - 1L)]))) {
        ends[previous] <- end
        next
      }
    }
    starts <- c(starts, start)
    ends <- c(ends, end)
  }
  ongoing <- ends > N
  duration <- ends - starts
  ends[ongoing | is.na(below[ends])] <- NA_integer_
  data.frame(start = starts, end = ends, start.time = time[starts],
             end.time = time[ends], duration = duration, ongoing = ongoing)
}
