#' Date multiple explosive episodes with the PSY procedure
#'
#' Apply the right-tailed GSADF test and date episodes using the backward SADF
#' (BSADF) sequence of Phillips, Shi and Yu (2015).
#'
#' @param y A finite numeric vector, univariate `ts`, or one-column numeric
#'   matrix with at least four observations in chronological order.
#' @param time Optional strictly increasing numeric, Date or POSIXct vector,
#'   with one value per observation. Defaults to the time index of a `ts`
#'   or to row numbers. Dates label observations; all windows use row counts.
#' @param min.window Minimum number of regression equations in a window.
#'   The first tested endpoint is row `min.window + lag + 1`. The default
#'   uses `floor((0.01 + 1.8 / sqrt(N)) * N)` equations for `N` levels.
#'   With the sieve bootstrap the default counts levels instead, matching
#'   [uroot.GSADF()]. An explicit `min.window` always counts equations.
#' @param min.duration Minimum number of consecutive threshold exceedances
#'   to report an episode. Defaults to `round(log(N))`.
#' @param alpha Significance level in (0, 1). Default is 0.05.
#' @param iter Number of simulations. Use [set.seed()] before
#'   calling the function to reproduce the simulated critical values.
#' @param lag Number of lagged changes. Defaults to zero, or to BIC selection
#'   with the sieve bootstrap.
#' @param boot.type Calibration for both global and endpoint critical values.
#'   Use `"mc"` for Gaussian random walks (default), `"sieve"` for serially
#'   correlated changes or `"wild"` for changes with time-varying variance.
#' @param max.lag Upper bound for BIC selection when `boot.type = "sieve"`
#'   and `lag = NULL`. See [uroot.GSADF()].
#'
#' @details
#' Each window fits a regression of first differences on an intercept and
#' the lagged level, with optional lagged changes. BSADF is the maximum
#' right-tailed t-statistic over the windows ending at a given observation.
#' GSADF is its maximum over all tested endpoints. Windows with unidentified
#' coefficients or numerically zero residual variance are omitted. An
#' endpoint with no usable windows has an NA statistic.
#'
#' Each simulation supplies a global maximum and a BSADF statistic for
#' each tested endpoint. The sieve bootstrap fits one AR model to the full
#' sample and holds the lag fixed across windows and draws. Bootstrap
#' thresholds use the available statistics at each endpoint.
#' An episode is reported only if the global test
#' rejects and its run of strict BSADF exceedances is long enough.
#'
#' `start` is the first row above the threshold, and `end` is the first row
#' at or below it after the run. `duration` counts the rows above the threshold.
#' An episode reaching the last observation is marked `ongoing` and has an
#' NA end. If the endpoint after a run is untestable, its end is also NA.
#' An episode describes explosive dynamics in the supplied series.
#'
#' @return An object of class `bt_bubbleDatesPSY` containing:
#' * `episodes`: a data frame with `start`, `end`, `start.time`, `end.time`,
#'   `duration`, and `ongoing`. It has zero rows when no episode is reported.
#' * `profile`: a data frame with `row`, `time`, `statistic` (BSADF), and
#'   `critical.value`. Untested rows are retained with NA entries.
#' * `GSADF.value`, `GSADF.cr.value`, `is.explosive`: the global statistic,
#'   its critical value, and the decision.
#' * `min.window`, `min.duration`, `alpha`, `iter`, `lag`, `boot.type`: the settings used.
#'
#' @references
#' Phillips, P. C. B., S. Shi, and J. Yu (2015).
#' Testing for Multiple Bubbles: Historical Episodes of Exuberance and
#' Collapse in the S&P 500. International Economic Review 56, 1043--1078.
#' \url{https://doi.org/10.1111/iere.12132}.
#'
#' @examples
#' set.seed(42)
#' y <- numeric(100)
#' y[1] <- 40
#' phi <- rep(c(1, 1.06, 0.90, 1, 1.06), c(30, 20, 10, 19, 20))
#' for (t in seq_along(phi)) y[t + 1] <- phi[t] * y[t] + rnorm(1)
#' dates <- seq(as.Date("2000-01-01"), by = "month", length.out = length(y))
#' fit <- bubble.dates.PSY(y, time = dates, iter = 199)
#' fit$episodes
#'
#' @export
bubble.dates.PSY <- function(
  y,
  time = NULL,
  min.window = NULL,
  min.duration = NULL,
  alpha = 0.05,
  iter = 999L,
  lag = NULL,
  boot.type = c("mc", "sieve", "wild"),
  max.lag = NULL
) {
  .psy.date(y, time, min.window, min.duration, alpha, iter, lag,
            match.arg(boot.type), max.lag)
}

.psy.date <- function(y, time, min.window, min.duration, alpha, iter, lag,
                      boot.type = "mc", max.lag = NULL) {
  series <- .bubble.series(y, time)
  y <- series$y
  time <- series$time
  N <- length(y)

  is.scalar <- function(x) {
    is.numeric(x) && !is.complex(x) && length(x) == 1L && is.finite(x)
  }
  is.count <- function(x, lower, upper) {
    is.scalar(x) && x >= lower && x <= upper && x == floor(x)
  }

  # PSY counts equations. The sieve's default window counts levels, as in GSADF.
  sieve <- boot.type == "sieve"
  default <- floor((0.01 + 1.8 / sqrt(N)) * N)
  if (is.null(min.window) && sieve) {
    if (default < 4L) stop("Specify a longer 'min.window' for the sieve bootstrap.")
    lag <- .sadf.lag(y, lag, max.lag, floor((default - 4L) / 2), sieve)
    min.window <- default - lag - 1L
  } else {
    if (is.null(min.window)) min.window <- default
    if (!is.count(min.window, 3L, N - 1L)) {
      stop("'min.window' must be an integer between 3 and length(y) - 1.")
    }
    limit <- min(min.window - 3L, N - min.window - 1L)
    lag <- .sadf.lag(y, lag, max.lag, limit, sieve)
  }
  if (is.null(min.duration)) min.duration <- round(log(N))
  if (!is.count(min.duration, 1L, N)) {
    stop("'min.duration' must be an integer between 1 and length(y).")
  }
  if (!is.scalar(alpha) || alpha <= 0 || alpha >= 1) {
    stop("'alpha' must be a single number in (0, 1).")
  }
  if (!is.count(iter, 1L, .Machine$integer.max)) {
    stop("'iter' must be a positive integer.")
  }

  min.window <- as.integer(min.window)
  min.duration <- as.integer(min.duration)
  iter <- as.integer(iter)
  if (boot.type == "mc" && lag <= 1L) {
    statistic <- function(z) .psy.bsadf(z, min.window, lag)
  } else {
    grid <- .sadf.grid(N, min.window + lag + 1L, lag, const = TRUE,
                       generalized = TRUE, intercept = TRUE)
    by.end <- split(seq_along(grid$end), grid$end)
    statistic <- function(z) {
      values <- .sadf.windows(z, grid)
      vapply(by.end, function(i) {
        window <- values[i]
        if (all(is.na(window))) NA_real_ else max(window, na.rm = TRUE)
      }, numeric(1L), USE.NAMES = FALSE)
    }
  }
  bsadf <- statistic(y)
  if (all(is.na(bsadf))) {
    stop("No PSY window has an estimable ADF statistic.")
  }

  generate <- .sadf.generator(y, lag, TRUE, boot.type)
  simulated <- .sadf.draws(generate, statistic, iter, length(bsadf))
  critical <- function(values) {
    if (boot.type == "mc") {
      return(quantile(values, 1 - alpha, names = FALSE, na.rm = TRUE))
    }
    .sadf.critical(values, alpha)
  }
  bsadf.critical <- apply(simulated, 1L, critical)
  gsadf.critical <- critical(apply(simulated, 2L, max, na.rm = TRUE))
  gsadf <- max(bsadf, na.rm = TRUE)
  is.explosive <- gsadf > gsadf.critical

  profile <- data.frame(
    row = seq_len(N),
    time = time,
    statistic = c(rep(NA_real_, min.window + lag), bsadf),
    critical.value = c(rep(NA_real_, min.window + lag), bsadf.critical)
  )
  exceeds <- profile$statistic > profile$critical.value
  episodes <- .psy.episodes(exceeds & is.explosive, time, min.duration)

  result <- list(
    episodes = episodes,
    profile = profile,
    GSADF.value = gsadf,
    GSADF.cr.value = gsadf.critical,
    is.explosive = is.explosive,
    min.window = min.window,
    min.duration = min.duration,
    alpha = alpha,
    iter = iter,
    lag = lag,
    boot.type = boot.type
  )
  class(result) <- "bt_bubbleDatesPSY"
  result
}

# Keep the regression sums for each window start and update them as the end moves.
.psy.bsadf <- function(y, min.window, lag = 0L) {
  # Translation and scaling leave the slope t-statistic unchanged.
  centered <- y - y[1L]
  if (any(!is.finite(centered))) centered <- y / max(abs(y))
  scale <- max(abs(centered))
  n.equations <- length(y) - 1L - lag
  n.endpoints <- n.equations - min.window + 1L
  bsadf <- rep(NA_real_, n.endpoints)
  if (scale == 0) return(bsadf)

  levels <- centered / scale
  # Differencing after rescaling can turn constant increments into roundoff noise.
  changes <- diff(y)
  if (any(!is.finite(changes))) changes <- diff(y / 2)
  changes <- changes / max(abs(changes))
  if (lag == 1L) {
    lag.change <- changes[seq_len(n.equations)]
    levels <- levels[-1L]
    changes <- changes[-1L]
    mean.lag <- ss.lag <- cross.level <- cross.change <- numeric(n.endpoints)
  }
  mean.level <- mean.change <- numeric(n.endpoints)
  ss.level <- ss.change <- cross <- numeric(n.endpoints)
  for (last.eq in seq_len(n.equations)) {
    starts <- seq_len(min(last.eq, n.endpoints))
    width <- last.eq - starts + 1L
    level.diff <- levels[last.eq] - mean.level[starts]
    change.diff <- changes[last.eq] - mean.change[starts]
    weight <- (width - 1L) / width
    mean.level[starts] <- mean.level[starts] + level.diff / width
    mean.change[starts] <- mean.change[starts] + change.diff / width
    ss.level[starts] <- ss.level[starts] + weight * level.diff^2
    ss.change[starts] <- ss.change[starts] + weight * change.diff^2
    cross[starts] <- cross[starts] + weight * level.diff * change.diff
    if (lag == 1L) {
      lag.diff <- lag.change[last.eq] - mean.lag[starts]
      mean.lag[starts] <- mean.lag[starts] + lag.diff / width
      ss.lag[starts] <- ss.lag[starts] + weight * lag.diff^2
      cross.level[starts] <- cross.level[starts] + weight * lag.diff * level.diff
      cross.change[starts] <- cross.change[starts] + weight * lag.diff * change.diff
    }

    if (last.eq < min.window) next
    endpoint <- last.eq - min.window + 1L
    candidates <- seq_len(endpoint)
    candidates <- candidates[ss.level[candidates] > 0 & ss.change[candidates] > 0]
    xx <- ss.level[candidates]
    yy <- ss.change[candidates]
    xy <- cross[candidates]
    if (lag == 1L) {
      # Remove the projection on the lagged change before computing the slope t.
      norm.lag <- sqrt(ss.lag[candidates])
      xz <- cross.level[candidates] / norm.lag
      yz <- cross.change[candidates] / norm.lag
      xx <- xx - xz^2
      yy <- yy - yz^2
      xy <- xy - xz * yz
    }
    # Convert the partial correlation to the t-statistic for the lagged level.
    corr <- xy / sqrt(pmax(xx, 0)) / sqrt(pmax(yy, 0))
    residual.share <- 1 - corr^2
    df <- last.eq - candidates - 1L - lag
    tolerance <- sqrt(.Machine$double.eps)
    regular <- is.finite(residual.share) & residual.share > tolerance &
      xx > tolerance * ss.level[candidates] & yy > tolerance * ss.change[candidates]
    t.values <- rep(NA_real_, length(candidates))
    t.values[regular] <- corr[regular] * sqrt(df[regular] / residual.share[regular])
    # Near a perfect fit, subtracting r^2 from 1 loses the residual variance.
    for (i in which(!regular)) {
      rows <- seq.int(candidates[i], last.eq)
      z <- if (lag == 1L) lag.change[rows] else NULL
      t.values[i] <- .psy.slope.t(levels[rows], changes[rows], z)
    }
    if (any(is.finite(t.values))) bsadf[endpoint] <- max(t.values, na.rm = TRUE)
  }
  bsadf
}

.psy.slope.t <- function(x, dy, z = NULL) {
  x <- x - mean(x)
  dy <- dy - mean(dy)
  change.norm <- sqrt(sum(dy^2))
  if (!is.null(z)) {
    z <- z - mean(z)
    z.norm <- sqrt(sum(z^2))
    if (z.norm == 0) return(NA_real_)
    z <- z / z.norm
    x.resid <- x - sum(x * z) * z
    # On a geometric path the lagged change is proportional to the level.
    if (sqrt(sum(x.resid^2)) <= sqrt(.Machine$double.eps) * sqrt(sum(x^2))) {
      return(NA_real_)
    }
    x <- x.resid
    dy <- dy - sum(dy * z) * z
  }
  x.norm <- sqrt(sum(x^2))
  if (x.norm == 0) return(NA_real_)
  x <- x / x.norm
  slope <- sum(x * dy)
  residual.norm <- sqrt(sum((dy - slope * x)^2))
  if (residual.norm <= 32 * .Machine$double.eps * change.norm) return(NA_real_)
  n.coef <- if (is.null(z)) 2L else 3L
  slope * sqrt(length(x) - n.coef) / residual.norm
}

.psy.episodes <- function(exceeds, time, min.duration) {
  runs <- rle(!is.na(exceeds) & exceeds)
  keep <- runs$values & runs$lengths >= min.duration
  duration <- runs$lengths[keep]
  last.above <- cumsum(runs$lengths)[keep]
  start <- last.above - duration + 1L
  ongoing <- last.above == length(time)
  # The run ends on the first observation at or below the threshold.
  end <- last.above + 1L
  end[ongoing | is.na(exceeds[end])] <- NA_integer_

  data.frame(
    start = start,
    end = end,
    start.time = time[start],
    end.time = time[end],
    duration = duration,
    ongoing = ongoing
  )
}
