#' Date bubbles with abrupt collapses using the KNP procedure
#'
#' Estimate bubble start and collapse dates using the joint search
#' algorithm with omission proposed by Kejriwal, Nguyen and Perron (2025).
#'
#' @inheritParams bubble.dates.PSY
#' @param breaks Positive integer giving the number of regime changes.
#'   Count two per complete bubble and one for a final bubble still in progress.
#' @param trim Minimum regime length as a fraction of the sample, strictly
#'   between zero and one half. Defaults to 0.1.
#'
#' @details
#' The series starts in a unit-root regime. Each bubble has its own AR(1)
#' coefficient and intercept. After a collapse, the series resumes a random
#' walk from a new level. The search omits the change on the collapse date
#' and uses the new level as the lag for the next observation.
#'
#' The number of changes is supplied by the user. For example, use
#' [bubble.dates.PSY()] to identify possible episodes before dating them.
#' The regressions allow any slope, so the fitted dates alone do not
#' establish explosive growth.
#'
#' For `N` observed levels, the first break and the gaps between consecutive
#' breaks must be at least `floor(trim * N)`. The last break is at most
#' `floor((1 - trim) * N)`, following the admissible set in equation (11).
#' Each regime must contain at least two observations. A candidate bubble
#' with a constant lagged level is excluded. Ties are resolved by choosing
#' the earliest last break, then the earliest preceding break, and so on.
#'
#' @return An object of class `bt_bubbleDatesKNP` with:
#' * `episodes`: a data frame with the first row of each bubble (`start`),
#'   the first row after it (`collapse`), their corresponding times
#'   (`start.time`, `collapse.time`) and the estimated AR coefficient
#'   in levels (`delta`). An ongoing bubble has `ongoing = TRUE` and
#'   an NA collapse date.
#' * `break.points`: the last row of each regime before a change, as in
#'   the paper. Add one to obtain the event rows in `episodes`.
#' * `SSR`: the minimised sum of squared residuals with collapse changes omitted.
#' * `breaks`, `trim`: the settings used.
#'
#' @references
#' Kejriwal, M., L. Nguyen, and P. Perron (2025).
#' An Improved Procedure for Retrospectively Dating the Emergence and
#' Collapse of Bubbles. Journal of Time Series Analysis 46, 867--883.
#' \url{https://doi.org/10.1111/jtsa.12810}.
#'
#' @examples
#' set.seed(42)
#' y <- 40 + cumsum(rnorm(100))
#' for (t in 31:50) y[t] <- 1.08 * y[t - 1] + rnorm(1)
#' dates <- seq(as.Date("2000-01-01"), by = "month", length.out = length(y))
#' bubble.dates.KNP(y, time = dates)$episodes
#'
#' @seealso [bubble.dates.PSY()], [bubble.dates.HLW()]
#' @export
bubble.dates.KNP <- function(y, time = NULL, breaks = 2L, trim = 0.1) {
  series <- .bubble.series(y, time)
  y <- series$y
  time <- series$time
  N <- length(y)
  if (!is.numeric(breaks) || length(breaks) != 1L || !is.finite(breaks) ||
      breaks < 1 || breaks != floor(breaks)) {
    stop("'breaks' must be a positive integer.")
  }
  if (!is.numeric(trim) || length(trim) != 1L || !is.finite(trim) ||
      trim <= 0 || trim >= 0.5) {
    stop("'trim' must be a single number in (0, 0.5).")
  }

  # Avoid rounding an integer window down or up due to floating-point error.
  width <- trim * N
  if (abs(width - round(width)) <= .Machine$double.eps * width) width <- round(width)
  h <- max(2L, floor(width))
  last <- max(2L, ceiling(width))
  if (breaks * h + last > N) {
    stop("Too few observations for the requested 'breaks' and 'trim'.")
  }
  breaks <- as.integer(breaks)

  if (all(y == y[1L])) stop("A constant series does not identify bubble dates.")

  # Keep squared changes in range at extreme scales.
  magnitude <- max(abs(y))
  limit <- sqrt(.Machine$double.xmax / N) / 4
  scale <- if (magnitude < sqrt(.Machine$double.xmin)) magnitude else max(1, magnitude / limit)
  y <- y / scale

  fit <- .knp.search(y, breaks, h, last)
  bounds <- c(fit$break.points, N)
  first <- seq.int(1L, breaks, by = 2L)
  start <- bounds[first] + 1L
  end <- bounds[first + 1L]
  collapse <- end + 1L
  collapse[end == N] <- NA_integer_

  # Estimate the AR coefficient in levels on each selected interval.
  delta <- vapply(seq_along(start), function(i) {
    rows <- seq.int(start[i], end[i])
    x <- y[rows - 1L] - y[start[i] - 1L]
    spread <- max(abs(x))
    x <- x / spread
    stats::cov(x, y[rows] - y[start[i]]) / stats::var(x) / spread
  }, numeric(1L))

  ssr <- fit$SSR * scale * scale
  if (!is.finite(ssr) || (ssr == 0 && fit$SSR > 0) || any(!is.finite(delta))) {
    stop("Estimates are outside the numeric range. Rescale 'y' before estimation.")
  }
  episodes <- data.frame(
    start = start, collapse = collapse,
    start.time = time[start], collapse.time = time[collapse],
    delta = delta, ongoing = is.na(collapse), row.names = NULL
  )
  result <- list(episodes = episodes, break.points = fit$break.points,
                 SSR = ssr, breaks = breaks, trim = trim)
  class(result) <- "bt_bubbleDatesKNP"
  result
}


.knp.search <- function(y, breaks, h, last) {
  N <- length(y)
  dy <- diff(y)
  tol <- 32 * .Machine$double.eps

  # Changes shared by all partitions cannot affect the dates. Adding their
  # cost at the end keeps large boundary jumps out of the comparisons.
  fixed <- seq_len(h - 1L)
  if (breaks %% 2L == 0L) fixed <- c(fixed, seq.int(N - last + 1L, N - 1L))
  offset <- sum(dy[fixed]^2)
  dy[fixed] <- 0

  # At each step previous[j] is the best cost through row j. Store the
  # winning split for each endpoint to recover the full set of dates.
  previous <- c(0, cumsum(dy^2))
  split <- matrix(NA_integer_, nrow = N, ncol = breaks)
  for (r in seq_len(breaks)) {
    current <- rep(Inf, N)

    # Reserve the minimum length of each regime still to come.
    upper <- if (r == breaks) N else N - (breaks - r - 1L) * h - last
    width <- if (r == breaks) last else h

    for (j in seq.int(r * h, upper - width)) {
      if (!is.finite(previous[j])) next
      ends <- if (r == breaks) N else seq.int(j + h, upper)

      if (r %% 2L == 1L) {
        # Fit forward so early values retain precision as the bubble grows.
        rows <- seq.int(j, upper - 1L)
        x <- y[rows] - y[j]
        spread <- cummax(abs(x))
        if (all(spread == 0)) next
        # A tiny initial lag difference may vanish when squared.
        if (any(spread > 0 & spread < sqrt(.Machine$double.xmin))) {
          x <- x / max(spread) * (sqrt(.Machine$double.xmax / N) / 4)
        }
        ssr <- .hlw.segment.ssr(x, dy[rows], tol = tol)
        ssr[spread == 0] <- Inf
      } else {
        # After a collapse, omit dy[j] and resume with dy[j + 1].
        ssr <- c(0, cumsum(dy[seq.int(j + 1L, upper - 1L)]^2))
      }

      # Visit splits in order and keep the first one in a tie.
      total <- previous[j] + ssr[ends - j]
      better <- which(total * (1 + tol) < current[ends])
      updated <- ends[better]
      current[updated] <- total[better]
      split[updated, r] <- j
    }
    previous <- current
  }
  if (!is.finite(previous[N])) {
    stop("No admissible partition has an estimable AR coefficient for every bubble.")
  }

  dates <- integer(breaks)
  end <- N
  for (r in rev(seq_len(breaks))) {
    dates[r] <- split[end, r]
    end <- dates[r]
  }
  list(break.points = dates, SSR = previous[N] + offset)
}
