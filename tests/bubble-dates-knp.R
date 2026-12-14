library(breaktest)

# Evaluate (11) in levels for every admissible partition of a short series.
reference.knp <- function(y, breaks, trim) {
  n <- length(y)
  h <- max(2L, floor(trim * n))
  last <- min(n - 2L, floor((1 - trim) * n))
  candidates <- combn(seq.int(h, last), breaks)
  best <- list(SSR = Inf)
  for (i in seq_len(ncol(candidates))) {
    cuts <- candidates[, i]
    if (any(diff(cuts) < h)) next
    bounds <- c(0L, cuts, n)
    ssr <- 0
    delta <- numeric()
    for (j in seq_len(breaks + 1L)) {
      rows <- seq.int(bounds[j] + 1L, bounds[j + 1L])
      if (j %% 2L == 1L) {
        # Only differences within the unit-root regime count.
        ssr <- ssr + sum(diff(y[rows])^2)
      } else {
        fit <- lm.fit(cbind(1, y[rows - 1L]), y[rows])
        if (fit$rank < 2L) {
          ssr <- Inf
          break
        }
        ssr <- ssr + sum(fit$residuals^2)
        delta <- c(delta, fit$coefficients[2L])
      }
    }
    if (ssr < best$SSR) best <- list(SSR = ssr, cuts = cuts, delta = unname(delta))
  }
  best
}

set.seed(224)
y <- cumsum(rnorm(21))
for (m in 1:4) {
  expected <- reference.knp(y, m, trim = 0.16)
  fit <- bubble.dates.KNP(y, breaks = m, trim = 0.16)
  stopifnot(
    inherits(fit, "bt_bubbleDatesKNP"),
    identical(fit$break.points, expected$cuts),
    isTRUE(all.equal(fit$SSR, expected$SSR)),
    isTRUE(all.equal(fit$episodes$delta, expected$delta))
  )
}

# With six rows there is one partition. Count the changes 3 -> 4 and
# -100 -> -97, fit the doubling exactly, and omit only 16 -> -100.
fit <- bubble.dates.KNP(c(3, 4, 8, 16, -100, -97))
stopifnot(
  identical(fit$break.points, c(2L, 4L)),
  fit$SSR == 10, fit$episodes$delta == 2,
  fit$episodes$start == 3L, fit$episodes$collapse == 5L
)

# Two abrupt collapses. Cut the series short to leave the last bubble open.
y <- c(1, 1, 1, 1, 2, 4, 8, 16, 1, 1, 1, 1, 3, 9, 27, 81, 1, 1, 1, 1)
dates <- seq(as.Date("2000-01-01"), by = "month", length.out = length(y))
fit <- bubble.dates.KNP(matrix(y), time = dates, breaks = 4L)
episodes <- fit$episodes
stopifnot(
  identical(fit$break.points, c(4L, 8L, 12L, 16L)),
  identical(episodes$start, c(5L, 13L)),
  identical(episodes$collapse, c(9L, 17L)),
  identical(episodes$start.time, dates[episodes$start]),
  identical(episodes$collapse.time, dates[episodes$collapse]),
  isTRUE(all.equal(episodes$delta, c(2, 3))),
  !any(episodes$ongoing),
  fit$SSR == 0,
  identical(bubble.dates.KNP(y + 1e12, dates, breaks = 4L), fit)
)
short <- ts(y[1:16], start = 2000, frequency = 12)
ongoing <- bubble.dates.KNP(short, breaks = 3L)$episodes
stopifnot(
  identical(ongoing$start, episodes$start),
  identical(ongoing$collapse, c(9L, NA_integer_)),
  identical(ongoing$start.time, as.numeric(time(short))[ongoing$start]),
  identical(ongoing$collapse.time, as.numeric(time(short))[ongoing$collapse]),
  identical(ongoing$ongoing, c(FALSE, TRUE))
)

# Time labels may have duplicate names, even when their values are unique.
labels <- setNames(dates[1:16], rep("month", 16))
dated <- bubble.dates.KNP(short, time = labels, breaks = 3L)$episodes
stopifnot(identical(dated$collapse.time, dates[c(9L, NA_integer_)]))

# The first break can be at floor(trim * N), the last at floor((1 - trim) * N).
stopifnot(
  identical(bubble.dates.KNP(1:14, trim = 0.2)$break.points, c(2L, 11L)),
  identical(bubble.dates.KNP(1:100, trim = 0.29)$break.points, c(29L, 71L)),
  identical(bubble.dates.KNP(1:100, trim = 0.14)$break.points, c(14L, 86L))
)

# Two partitions have the same minimum. Scaling the data must preserve the tie.
y <- c(12, 11, 12, 9, 10, 11, 8, 11, 11, 10)
stopifnot(
  identical(bubble.dates.KNP(y)$break.points, c(3L, 7L)),
  identical(bubble.dates.KNP(3 * y)$break.points, c(3L, 7L))
)

# The two possible ends both fit exactly, including after a change of units.
y <- c(0, 0, 625, 750, 775, 780, 781, 781, 781)
for (scale in c(1, 3)) {
  fit <- bubble.dates.KNP(scale * y)
  stopifnot(identical(fit$break.points, c(2L, 6L)), fit$SSR == 0)
}

# Growth spans enough orders of magnitude to lose the first few changes
# if the regression is centred on the peak.
y <- c(rep(1, 10), 4^(1:30), rep(1, 10))
fit <- bubble.dates.KNP(y)
stopifnot(
  identical(fit$break.points, c(10L, 40L)), fit$SSR == 0,
  isTRUE(all.equal(fit$episodes$delta, 4))
)

# Large changes common to every partition must not hide differences in cost.
stopifnot(
  identical(bubble.dates.KNP(c(1e8, 0:8))$break.points, c(2L, 8L)),
  identical(bubble.dates.KNP(c(0:8, 1e8))$break.points, c(2L, 8L)),
  isTRUE(all.equal(bubble.dates.KNP(c(0, 1, 2, 3, 1e200, 1e200))$SSR, 1))
)

# A small but nonzero spread in the lag still identifies the slope.
fit <- bubble.dates.KNP(c(0, 0, 1e-162, 1, 2, 1))
stopifnot(fit$SSR == 1, isTRUE(all.equal(fit$episodes$delta, 1e162)))
fit <- bubble.dates.KNP(c(0, 0.5, 0, 1e-162, 1), breaks = 1L)
stopifnot(fit$break.points == 3L, fit$SSR == 0.5)

# The first two lags nearly coincide, but the three-point regression has a finite SSR.
fit <- bubble.dates.KNP(c(0, 0, 0, 1e-155, 1, 2, 0, 0, 0), trim = 1 / 3)
stopifnot(isTRUE(all.equal(fit$SSR, 0.5)))

y <- 1:10
fails <- function(...) inherits(try(bubble.dates.KNP(...), silent = TRUE), "try-error")
stopifnot(
  fails(c(1, 1, 1, 2, 3, 4)), fails(rep(2, 10)), fails(c(y, NA)),
  fails(cbind(y, y)), fails(y, time = rev(seq_along(y))),
  fails(y, breaks = 0), fails(y, breaks = 1.5), fails(y, breaks = 1:2),
  fails(y, breaks = 5L), fails(y, trim = 0), fails(y, trim = 0.5),
  fails(y, trim = NA_real_), fails(y, trim = 0.4)
)
