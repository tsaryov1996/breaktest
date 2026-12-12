library(breaktest)

# Direct OLS for each window is independent of the recursive cross-products.
reference.bsadf <- function(y, min.window) {
  vapply(seq.int(min.window + 1L, length(y)), function(end) {
    t.values <- vapply(seq_len(end - min.window), function(start) {
      z <- y[seq.int(start, end)]
      coef(summary(lm(diff(z) ~ head(z, -1L))))[2L, "t value"]
    }, numeric(1L))
    max(t.values)
  }, numeric(1L))
}

set.seed(2026)
y <- ts(cumsum(rnorm(20)), start = c(2020, 3), frequency = 12)
set.seed(140)
fit <- bubble.dates.PSY(y, min.window = 6L, min.duration = 1L, iter = 29L)
set.seed(140)
null.paths <- replicate(29L, reference.bsadf(cumsum(rnorm(length(y))), 6L))
tested <- seq.int(7L, length(y))
stopifnot(
  inherits(fit, "bt_bubbleDatesPSY"),
  identical(fit$profile$time, as.numeric(time(y))),
  all(is.na(fit$profile$statistic[-tested])),
  all(is.na(fit$profile$critical.value[-tested])),
  isTRUE(all.equal(fit$profile$statistic[tested], reference.bsadf(y, 6L))),
  isTRUE(all.equal(fit$profile$critical.value[tested],
                   apply(null.paths, 1L, quantile, probs = 0.95, names = FALSE))),
  identical(fit$GSADF.value, max(fit$profile$statistic[tested])),
  isTRUE(all.equal(fit$GSADF.cr.value, quantile(apply(null.paths, 2L, max), 0.95, names = FALSE))),
  any(fit$profile$statistic[tested] > fit$profile$critical.value[tested]),
  !fit$is.explosive,
  nrow(fit$episodes) == 0L
)

# Two boom periods. The second runs through the final date.
set.seed(42)
y <- numeric(100)
y[1L] <- 40
phi <- rep(c(1, 1.06, 0.90, 1, 1.06), c(30, 20, 10, 19, 20))
for (t in seq_along(phi)) y[t + 1L] <- phi[t] * y[t] + rnorm(1)
dates <- seq(as.Date("2000-01-01"), by = "month", length.out = length(y))
fit <- bubble.dates.PSY(matrix(y, ncol = 1L), time = dates, iter = 199L)
episodes <- fit$episodes
stopifnot(
  fit$is.explosive,
  identical(episodes$start, c(35L, 83L)),
  identical(episodes$end, c(53L, NA_integer_)),
  identical(episodes$duration, c(18L, 18L)),
  identical(episodes$ongoing, c(FALSE, TRUE)),
  identical(episodes$start.time, dates[episodes$start]),
  identical(episodes$end.time, dates[episodes$end])
)

# A run shorter than the minimum duration is dropped. A below-threshold
# observation terminates a run even when it is the last row in the series.
stamped <- breaktest:::.psy.episodes(c(NA, TRUE, FALSE, TRUE, TRUE, FALSE), 1:6, 2L)
stopifnot(
  identical(stamped$start, 4L),
  identical(stamped$end, 6L),
  identical(stamped$duration, 2L),
  identical(stamped$ongoing, FALSE)
)

# Constant leading windows are unavailable. Later endpoints can still be tested.
# At row 11 only the response has changed. Its lag is still constant.
set.seed(2718)
y <- c(rep(3, 10), cumsum(rnorm(14)))
leading <- bubble.dates.PSY(y, min.window = 4L, iter = 9L)
stopifnot(all(is.na(leading$profile$statistic[1:11])),
          all(is.finite(leading$profile$statistic[12:24])))

expect.error <- function(expr, message) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(error, "error"), grepl(message, conditionMessage(error), fixed = TRUE))
}
expect.error(bubble.dates.PSY(y, time = rep(1, length(y))), "strictly increasing")
expect.error(bubble.dates.PSY(y, min.window = length(y)), "'min.window'")
expect.error(bubble.dates.PSY(y, min.duration = 0), "'min.duration'")
expect.error(bubble.dates.PSY(y, alpha = 1), "'alpha'")
expect.error(bubble.dates.PSY(y, iter = 1.5), "'iter'")
expect.error(bubble.dates.PSY(rep(1, 10)), "No PSY window")

# A linear trend has constant increments. A geometric series fits the DF
# regression exactly. Neither has residual variance for a t-statistic.
expect.error(bubble.dates.PSY(1:100), "No PSY window")
expect.error(bubble.dates.PSY(2^(0:49)), "No PSY window")

# A small amount of noise makes an otherwise geometric path estimable.
set.seed(11)
y <- 1.06^(0:49) + rnorm(50, sd = 1e-9)
fit <- bubble.dates.PSY(y, min.window = 13L, iter = 19L)
expected <- reference.bsadf(y, 13L)
observed <- fit$profile$statistic[14:50]
stopifnot(fit$is.explosive, all(abs(observed - expected) < 1e-7 * abs(expected)))
