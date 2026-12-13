library(breaktest)

# Fit the paper's dummy regressions directly for every candidate partition.
reference.hlw <- function(y, trim, models = 1:4) {
  n <- length(y)
  lagged <- head(y, -1L)
  changes <- diff(y)
  rows <- seq.int(2L, n)
  min.regime <- max(2L, floor(trim * n))
  min.collapse <- max(2L, floor(trim * n / 2))
  bic <- rep(NA_real_, 4L)
  dates <- matrix(NA_integer_, 4L, 3L, dimnames = list(NULL, c("emerge", "collapse", "recovery")))

  for (model in models) {
    n.breaks <- c(1L, 2L, 2L, 3L)[model]
    candidates <- combn(seq.int(2L, n - 1L), n.breaks)
    rss <- apply(candidates, 2L, function(cuts) {
      first <- cuts[1L]
      peak <- if (model == 1L) n else cuts[2L]
      bottom <- if (model == 4L) cuts[3L] else n
      if (first < min.regime || y[peak] <= y[first]) return(Inf)
      if (model != 1L && peak - first < min.regime) return(Inf)
      if (model %in% 3:4 && y[peak] <= y[bottom]) return(Inf)
      if (model == 4L && bottom - peak < min.collapse) return(Inf)

      explosive <- as.numeric(rows > first & rows <= peak)
      x <- cbind(explosive, explosive * lagged)
      if (model %in% 3:4) {
        collapse <- as.numeric(rows > peak & rows <= bottom)
        x <- cbind(x, collapse, collapse * lagged)
      }
      sum(lm.fit(x, changes)$residuals^2)
    })
    best <- which.min(rss)
    bic[model] <- n * log(rss[best] / n) + c(3, 4, 6, 7)[model] * log(n)
    if (!is.finite(rss[best])) next
    fitted <- candidates[, best] + 1L
    dates[model, 1L] <- fitted[1L]
    if (model %in% 3:4) dates[model, 2L] <- fitted[2L]
    if (model == 2L) dates[model, 3L] <- fitted[2L]
    if (model == 4L) dates[model, 3L] <- fitted[3L]
  }
  model <- which.min(bic)
  list(model = model, breaks = dates[model, ], bic = bic)
}

# Four different ends of an otherwise identical expansion.
set.seed(224)
roots <- list(
  rep(c(1, 1.24), c(8, 10)),
  rep(c(1, 1.24, 1), c(8, 10, 8)),
  rep(c(1, 1.24, 0.62), c(8, 10, 5)),
  rep(c(1, 1.24, 0.62, 1), c(8, 10, 5, 8))
)
noise <- rnorm(max(lengths(roots)), sd = 0.2)
for (model in seq_along(roots)) {
  phi <- roots[[model]]
  y <- numeric(length(phi) + 1L)
  y[1L] <- 10
  for (i in seq_along(phi)) y[i + 1L] <- phi[i] * y[i] + noise[i]
  expected <- reference.hlw(y, trim = 0.15)
  fit <- breaktest:::.hlw.fit(y, trim = 0.15, models = 1:4)
  stopifnot(
    expected$model == model,
    fit$model == model,
    identical(fit$breaks, expected$breaks),
    isTRUE(all.equal(unname(fit$bic), expected$bic))
  )
}

# The only Model 4 partition ends with one unit-root change.
fit <- breaktest:::.hlw.fit(c(10, 11, 12, 16, 13, 12, 13), trim = 0.1, models = 4L)
stopifnot(
  fit$model == 4L,
  identical(fit$breaks, c(emerge = 3L, collapse = 5L, recovery = 7L)),
  isTRUE(all.equal(unname(fit$bic[4L]), 7 * log(2)))
)

# Each ADF(1) window drops its first change and uses it as the first lag.
reference.bsadf <- function(y, min.window) {
  vapply(seq.int(min.window + 2L, length(y)), function(end) {
    t.values <- vapply(seq_len(end - min.window - 1L), function(start) {
      levels <- y[start:end]
      changes <- diff(levels)
      fit <- lm(tail(changes, -1L) ~ levels[2:length(changes)] + head(changes, -1L))
      coef(summary(fit))[2L, "t value"]
    }, numeric(1L))
    max(t.values)
  }, numeric(1L))
}

set.seed(2026)
y <- cumsum(rnorm(21))
set.seed(140)
fit <- bubble.dates.HLW(y, min.window = 6L, iter = 29L)
set.seed(140)
null.paths <- replicate(29L, reference.bsadf(cumsum(rnorm(length(y))), 6L))
tested <- 8:21
stopifnot(
  inherits(fit, "bt_bubbleDatesHLW"),
  !fit$is.explosive,
  nrow(fit$episodes) == 0L,
  all(is.na(fit$profile$statistic[-tested])),
  isTRUE(all.equal(fit$profile$statistic[tested], reference.bsadf(y, 6L))),
  isTRUE(all.equal(fit$profile$critical.value[tested],
                   apply(null.paths, 1L, quantile, probs = 0.95, names = FALSE))),
  isTRUE(all.equal(fit$GSADF.cr.value, quantile(apply(null.paths, 2L, max), 0.95, names = FALSE)))
)

# A deterministic change trend has zero residual variance under ADF(1).
stopifnot(all(is.na(breaktest:::.psy.bsadf(cumsum(0:30), 7L, lag = 1L))))

# Join a three-row gap, keep a four-row gap, and end only below the threshold.
profile <- data.frame(
  time = 1:19,
  statistic = rep(c(2, 0, 2, 0, 2, 1, 0), c(3, 3, 3, 4, 3, 2, 1)),
  critical.value = 1
)
runs <- breaktest:::.hlw.runs(profile, TRUE, min.duration = 3L, join = 3L)
stopifnot(
  identical(runs$start, c(1L, 14L)),
  identical(runs$end, c(10L, 19L))
)

# The first bubble collapses and recovers. The second runs to the sample end.
set.seed(42)
phi <- rep(c(1, 1.06, 0.90, 1, 1.06), c(30, 20, 10, 19, 20))
y <- numeric(100)
y[1L] <- 40
for (i in seq_along(phi)) y[i + 1L] <- phi[i] * y[i] + rnorm(1)
dates <- seq(as.Date("2000-01-01"), by = "month", length.out = length(y))
fit <- bubble.dates.HLW(y, time = dates, min.duration = 5L, iter = 199L, lag = 0L)
episodes <- fit$episodes
stopifnot(
  fit$is.explosive,
  identical(fit$preliminary$start, c(35L, 83L)),
  identical(fit$preliminary$end, c(53L, NA_integer_)),
  identical(episodes$model, c(4L, 1L)),
  identical(episodes$window.start, c(1L, 62L)),
  identical(episodes$window.end, c(68L, 100L)),
  identical(episodes$start, c(32L, 81L)),
  identical(episodes$collapse, c(52L, NA_integer_)),
  identical(episodes$recovery, c(62L, NA_integer_)),
  identical(episodes$ongoing, c(FALSE, TRUE)),
  identical(episodes$start.time, dates[episodes$start]),
  identical(episodes$collapse.time, dates[episodes$collapse]),
  identical(episodes$recovery.time, dates[episodes$recovery])
)
