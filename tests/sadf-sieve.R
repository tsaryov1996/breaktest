library(breaktest)

# Ordinary and wild tests retain the window convention of uroot.ADF().
set.seed(441)
y <- as.numeric(cumsum(arima.sim(list(ar = c(0.55, -0.4)), n = 48)))
for (constant in c(TRUE, FALSE)) {
  z <- if (constant) y else y - y[1L]
  for (p in 0:2) {
    expected <- unlist(lapply(1:13, function(i) {
      vapply((i + 35L):48, function(j) {
        uroot.ADF(z[i:j], const = constant, max.lag = p)$t.alpha
      }, numeric(1L))
    }))
    sadf <- uroot.SADF(y, trim = 0.75, const = constant, lag = p)
    gsadf <- uroot.GSADF(y, trim = 0.75, const = constant, lag = p)
    stopifnot(
      isTRUE(all.equal(sadf$t.values, expected[1:13])),
      isTRUE(all.equal(gsadf$t.values, expected)),
      is.null(gsadf$p.value)
    )
  }
}

# Select on common rows, then refit with every equation available for that lag.
adf <- function(z, p, omit = p) {
  dy <- diff(z)
  rows <- seq.int(omit + 1L, length(dy))
  x <- cbind(1, z[rows])
  for (k in seq_len(p)) x <- cbind(x, dy[rows - k])
  lm.fit(x, dy[rows])
}
bic <- vapply(0:4, function(k) {
  fit <- adf(y, k, omit = 4L)
  n <- length(fit$residuals)
  log(mean(fit$residuals^2)) + (k + 2L) * log(n) / n
}, numeric(1L))
p <- which.min(bic) - 1L
fit <- adf(y, p)
stopifnot(p == 2L)

# Direct ADF regressions with an intercept, using all windows of 36+ levels.
adf.t <- function(z, lag) {
  model <- adf(z, lag)
  variance <- sum(model$residuals^2) / model$df.residual
  se <- sqrt(variance * chol2inv(qr.R(model$qr))[2L, 2L])
  model$coefficients[[2L]] / se
}
reference <- function(z) {
  values <- matrix(NA_real_, 13L, 13L)
  for (i in 1:13) {
    for (j in i:13) {
      values[i, j] <- adf.t(z[i:(j + 35L)], p)
    }
  }
  values
}

# Simulate the recursion independently of stats::filter().
set.seed(17)
draws <- replicate(19L, {
  errors <- fit$residuals - mean(fit$residuals)
  shocks <- sample(errors, 2000L + length(y), replace = TRUE)
  u <- rep(0, length(shocks) + 2L)
  for (t in seq_along(shocks)) {
    u[t + 2L] <- shocks[t] + fit$coefficients[3L] * u[t + 1L] + fit$coefficients[4L] * u[t]
  }
  reference(cumsum(tail(u, length(y))))
})

set.seed(17)
g <- uroot.GSADF(y, trim = 0.75, boot.type = "sieve", boot.iter = 19L, max.lag = 4L)
set.seed(17)
s <- uroot.SADF(y, trim = 0.75, boot.type = "sieve", boot.iter = 19L, lag = p)
observed <- reference(y)
maxima <- apply(draws, 3L, max, na.rm = TRUE)
stopifnot(
  identical(g$lag, p), is.null(g$p.value),
  isTRUE(all.equal(g$t.values, as.numeric(na.omit(as.vector(t(observed)))))),
  isTRUE(all.equal(s$t.values, observed[1L, ])),
  isTRUE(all.equal(g$GSADF.bootstrap.values, maxima)),
  isTRUE(all.equal(s$SADF.bootstrap.values, apply(draws[1L, , ], 2L, max))),
  isTRUE(all.equal(g$GSADF.cr.value, sort(maxima)[19L])),
  g$is.explosive == (g$GSADF.value > g$GSADF.cr.value),
  g$boot.p.value == mean(maxima >= g$GSADF.value)
)
set.seed(17)
deferred <- uroot.GSADF(y, trim = 0.75, boot.type = "sieve", boot.p = FALSE, max.lag = 4L)
stopifnot(is.null(deferred$boot.p.value), bootstrap(deferred, 19L) == g$boot.p.value)

# At lag zero the sieve simply resamples centred ADF residuals.
z <- y - y[1L]
fit <- lm.fit(cbind(z[-length(z)]), diff(z))
errors <- fit$residuals - mean(fit$residuals)
set.seed(94)
expected <- replicate(10L, {
  path <- cumsum(sample(errors, length(y), replace = TRUE))
  uroot.SADF(path, const = FALSE, add.p.value = FALSE)$SADF.value
})
set.seed(94)
zero <- uroot.SADF(y, const = FALSE, boot.type = "sieve", max.lag = 0L,
                   boot.iter = 10L, alpha = 0.8)
stopifnot(
  zero$lag == 0L,
  isTRUE(all.equal(zero$SADF.bootstrap.values, expected)),
  isTRUE(all.equal(zero$SADF.cr.value, sort(expected)[3L]))
)

# Match the level grid with 36 - 1 - 2 usable equations.
set.seed(17)
psy <- bubble.dates.PSY(y, min.window = 33L, iter = 19L, lag = p, boot.type = "sieve")
set.seed(17)
hlw <- bubble.dates.HLW(y, min.window = 33L, iter = 19L, lag = p, boot.type = "sieve")
stopifnot(
  identical(psy$profile, hlw$profile),
  identical(psy$GSADF.cr.value, g$GSADF.cr.value),
  all(is.na(psy$profile$statistic[1:35])),
  isTRUE(all.equal(psy$profile$statistic[36:48], apply(observed, 2L, max, na.rm = TRUE))),
  isTRUE(all.equal(psy$profile$critical.value[36:48], apply(draws, 2L, max, na.rm = TRUE)))
)

# One multiplier per change. Previously saved objects have no lag or boot.type.
set.seed(20)
wild <- uroot.SADF(y, boot.p = TRUE, boot.iter = 9L)
set.seed(20)
expected <- replicate(9L, {
  z <- c(0, cumsum(diff(y) * rnorm(length(y) - 1L)))
  uroot.SADF(z, add.p.value = FALSE)$SADF.value
})
old <- wild[c("y", "trim", "const", "t.values", "SADF.value")]
class(old) <- "bt_SADF"
set.seed(20)
stopifnot(
  is.finite(wild$p.value), identical(wild$SADF.bootstrap.values, expected),
  bootstrap(old, 9L) == wild$boot.p.value
)

# Time-transformed tests inherit the ordinary SADF bootstrap.
set.seed(97)
plain <- uroot.SADF(y, const = FALSE, boot.p = TRUE, boot.iter = 9L)
for (fit in list(uroot.STADF(y), uroot.GSTADF(y))) {
  set.seed(97)
  stopifnot(bootstrap(fit, 9L) == plain$boot.p.value)
}

# Subtracting the first level can exceed the range of an integer.
large <- c(-2000000000L, 1000000000L, 400000000L, 1000000000L, 0L, 10L, 7L, 2L)
fit <- uroot.GSADF(large, const = FALSE, boot.type = "sieve", lag = 0L, boot.iter = 9L)
stopifnot(identical(fit$y, large + 2e9), is.finite(fit$boot.p.value))

# PSY also uses an intercept when calibrated with wild draws.
set.seed(8)
psy <- bubble.dates.PSY(y, min.window = 46L, iter = 9L, lag = 1L, boot.type = "wild")
set.seed(8)
expected <- replicate(9L, adf.t(c(0, cumsum(diff(y) * rnorm(47L))), 1L))
full <- uroot.GSADF(y, trim = 1, lag = 1L, boot.type = "sieve", boot.p = FALSE)
set.seed(8)
stopifnot(
  isTRUE(all.equal(psy$GSADF.value, adf.t(y, 1L))),
  isTRUE(all.equal(psy$GSADF.cr.value, max(expected))),
  bootstrap(full, 9L, boot.type = "wild") == mean(expected > psy$GSADF.value)
)

# A slow geometric trend leaves rounding errors when taking differences.
z <- c(1.0001^(1:40), y)
g <- uroot.GSADF(z, trim = 0.25, lag = 0L, boot.type = "sieve", boot.p = FALSE)
stopifnot(all(is.na(g$t.values[1:19])), is.finite(g$GSADF.value))

fails <- function(...) inherits(try(uroot.GSADF(...), silent = TRUE), "try-error")
unit.root <- c(2, 1, 2, 2, 0, -2, -1, 2)
unstable <- c(-0.2, 1.6, 0.8, 0.4, -0.7, -0.2, -0.6, 0.6, 0.5, 1.1, 0.1, -0.1, -0.9)
stopifnot(
  fails(y, lag = -1), fails(y, lag = 0.5), fails(y, trim = 0.1, lag = 2L),
  fails(y, boot.type = "sieve", lag = 1L, max.lag = 2L),
  fails(y, boot.type = "sieve", max.lag = 40L),
  fails(y, boot.type = "other"), fails(y, boot.p = TRUE, boot.iter = 0L),
  fails(y, alpha = 1), fails(c(y, NA)), fails(rep(1, 40)),
  fails(1.0001^(1:40), boot.type = "sieve", boot.p = FALSE),
  fails(unit.root, trim = 1, lag = 1L, boot.type = "sieve", boot.iter = 3L),
  fails(unit.root / 10, trim = 1, lag = 1L, boot.type = "sieve", boot.iter = 3L),
  fails(unstable, trim = 0.8, lag = 2L, boot.type = "sieve", boot.iter = 3L)
)
