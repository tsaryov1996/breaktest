# Select one order on a common sample and refit on all available equations.
# The same order is used in each ADF window and in the sieve recursion.
.sadf.lag <- function(y, lag, max.lag, limit, sieve, const = TRUE) {
  if (!sieve && !is.null(max.lag)) stop("'max.lag' requires boot.type = 'sieve'.")
  if (is.null(lag) && !sieve) lag <- 0L
  valid <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x >= 0 && x <= limit && x == floor(x)
  }
  if (!is.null(lag)) {
    if (!is.null(max.lag)) stop("Specify either 'lag' or 'max.lag'.")
    if (!valid(lag)) stop("'lag' must be a nonnegative integer that fits the shortest window.")
    return(as.integer(lag))
  }

  if (is.null(max.lag)) max.lag <- min(limit, floor(8 * (length(y) / 100)^0.25))
  if (!valid(max.lag)) stop("'max.lag' must be a nonnegative integer that fits the shortest window.")
  max.lag <- as.integer(max.lag)
  design <- .sadf.design(y, max.lag)$x
  dy <- design[, max.lag + 2L]
  x <- cbind(if (const) 1, design[, max.lag + 1L], design[, seq_len(max.lag), drop = FALSE])
  n <- length(dy)
  bic <- vapply(0:max.lag, function(k) {
    cols <- 1L + const + k
    fit <- stats::lm.fit(x[, seq_len(cols), drop = FALSE], dy)
    if (fit$rank < cols) return(Inf)
    log(sum(fit$residuals^2) / n) + cols * log(n) / n
  }, numeric(1L))
  if (all(bic == Inf)) stop("No estimable ADF regression for lag selection.")
  which.min(bic) - 1L
}


.sadf.sieve <- function(y, lag, const) {
  design <- .sadf.design(y, lag)
  x <- design$x[, seq_len(lag + 1L), drop = FALSE]
  if (const) x <- cbind(x, 1)
  dy <- design$x[, lag + 2L]
  fit <- stats::lm.fit(x, dy)
  errors <- fit$residuals - mean(fit$residuals)
  if (fit$rank < ncol(x) || .sadf.exact(errors, dy, y, design$scale)) {
    stop("The full-sample ADF regression has no usable sieve residuals.")
  }
  psi <- fit$coefficients[seq_len(lag)]
  roots <- polyroot(c(1, -psi))
  if (any(Mod(roots) <= 1 + 32 * .Machine$double.eps)) {
    stop("The fitted sieve is not stationary. Try a smaller 'lag'.")
  }
  list(psi = unname(psi), errors = errors)
}


# Generate levels under the unit root null. The intercept and lagged level
# from the unrestricted fit do not enter the recursion for the changes.
.sadf.generator <- function(y, lag, const, boot.type) {
  N <- length(y)
  if (boot.type == "mc") return(function() cumsum(rnorm(N)))
  if (boot.type == "wild") {
    dy <- diff(y)
    return(function() c(0, cumsum(dy * rnorm(N - 1L))))
  }

  sieve <- .sadf.sieve(y, lag, const)
  burn <- if (lag == 0L) 0L else 2000L
  function() {
    shocks <- sample(sieve$errors, N + burn, replace = TRUE)
    if (lag == 0L) return(cumsum(shocks))
    changes <- stats::filter(shocks, sieve$psi, method = "recursive")
    cumsum(as.numeric(changes)[burn + seq_len(N)])
  }
}


# Resampling a short series can produce a constant path. Redraw it rather
# than treating a missing maximum as a non-rejection.
.sadf.draws <- function(generate, statistic, iter, size = 1L) {
  result <- matrix(NA_real_, nrow = size, ncol = iter)
  for (i in seq_len(iter)) {
    for (attempt in seq_len(20L)) {
      values <- statistic(generate())
      if (any(is.finite(values))) break
    }
    if (!any(is.finite(values))) stop("No estimable ADF window in 20 consecutive draws.")
    result[, i] <- values
  }
  result
}


# Equations (4.6) and (4.7) use an order statistic, with a strict rejection rule.
.sadf.critical <- function(values, alpha) {
  values <- values[is.finite(values)]
  n <- length(values)
  if (!n) return(NA_real_)
  position <- (1 - alpha) * n
  # Avoid dropping one rank when an integer falls just below its exact value.
  if (abs(position - round(position)) <= .Machine$double.eps * n) {
    position <- round(position)
  }
  rank <- min(n, floor(position) + 1L)
  sort(values, partial = rank)[rank]
}


.sadf.bootstrap <- function(y, grid, observed, iter, boot.type) {
  if (!is.numeric(iter) || length(iter) != 1L || !is.finite(iter) ||
      iter < 1 || iter > .Machine$integer.max || iter != floor(iter)) {
    stop("The number of bootstrap iterations must be a positive integer.")
  }
  statistic <- function(z) {
    values <- .sadf.windows(z, grid)
    if (all(is.na(values))) NA_real_ else max(values, na.rm = TRUE)
  }
  # Inherited bt_SADF methods historically tested ordinary SADF on the original series.
  if (is.null(observed)) observed <- statistic(y)
  if (length(observed) != 1L || !is.finite(observed)) {
    stop("Expected a finite test statistic from uroot.SADF() or uroot.GSADF().")
  }
  generate <- .sadf.generator(y, grid$lag, grid$const, boot.type)
  values <- as.numeric(.sadf.draws(generate, statistic, iter))
  p.value <- if (boot.type == "sieve") mean(values >= observed) else mean(values > observed)
  list(p.value = p.value, values = values)
}
