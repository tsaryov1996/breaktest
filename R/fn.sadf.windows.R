# Column order puts the nuisance regressors first and the response last.
# Row i is the first usable equation for a window starting at level i.
.sadf.design <- function(y, lag, origin = y[1L]) {
  # Take differences first so constant increments stay constant.
  dy <- diff(y)
  y <- y - origin
  scale <- max(abs(y))
  if (!is.finite(scale) || any(!is.finite(dy))) stop("Rescale 'y' before taking differences.")
  if (scale > 0) {
    y <- y / scale
    dy <- dy / scale
  }
  changes <- stats::embed(dy, lag + 1L)
  level <- y[seq.int(lag + 1L, length(y) - 1L)]
  x <- cbind(changes[, -1L, drop = FALSE], level, change = changes[, 1L])
  list(y = y, x = x, scale = scale)
}


# On a geometric path even rounding the levels can leave nonzero ADF
# residuals. Account for that error before treating them as innovations.
.sadf.exact <- function(residuals, dy, levels, scale) {
  rounding <- 2 * sqrt(sum((levels / scale)^2))
  tolerance <- .Machine$double.eps * max(rounding, 32 * sqrt(sum(dy^2)))
  sqrt(sum(residuals^2)) <= tolerance
}


.sadf.grid <- function(N, window, lag, const, generalized, intercept) {
  # Keep the original order of t.values: first by start, then by end.
  count <- N - window + 1L
  lengths <- if (generalized) seq.int(count, 1L) else count
  start <- rep.int(seq_along(lengths), lengths)
  end <- start + window - 2L + sequence(lengths)
  list(start = start, end = end, lag = lag, const = const, intercept = intercept)
}


# Compute the same window regressions on the observations and each bootstrap
# path. Work in blocks to bound the storage for the cross products.
.sadf.windows <- function(y, grid) {
  design <- .sadf.design(y, grid$lag)
  count <- length(grid$start)
  if (design$scale == 0) return(rep(NA_real_, count))
  values <- numeric(count)
  block <- max(1L, floor(2e6 / ncol(design$x)^2))
  for (i in seq.int(1L, count, by = block)) {
    rows <- seq.int(i, min(i + block - 1L, count))
    values[rows] <- .sadf.t(y, design, grid$start[rows], grid$end[rows], grid)
  }
  values
}


.sadf.t <- function(y, design, start, end, grid) {
  last <- end - grid$lag - 1L
  n <- last - start + 1L
  df <- n - grid$lag - 1L - grid$intercept
  window.sum <- function(z) {
    sums <- c(0, cumsum(z))
    sums[last + 1L] - sums[start]
  }

  # An ADF intercept centres each column over the usable equations.
  # uroot.ADF instead centres only the level over the whole window.
  p <- ncol(design$x)
  level <- p - 1L
  if (grid$const) {
    sums <- lapply(seq_len(p), function(i) window.sum(design$x[, i]))
  }
  if (grid$const && !grid$intercept) {
    levels <- c(0, cumsum(design$y))
    centre <- (levels[end + 1L] - levels[start]) / (end - start + 1L)
  }

  # Each element of the upper triangle holds one cross product per window.
  cross <- matrix(vector("list", p * p), p, p)
  for (i in seq_len(p)) {
    for (j in i:p) {
      value <- window.sum(design$x[, i] * design$x[, j])
      if (grid$intercept) {
        value <- value - sums[[i]] * sums[[j]] / n
      } else if (grid$const) {
        if (i == level) value <- value - centre * sums[[j]]
        if (j == level) value <- value - centre * sums[[i]]
        if (i == level && j == level) value <- value + n * centre^2
      }
      cross[[i, j]] <- value
    }
  }

  # Partial out the lagged differences, one regressor at a time.
  tolerance <- sqrt(.Machine$double.eps) * colSums(design$x^2)
  regular <- rep(TRUE, length(n))
  for (k in seq_len(grid$lag)) {
    pivot <- cross[[k, k]]
    regular <- regular & pivot > tolerance[k]
    pivot[!regular] <- 1
    for (i in seq.int(k + 1L, p)) {
      slope <- cross[[k, i]] / pivot
      for (j in i:p) {
        cross[[i, j]] <- cross[[i, j]] - slope * cross[[k, j]]
      }
    }
  }

  xx <- cross[[level, level]]
  xy <- cross[[level, p]]
  rss <- cross[[p, p]] - xy^2 / xx
  regular <- regular & xx > tolerance[level] & is.finite(rss) & rss > tolerance[p]
  values <- rep(NA_real_, length(n))
  values[regular] <- xy[regular] * sqrt(df[regular] / xx[regular] / rss[regular])

  for (i in which(!regular)) {
    values[i] <- .sadf.refit(y, start[i], end[i], grid)
  }
  values
}


# Near a singular or exact fit, subtracting cumulative sums loses precision.
# Rebuild the window on its own scale and fit the regression by QR.
.sadf.refit <- function(y, start, end, grid) {
  z <- y[start:end]
  origin <- if (grid$const) z[1L] else y[1L]
  design <- .sadf.design(z, grid$lag, origin)
  level <- grid$lag + 1L
  x <- design$x[, seq_len(level), drop = FALSE]
  dy <- design$x[, level + 1L]
  if (grid$intercept) {
    x <- cbind(1, sweep(x, 2L, colMeans(x)))
  } else if (grid$const) {
    x[, level] <- x[, level] - mean(design$y)
  }

  fit <- stats::lm.fit(x, dy)
  r <- ncol(x)
  if (fit$rank < r || .sadf.exact(fit$residuals, dy, z, design$scale)) return(NA_real_)
  # The lagged level is the last regressor, so its SE uses R[r,r].
  sigma <- sqrt(sum(fit$residuals^2) / fit$df.residual)
  fit$coefficients[[r]] * abs(fit$qr$qr[r, r]) / sigma
}
