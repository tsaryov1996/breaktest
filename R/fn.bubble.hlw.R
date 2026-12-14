# SSR of dy ~ 1 + x for each prefix of the supplied equations.
.hlw.segment.ssr <- function(x, dy, tol = 0) {
  if (length(x) < 2L) return(numeric(length(x)))

  # Measure each new observation relative to the preceding sample means.
  x <- x - x[1L]
  dy <- dy - dy[1L]
  n <- seq_len(length(x) - 1L)
  dx <- x[n + 1L] - cumsum(x)[n] / n
  dz <- dy[n + 1L] - cumsum(dy)[n] / n
  weight <- n / (n + 1L)
  xx <- c(0, cumsum(weight * dx^2))
  xy <- c(0, cumsum(weight * (dx * dz)))

  # Accumulate squared recursive residuals to retain precision near an exact
  # fit. A constant x fits only an intercept until the first distinct value,
  # which the newly identified slope fits exactly.
  increment <- numeric(length(n))
  constant <- xx[n + 1L] == 0
  increment[constant] <- weight[constant] * dz[constant]^2
  i <- which(xx[n] > 0)
  residual <- dz[i] - (xy[i] / xx[i]) * dx[i]
  if (tol > 0) residual[abs(residual) <= tol * abs(dz[i])] <- 0
  # Weight the residual before squaring it to avoid overflow.
  factor <- sqrt(weight[i]) * sqrt(xx[i]) / sqrt(xx[i + 1L])
  increment[i] <- (factor * residual)^2
  c(0, cumsum(increment))
}


.hlw.fit <- function(y, trim, models) {
  N <- length(y)
  min.bubble <- max(2L, floor(trim * N))
  min.collapse <- max(2L, floor(trim * N / 2))
  empty <- list(SSR = Inf, breaks = c(emerge = NA_integer_, collapse = NA_integer_,
                                      recovery = NA_integer_))

  # Dates in the search mark the last observation of the previous regime.
  best <- function(ssr, emerge, collapse = NA_integer_, recovery = NA_integer_) {
    if (!any(is.finite(ssr))) return(empty)
    collapse <- rep_len(collapse, length(ssr))
    recovery <- rep_len(recovery, length(ssr))
    i <- order(ssr, emerge, collapse, recovery)[1L]
    list(SSR = ssr[i], breaks = c(emerge = emerge[i], collapse = collapse[i],
                                 recovery = recovery[i]) + 1L)
  }

  # Rescaling at extreme magnitudes keeps the squared terms representable.
  magnitude <- max(abs(y))
  scale <- if (magnitude > sqrt(.Machine$double.xmax / N) / 4 ||
               (magnitude > 0 && magnitude < sqrt(.Machine$double.xmin))) magnitude else 1
  y <- y / scale
  dy <- diff(y)
  before.ssr <- c(0, cumsum(dy^2))
  after.ssr <- rev(c(0, cumsum(rev(dy^2))))
  fits <- rep(list(empty), 4L)

  # Work backwards from a fixed endpoint to get one SSR per start date.
  ending.at <- function(right) {
    rows <- rev(seq_len(right - 1L))
    rev(.hlw.segment.ssr(y[rows], dy[rows]))
  }
  to.last <- ending.at(N)
  if (1L %in% models) {
    start <- .seqi(min.bubble, N - 1L)
    start <- start[y[start] < y[N]]
    fits[[1L]] <- best(before.ssr[start] + to.last[start], start)
  }

  if (any(models %in% 2:4)) {
    peak <- .seqi(2L * min.bubble, N - 1L)
    emergence <- rep(NA_integer_, length(peak))
    through.bubble <- rep(Inf, length(peak))
    for (i in seq_along(peak)) {
      start <- seq.int(min.bubble, peak[i] - min.bubble)
      start <- start[y[start] < y[peak[i]]]
      if (!length(start)) next
      ssr <- before.ssr[start] + ending.at(peak[i])[start]
      candidate <- which.min(ssr)
      emergence[i] <- start[candidate]
      through.bubble[i] <- ssr[candidate]
    }

    if (2L %in% models) {
      fits[[2L]] <- best(through.bubble + after.ssr[peak], emergence, recovery = peak)
    }
    if (3L %in% models) {
      valid <- y[peak] > y[N]
      fits[[3L]] <- best(through.bubble[valid] + to.last[peak[valid]],
                          emergence[valid], collapse = peak[valid])
    }
    if (4L %in% models) {
      recovery <- rep(NA_integer_, length(peak))
      after.bubble <- rep(Inf, length(peak))
      # For a fixed peak, choose the recovery date independently of emergence.
      for (i in which(is.finite(through.bubble))) {
        end <- .seqi(peak[i] + min.collapse, N - 1L)
        end <- end[y[end] < y[peak[i]]]
        if (!length(end)) next
        rows <- seq.int(peak[i], N - 1L)
        collapse.ssr <- .hlw.segment.ssr(y[rows], dy[rows])
        ssr <- collapse.ssr[end - peak[i]] + after.ssr[end]
        candidate <- which.min(ssr)
        recovery[i] <- end[candidate]
        after.bubble[i] <- ssr[candidate]
      }
      fits[[4L]] <- best(through.bubble + after.bubble, emergence, peak, recovery)
    }
  }

  ssr <- vapply(fits, function(fit) fit$SSR, numeric(1L))
  bic <- N * (log(ssr) - log(N) + 2 * log(scale)) + c(3, 4, 6, 7) * log(N)
  names(bic) <- paste0("model", 1:4)
  bic[-models] <- NA_real_
  model <- if (any(is.finite(ssr))) which.min(unname(bic)) else NA_integer_
  selected <- if (is.na(model)) empty else fits[[model]]
  list(model = model, breaks = selected$breaks, bic = bic)
}
