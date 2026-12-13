# The entry [left, right] fits diff(y) on an intercept and lagged y for
# equations left + 1 through right. Center each interval as it grows to
# avoid cancellation when the series has a large level offset.
.hlw.segment.ssr <- function(y, dy) {
  N <- length(y)
  x.mean <- dy.mean <- xx <- xy <- yy <- numeric(N - 1L)
  result <- matrix(Inf, N, N)
  for (right in .seqi(2L, N)) {
    left <- seq_len(right - 1L)
    n <- right - left
    dx <- y[right - 1L] - y[left] - x.mean[left]
    dz <- dy[right - 1L] - dy[left] - dy.mean[left]
    weight <- (n - 1) / n
    x.mean[left] <- x.mean[left] + dx / n
    dy.mean[left] <- dy.mean[left] + dz / n
    xx[left] <- xx[left] + weight * dx^2
    xy[left] <- xy[left] + weight * dx * dz
    yy[left] <- yy[left] + weight * dz^2

    # A constant lag leaves just the intercept. One equation, or two with
    # distinct lags, fits exactly.
    ssr <- yy[left]
    varies <- xx[left] > 0
    use <- left[varies]
    ssr[varies] <- pmax(0, yy[use] - (xy[use] / sqrt(xx[use]))^2)
    ssr[n == 2L & varies] <- 0
    result[left, right] <- ssr
  }
  result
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
  ar.ssr <- .hlw.segment.ssr(y, dy)
  before.ssr <- c(0, cumsum(dy^2))
  after.ssr <- rev(c(0, cumsum(rev(dy^2))))
  fits <- rep(list(empty), 4L)

  if (1L %in% models) {
    start <- .seqi(min.bubble, N - 1L)
    start <- start[y[start] < y[N]]
    fits[[1L]] <- best(before.ssr[start] + ar.ssr[start, N], start)
  }

  if (any(models %in% 2:4)) {
    peak <- .seqi(2L * min.bubble, N - 1L)
    emergence <- rep(NA_integer_, length(peak))
    through.bubble <- rep(Inf, length(peak))
    for (i in seq_along(peak)) {
      start <- seq.int(min.bubble, peak[i] - min.bubble)
      start <- start[y[start] < y[peak[i]]]
      ssr <- before.ssr[start] + ar.ssr[start, peak[i]]
      if (length(ssr)) {
        candidate <- which.min(ssr)
        emergence[i] <- start[candidate]
        through.bubble[i] <- ssr[candidate]
      }
    }

    if (2L %in% models) {
      fits[[2L]] <- best(through.bubble + after.ssr[peak], emergence, recovery = peak)
    }
    if (3L %in% models) {
      valid <- y[peak] > y[N]
      fits[[3L]] <- best(through.bubble[valid] + ar.ssr[peak[valid], N],
                          emergence[valid], collapse = peak[valid])
    }
    if (4L %in% models) {
      recovery <- rep(NA_integer_, length(peak))
      after.bubble <- rep(Inf, length(peak))
      # For a fixed peak, choose the recovery date independently of emergence.
      for (i in which(is.finite(through.bubble))) {
        end <- .seqi(peak[i] + min.collapse, N - 1L)
        end <- end[y[end] < y[peak[i]]]
        ssr <- ar.ssr[peak[i], end] + after.ssr[end]
        if (length(ssr)) {
          candidate <- which.min(ssr)
          recovery[i] <- end[candidate]
          after.bubble[i] <- ssr[candidate]
        }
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
