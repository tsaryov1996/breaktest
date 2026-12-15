#' Supremum ADF tests
#' @name uroot.SADF
#'
#' @details
#' The time-transformed tests were developed for testing for bubbles
#' under time-varying non-stationary volatility.
#' Because the limiting distribution of the seminal Phillips et al. (2011) test
#' depends on the variance function and usually requires a bootstrap implementation
#' under heteroskedasticity, Kurozumi et al. (2022) construct the test
#' based on a deformation of the time domain.
#' The proposed test is asymptotically pivotal under the null hypothesis
#' and its limiting distribution coincides with that of the standard test
#' under homoskedasticity, so that the test does not require computationally
#' extensive methods for inference.
#'
#' `uroot.SADF` takes the largest right-tailed ADF t-statistic over windows
#' starting at the first observation. `uroot.GSADF` also varies the start.
#' The shortest window contains `floor(trim * length(y))` observed levels.
#' A window of length `w` supplies `w - lag - 1` regression equations.
#' Windows with singular regressors or zero residual variance return NA
#' and are omitted from the maximum.
#'
#' With `const = TRUE`, the ordinary and wild bootstrap tests centre the
#' levels within each window as in [uroot.ADF()]. The sieve test fits an
#' intercept in each ADF regression as in Pedersen and Schütte (2020).
#' With `const = FALSE`, all three subtract the first observation of the
#' full series and fit the regressions without an intercept.
#'
#' The sieve bootstrap estimates the unrestricted ADF regression on the
#' full sample. It resamples centred residuals and filters them through
#' the fitted AR model for the changes, discarding 2000 initial changes
#' for positive lag orders. Each simulated series has a unit root and
#' uses the observed window grid and lag order. Use [set.seed()] for
#' reproducible draws. A nonstationary fitted AR model stops the sieve
#' bootstrap. A draw with no estimable window is redrawn up to 20 times.
#'
#' The bootstrap critical value is the order statistic at position
#' `floor((1 - alpha) * boot.iter) + 1`. The sieve p-value counts draws
#' at or above the observed statistic. The wild p-value counts strict
#' exceedances, following the original test.
#'
#' @param y A time series of interest.
#' @param trim Minimum window length as a fraction of the sample.
#' @param const Whether to account for a constant.
#' @param add.p.value Return a tabulated p-value when available. For SADF
#'   and GSADF the tables apply to the default window and zero lags in
#'   the original regression specification.
#' @param boot.p Compute a bootstrap p-value. Defaults to TRUE when
#'   `boot.type` is supplied. Set to FALSE to defer calibration to [bootstrap()].
#' @param boot.type `"wild"` for Gaussian multipliers on observed changes
#'   (the default with `boot.p = TRUE`), or `"sieve"` for serially correlated
#'   changes with constant innovation variance.
#' @param lag Number of lagged changes in every ADF window. Defaults to
#'   zero for the ordinary and wild tests and to BIC selection for the sieve.
#' @param max.lag Upper bound for BIC selection with `boot.type = "sieve"`.
#'   Defaults to `floor(8 * (length(y) / 100)^0.25)`, capped to keep
#'   positive residual degrees of freedom in the shortest window.
#'   Set `lag` instead to fix the order.
#'
#' @return [uroot.SADF()] and [uroot.GSADF()] return the series, settings,
#'   fitted `lag`, window statistics (`t.values`), their maximum
#'   (`SADF.value` or `GSADF.value`) and, where applicable, `p.value`.
#'   With bootstrapping the result includes `boot.p.value`, the simulated
#'   statistics (`SADF.bootstrap.values` or `GSADF.bootstrap.values`),
#'   the corresponding `SADF.cr.value` or `GSADF.cr.value` and
#'   `is.explosive`. Rejection requires a statistic above the critical value.
#'
#' @references
#' Pedersen, T. Q., and E. C. M. Schütte (2020).
#' Testing for explosive bubbles in the presence of autocorrelated innovations.
#' Journal of Empirical Finance 58, 207--225.
#' \url{https://doi.org/10.1016/j.jempfin.2020.06.002}.
#'
#' Kurozumi, Eiji, Anton Skrobotov, and Alexey Tsarev.
#' “Time-Transformed Test for Bubbles under Non-Stationary Volatility.”
#' Journal of Financial Econometrics, April 23, 2022.
#' https://doi.org/10.1093/jjfinec/nbac004.
#'
#' @examples
#' set.seed(42)
#' y <- cumsum(arima.sim(list(ar = 0.6), n = 100))
#' fit <- uroot.GSADF(y, boot.type = "sieve", boot.iter = 99)
#' fit$lag
#' fit$boot.p.value
NULL


#' @rdname uroot.SADF
#' @order 1
#' @export
uroot.SADF <- function(
  y,
  trim = 0.01 + 1.8 / sqrt(length(y)),
  const = TRUE,
  add.p.value = TRUE,
  boot.p = !is.null(boot.type),
  boot.iter = 999,
  lag = NULL,
  boot.type = NULL,
  max.lag = NULL,
  alpha = 0.05
) {
  .sadf.test(y, trim, const, add.p.value, boot.p, boot.iter, lag, boot.type,
             max.lag, alpha, generalized = FALSE)
}


#' @rdname uroot.SADF
#' @order 2
#' @export
uroot.GSADF <- function(
  y,
  trim = 0.01 + 1.8 / sqrt(length(y)),
  const = TRUE,
  add.p.value = TRUE,
  boot.p = !is.null(boot.type),
  boot.iter = 999,
  lag = NULL,
  boot.type = NULL,
  max.lag = NULL,
  alpha = 0.05
) {
  .sadf.test(y, trim, const, add.p.value, boot.p, boot.iter, lag, boot.type,
             max.lag, alpha, generalized = TRUE)
}


.sadf.test <- function(y, trim, const, add.p.value, boot.p, boot.iter, lag,
                       boot.type, max.lag, alpha, generalized) {
  levels <- .bubble.series(y, NULL)$y
  N <- length(levels)
  if (!is.numeric(trim) || length(trim) != 1L || !is.finite(trim) ||
      trim <= 0 || trim > 1) {
    stop("'trim' must be a single number in (0, 1].")
  }
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!flag(const) || !flag(add.p.value) || !flag(boot.p)) {
    stop("'const', 'add.p.value' and 'boot.p' must be TRUE or FALSE.")
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("'alpha' must be a single number in (0, 1).")
  }
  if (is.null(boot.type)) boot.type <- "wild"
  boot.type <- match.arg(boot.type, c("wild", "sieve"))
  sieve <- boot.type == "sieve"
  intercept <- sieve && const
  window <- floor(trim * N)
  limit <- floor((window - 3L - intercept) / 2)
  if (limit < 0) stop("The shortest ADF window is too short. Increase 'trim'.")
  lag <- .sadf.lag(levels, lag, max.lag, limit, sieve, const)
  grid <- .sadf.grid(N, window, lag, const, generalized, intercept)
  t.values <- .sadf.windows(levels, grid)
  if (all(is.na(t.values))) stop("No window has an estimable ADF statistic.")
  statistic <- max(t.values, na.rm = TRUE)

  if (!const) y <- y - levels[1L]
  test <- if (generalized) "GSADF" else "SADF"
  result <- list(y = y, trim = trim, const = const, t.values = t.values)
  result[[paste0(test, ".value")]] <- statistic
  class(result) <- if (generalized) c("bt_GSADF", "bt_SADF") else "bt_SADF"

  default.window <- floor((0.01 + 1.8 / sqrt(N)) * N)
  if (add.p.value && !sieve && lag == 0L && window == default.window) {
    if (generalized) {
      table <- if (const) .cval_GSADF_with_const else .cval_GSADF_without_const
    } else {
      table <- if (const) .cval_SADF_with_const else .cval_SADF_without_const
    }
    result$p.value <- get.p.values.SADF(statistic, N, table)
  }
  if (boot.p) {
    boot <- .sadf.bootstrap(as.numeric(y), grid, statistic, boot.iter, boot.type)
    critical <- .sadf.critical(boot$values, alpha)
    result$boot.p.value <- boot$p.value
    result[[paste0(test, ".bootstrap.values")]] <- boot$values
    result[[paste0(test, ".cr.value")]] <- critical
    result$alpha <- alpha
    result$is.explosive <- statistic > critical
  }
  result$lag <- lag
  result$boot.type <- boot.type
  result
}
