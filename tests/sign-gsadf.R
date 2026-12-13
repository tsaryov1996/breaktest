library(breaktest)

y <- c(0, 1, 0, 1, 2)
expanding <- breaktest:::supSBADF.statistic(y, trim = 0.6)
rolling <- breaktest:::supSBADF.statistic(y, trim = 0.6, generalized = TRUE)

# Window 1:3 has lagged sums (0, 0, 1) and two residual degrees of freedom.
stopifnot(isTRUE(all.equal(expanding$SBADF.values[1], -sqrt(2))))
# In window 3:5 the lagged sums (1, 0, 1) are orthogonal to the changes (-1, 1, 1).
stopifnot(length(rolling$SBADF.values) == 6L, tail(rolling$SBADF.values, 1) == 0)

# Use one worker with a fixed RNG stream for both bootstrap runs.
sign.test <- uroot.sb.GSADF
worker.env <- new.env(parent = environment(sign.test))
worker.env$makeCluster <- function(...) {
  cl <- parallel::makePSOCKcluster(1L)
  parallel::clusterSetRNGStream(cl, 42L)
  cl
}
environment(sign.test) <- worker.env

set.seed(1)
y <- cumsum(rnorm(40))
sign.only <- sign.test(y, trim = 0.3, boot.iter = 9L, urs = FALSE)
observed <- max(sign.only$SBADF.values)
p <- mean(sign.only$supSBADF.bootstrap.values > observed)
stopifnot(
  identical(sign.only$supSBADF.value, observed),
  p > 0,
  identical(sign.only$p.value, p),
  identical(sign.only$is.explosive, as.numeric(observed > sign.only$supSBADF.cr.value))
)

combined <- sign.test(y, trim = 0.3, boot.iter = 9L, urs = TRUE)
scaled.sign <- combined$GSADF.cr.value / combined$supSBADF.cr.value * observed
# On this series the sign statistic determines the maximum in the union test.
stopifnot(
  identical(combined$supSBADF.value, observed),
  scaled.sign > combined$GSADF.value,
  identical(combined$U.value, scaled.sign),
  identical(combined$p.value, mean(combined$U.bootstrap.values > scaled.sign)),
  identical(combined$is.explosive, as.numeric(scaled.sign > combined$U.cr.value))
)
