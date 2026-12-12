library(breaktest)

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
