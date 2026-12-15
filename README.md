# breaktest

Due to the fact that this package is not in CRAN yet you need to the following.

1. First, install `devtools`
   ```R
   install.packages("devtools")
   library(devtools)
   ```

2. Clone this repository to any palce convenient for you.
   E.g. `C:\git\breaktest`

3. Go to the folder **in** R
   ```R
   setwd("C:/git/breaktest")
   devtools::install()
   ```

4. Load the package
   ```R
   library(breaktest)
   ```


## Testing for bubbles with serially correlated changes

Use the sieve bootstrap in `uroot.SADF()` or `uroot.GSADF()` when changes
in the series are autocorrelated. BIC selects the lag order once on the
full sample. The test uses that order in every window and bootstrap draw.

```r
set.seed(42)
y <- cumsum(arima.sim(list(ar = 0.6), n = 100))
fit <- uroot.GSADF(y, boot.type = "sieve", boot.iter = 999)
fit$lag
fit$boot.p.value
```

Set `lag` to fix the order or `max.lag` to limit the BIC search.
The sieve assumes constant innovation variance. For uncorrelated changes
with time-varying variance, use `boot.type = "wild"`.

With `const = TRUE`, the sieve fits an intercept in each window. The
ordinary and wild tests follow `uroot.ADF()` and centre the levels instead.
To defer simulation, fit with `boot.type = "sieve", boot.p = FALSE` and
call `bootstrap(fit)` later. It uses the regression and lag stored in `fit`.

## Dating multiple explosive episodes

`bubble.dates.PSY()` returns the start and end of each detected explosive
episode. An episode still active at the last observation has `ongoing = TRUE`
and an `NA` end date.

```r
set.seed(42)
fit <- bubble.dates.PSY(y, time = dates)
fit$episodes
tail(fit$profile)
```

Omit `time` to use the series index. `fit$profile` shows the BSADF statistic
and its simulated critical value on each date. See `?bubble.dates.PSY` for
a runnable example and the calibration assumptions.

Use `boot.type = "sieve"` in `bubble.dates.PSY()` or `bubble.dates.HLW()`
to calibrate both the global test and the thresholds by date. HLW uses
one lag by default. Set `lag = NULL` in HLW to select the order by BIC.

`bubble.dates.HLW()` uses upward BSADF episodes to choose date windows.
Within each window it selects a model by BIC and estimates the regime dates.
The result distinguishes a direct return to a unit root from a separate
collapse phase. It includes the preliminary dates and the BIC scores.

```r
set.seed(42)
fit <- bubble.dates.HLW(y, time = dates)
fit$episodes
```

`bubble.dates.KNP()` estimates all dates jointly when a bubble can collapse
in a single observation. It omits the price change on each collapse date
from the residual sum of squares. Supply the number of regime changes in
`breaks`. Use 2 for one complete bubble, 4 for two, or 3 for a complete
bubble followed by one still in progress.

```r
fit <- bubble.dates.KNP(y, time = dates, breaks = 2)
fit$episodes
```

The `start` and `collapse` columns give the first row numbers of the new
regimes. Use `bubble.dates.PSY()` to test for explosive episodes first.

## Dating a single bubble

`bubble.dates.NBCN()` estimates the emergence, collapse and market recovery dates.
Use `method = "ols"` for ordinary least squares or `method = "wls"` to give
less weight to periods of high volatility. `bubble.dates.HLZ()` estimates the
start and end of the explosive episode from the signs of price changes. Both
methods assume a single bubble and return its boundaries in `break.points`
as observation positions.

```r
ols <- bubble.dates.NBCN(y, method = "ols")
wls <- bubble.dates.NBCN(y, method = "wls")
hlz <- bubble.dates.HLZ(y)
```

If a subsample is too short to estimate a date, NBCN reports `NA` for that
date. When the preliminary OLS fit is incomplete, its available dates are in
`wls$pilot$break.points`.

## Optional endpoint trimming for bubble confidence sets

The three `cs.bubble.*()` functions accept `trim_endpoints = TRUE` to apply
5% trimming of estimated regime windows, as described in
[Kurozumi and Skrobotov (2026), Section 4](https://arxiv.org/html/2511.16172v2#S4).
The default is `FALSE`. The existing numeric `trim` controls comparison distances.

```r
cs_e <- cs.bubble.emerge(
  y[seq_len(Tc + 1L)], phi_a = fit$phi_a, s2 = fit$s.sq,
  trim_endpoints = TRUE
)
```

Pass the original window, including its lag observation. Returned vectors keep
their original lengths and indices, with zeros at excluded dates. See
`?bubbles.nbcn` for all three functions, the scaling convention and a runnable
example.

After installing the package, run `Rscript --vanilla tests/bubble-trim.R`.
