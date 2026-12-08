# Fit a Bayesian population pharmacokinetic model

Samples the posterior with Stan (NUTS) using a precompiled closed-form
model. The data are a NONMEM-style data frame used as is.

## Usage

``` r
bpk_fit(
  model,
  data,
  priors = NULL,
  chains = 4,
  iter = 2000,
  warmup = floor(iter/2),
  cores = getOption("mc.cores", 1L),
  seed = sample.int(.Machine$integer.max, 1),
  adapt_delta = 0.9,
  prior_only = FALSE,
  ...
)
```

## Arguments

- model:

  A model from
  [`pk_model()`](https://daikikumakura.github.io/bayespk/reference/pk_model.md).

- data:

  NONMEM-style data frame.

- priors:

  Priors from
  [`pk_priors()`](https://daikikumakura.github.io/bayespk/reference/pk_priors.md);
  unspecified ones get defaults.

- chains, iter, warmup, cores, seed:

  Passed to
  [`rstan::sampling()`](https://mc-stan.org/rstan/reference/stanmodel-method-sampling.html).

- adapt_delta:

  Target acceptance rate of NUTS.

- prior_only:

  Logical; sample from the prior only (ignores `DV`).

- ...:

  Further arguments to
  [`rstan::sampling()`](https://mc-stan.org/rstan/reference/stanmodel-method-sampling.html).

## Value

An object of class `bpk_fit`.

## Details

Data columns (case-insensitive): `ID`, `TIME`, `DV`, `AMT` (required);
`EVID`, `MDV`, `RATE`, `ADDL`, `II` (optional) and any covariates used
in the model. `"."` is read as missing. Doses are records with
`EVID == 1` (or `AMT > 0` when `EVID` is absent); observations are
records with `EVID == 0`, `MDV != 1` and a non-missing `DV`.
Observations at or before the first dose of a subject are dropped with a
message. `SS = 1` with `II` gives steady-state doses, `CENS = 1` marks
observations below the quantification limit (Beal's M3) and `OCC` gives
occasions for inter-occasion variability. Covariates may change within a
subject. Not supported: reset events (EVID 3 or 4) and modelled rates.

When covariates change over time or the model has inter-occasion
variability, parameters are piecewise constant and the concentrations
are computed exactly by stepping the compartment amounts through the
events with matrix exponentials; this is slower than the closed-form
superposition used otherwise.

## Examples

``` r
# \donttest{
mod <- pk_model("1cmt", route = "oral", iiv = c("CL", "V", "KA"))
fit <- bpk_fit(mod, bpk_example, chains = 2, iter = 1000, seed = 1)
#> 
#> SAMPLING FOR MODEL 'popk' NOW (CHAIN 1).
#> Chain 1: 
#> Chain 1: Gradient evaluation took 0.000226 seconds
#> Chain 1: 1000 transitions using 10 leapfrog steps per transition would take 2.26 seconds.
#> Chain 1: Adjust your expectations accordingly!
#> Chain 1: 
#> Chain 1: 
#> Chain 1: Iteration:   1 / 1000 [  0%]  (Warmup)
#> Chain 1: Iteration: 100 / 1000 [ 10%]  (Warmup)
#> Chain 1: Iteration: 200 / 1000 [ 20%]  (Warmup)
#> Chain 1: Iteration: 300 / 1000 [ 30%]  (Warmup)
#> Chain 1: Iteration: 400 / 1000 [ 40%]  (Warmup)
#> Chain 1: Iteration: 500 / 1000 [ 50%]  (Warmup)
#> Chain 1: Iteration: 501 / 1000 [ 50%]  (Sampling)
#> Chain 1: Iteration: 600 / 1000 [ 60%]  (Sampling)
#> Chain 1: Iteration: 700 / 1000 [ 70%]  (Sampling)
#> Chain 1: Iteration: 800 / 1000 [ 80%]  (Sampling)
#> Chain 1: Iteration: 900 / 1000 [ 90%]  (Sampling)
#> Chain 1: Iteration: 1000 / 1000 [100%]  (Sampling)
#> Chain 1: 
#> Chain 1:  Elapsed Time: 10.181 seconds (Warm-up)
#> Chain 1:                4.02 seconds (Sampling)
#> Chain 1:                14.201 seconds (Total)
#> Chain 1: 
#> 
#> SAMPLING FOR MODEL 'popk' NOW (CHAIN 2).
#> Chain 2: 
#> Chain 2: Gradient evaluation took 0.000194 seconds
#> Chain 2: 1000 transitions using 10 leapfrog steps per transition would take 1.94 seconds.
#> Chain 2: Adjust your expectations accordingly!
#> Chain 2: 
#> Chain 2: 
#> Chain 2: Iteration:   1 / 1000 [  0%]  (Warmup)
#> Chain 2: Iteration: 100 / 1000 [ 10%]  (Warmup)
#> Chain 2: Iteration: 200 / 1000 [ 20%]  (Warmup)
#> Chain 2: Iteration: 300 / 1000 [ 30%]  (Warmup)
#> Chain 2: Iteration: 400 / 1000 [ 40%]  (Warmup)
#> Chain 2: Iteration: 500 / 1000 [ 50%]  (Warmup)
#> Chain 2: Iteration: 501 / 1000 [ 50%]  (Sampling)
#> Chain 2: Iteration: 600 / 1000 [ 60%]  (Sampling)
#> Chain 2: Iteration: 700 / 1000 [ 70%]  (Sampling)
#> Chain 2: Iteration: 800 / 1000 [ 80%]  (Sampling)
#> Chain 2: Iteration: 900 / 1000 [ 90%]  (Sampling)
#> Chain 2: Iteration: 1000 / 1000 [100%]  (Sampling)
#> Chain 2: 
#> Chain 2:  Elapsed Time: 10.395 seconds (Warm-up)
#> Chain 2:                3.801 seconds (Sampling)
#> Chain 2:                14.196 seconds (Total)
#> Chain 2: 
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: R-hat > 1.01 (maximum 1.020) for omega_CL; chains have not mixed. Run longer (iter) before using the results.
#> Warning: Smallest effective sample size 270 (bulk) / 383 (tail) < 400.
summary(fit)
#>    variable   mean     sd     q5    q50    q95  rhat ess_bulk ess_tail
#>          CL  2.860 0.1410  2.640  2.850  3.090 1.000     1500      764
#>           V 27.800 1.6700 25.100 27.800 30.700 1.010     1010      662
#>          KA  0.980 0.0901  0.842  0.975  1.130 0.999      513      613
#>    omega_CL  0.255 0.0379  0.201  0.252  0.322 1.020      285      487
#>     omega_V  0.293 0.0483  0.223  0.288  0.380 1.010      400      504
#>    omega_KA  0.369 0.0913  0.238  0.357  0.537 1.000      270      383
#>  sigma_prop  0.157 0.0117  0.139  0.156  0.178 1.000      431      766
# }
```
