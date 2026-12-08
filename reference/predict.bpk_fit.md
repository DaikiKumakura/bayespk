# Posterior predictions

Without `regimen`, returns individual predictions at the observed times
of the fitted subjects. With `regimen`, simulates concentrations for
that regimen: `type = "population"` draws new subjects from the
estimated between-subject distribution, `type = "typical"` uses the
typical subject. Predictions are computed in R from posterior draws with
the closed-form solutions; no refit is needed. For fits whose parameters
change over time (time-varying covariates or inter-occasion
variability), individual predictions are recomputed by the fitted Stan
program
([`rstan::gqs()`](https://mc-stan.org/rstan/reference/stanmodel-method-gqs.html))
with each subject's own covariate history and occasions. Regimen
predictions use constant covariates; with inter-occasion variability,
`type = "population"` adds one new occasion effect per draw.

## Usage

``` r
# S3 method for class 'bpk_fit'
predict(
  object,
  regimen = NULL,
  times = NULL,
  type = c("population", "typical"),
  covariates = list(),
  ndraws = 1000,
  probs = c(0.05, 0.5, 0.95),
  residual = FALSE,
  seed = 1,
  ...
)
```

## Arguments

- object:

  A `bpk_fit`.

- regimen:

  Optional dosing regimen from
  [`dose_regimen()`](https://daikikumakura.github.io/bayespk/reference/dose_regimen.md).

- times:

  Times for `regimen` predictions (default: 100 points over the regimen
  plus one dosing interval). Without `regimen`, giving `times` returns
  each subject's prediction at these times instead of at the observed
  times (`DV` is then `NA`).

- type:

  `"population"` or `"typical"` (used with `regimen`).

- covariates:

  Named list of covariate values for `regimen` predictions; unspecified
  covariates are set to the reference value of each term (categorical
  terms to their non-reference state, i.e. indicator 0).

- ndraws:

  Number of posterior draws used.

- probs:

  Quantiles to report.

- residual:

  Logical; add residual error (prediction intervals for observations
  rather than for the concentration).

- seed:

  Random seed.

- ...:

  Unused.

## Value

A data frame of predictions with quantiles.

## Examples

``` r
# \donttest{
mod <- pk_model("1cmt", route = "oral", iiv = c("CL", "V", "KA"))
fit <- bpk_fit(mod, bpk_example, chains = 2, iter = 1000, seed = 1)
#> 
#> SAMPLING FOR MODEL 'popk' NOW (CHAIN 1).
#> Chain 1: 
#> Chain 1: Gradient evaluation took 0.000159 seconds
#> Chain 1: 1000 transitions using 10 leapfrog steps per transition would take 1.59 seconds.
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
#> Chain 1:  Elapsed Time: 8.124 seconds (Warm-up)
#> Chain 1:                3.008 seconds (Sampling)
#> Chain 1:                11.132 seconds (Total)
#> Chain 1: 
#> 
#> SAMPLING FOR MODEL 'popk' NOW (CHAIN 2).
#> Chain 2: 
#> Chain 2: Gradient evaluation took 0.000145 seconds
#> Chain 2: 1000 transitions using 10 leapfrog steps per transition would take 1.45 seconds.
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
#> Chain 2:  Elapsed Time: 8.242 seconds (Warm-up)
#> Chain 2:                2.854 seconds (Sampling)
#> Chain 2:                11.096 seconds (Total)
#> Chain 2: 
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: R-hat > 1.01 (maximum 1.020) for omega_CL; chains have not mixed. Run longer (iter) before using the results.
#> Warning: Smallest effective sample size 270 (bulk) / 383 (tail) < 400.
predict(fit, regimen = dose_regimen(100, ii = 12, n = 3), ndraws = 200)
#>           TIME         q5       q50      q95
#> 1    0.0000000 0.00000000 0.0000000 0.000000
#> 2    0.4848485 0.59526418 1.3026199 2.687546
#> 3    0.9696970 1.04679562 2.0508183 3.588396
#> 4    1.4545455 1.32136649 2.4350628 4.009680
#> 5    1.9393939 1.48423155 2.6053895 4.135311
#> 6    2.4242424 1.54722682 2.6892587 4.150177
#> 7    2.9090909 1.59905925 2.6870446 4.092544
#> 8    3.3939394 1.66425064 2.6659181 3.798039
#> 9    3.8787879 1.71710279 2.5615541 3.621307
#> 10   4.3636364 1.66494122 2.4670035 3.454037
#> 11   4.8484848 1.65029200 2.3562065 3.252066
#> 12   5.3333333 1.61129482 2.2607704 3.074386
#> 13   5.8181818 1.52256485 2.1670018 2.944441
#> 14   6.3030303 1.39938638 2.0590850 2.836041
#> 15   6.7878788 1.33011995 1.9503935 2.739959
#> 16   7.2727273 1.28773659 1.8421081 2.642395
#> 17   7.7575758 1.20870013 1.7474758 2.466231
#> 18   8.2424242 1.13025097 1.6671179 2.380203
#> 19   8.7272727 1.05425822 1.5882884 2.275766
#> 20   9.2121212 0.97058181 1.5033345 2.152531
#> 21   9.6969697 0.88975048 1.4425569 2.094933
#> 22  10.1818182 0.83000431 1.3763004 2.056591
#> 23  10.6666667 0.77503753 1.3034241 2.018790
#> 24  11.1515152 0.72428923 1.2510649 1.973975
#> 25  11.6363636 0.65919966 1.1775521 1.904207
#> 26  12.1212121 1.05753609 1.5687232 2.304778
#> 27  12.6060606 1.75630658 2.6714917 4.093776
#> 28  13.0909091 2.12937599 3.2490103 4.847600
#> 29  13.5757576 2.32722570 3.5321446 5.130456
#> 30  14.0606061 2.46571995 3.5896468 5.160773
#> 31  14.5454545 2.46967699 3.5617595 5.096107
#> 32  15.0303030 2.47220804 3.4908926 4.960501
#> 33  15.5151515 2.47104014 3.3992469 4.757027
#> 34  16.0000000 2.39319868 3.2668680 4.576817
#> 35  16.4848485 2.28928519 3.1326931 4.447895
#> 36  16.9696970 2.15713740 2.9913133 4.241253
#> 37  17.4545455 2.08659687 2.8471128 4.128147
#> 38  17.9393939 1.91987891 2.7230724 3.921714
#> 39  18.4242424 1.76143940 2.6064411 3.836726
#> 40  18.9090909 1.64712071 2.4962695 3.768038
#> 41  19.3939394 1.54748896 2.3725683 3.680013
#> 42  19.8787879 1.46184739 2.2857870 3.549775
#> 43  20.3636364 1.34360389 2.1789456 3.424103
#> 44  20.8484848 1.20578889 2.0664801 3.302856
#> 45  21.3333333 1.10840946 1.9449901 3.185886
#> 46  21.8181818 1.03583438 1.8376003 3.080887
#> 47  22.3030303 0.94335301 1.7572593 3.005293
#> 48  22.7878788 0.88215916 1.7042435 2.919906
#> 49  23.2727273 0.81119385 1.6361774 2.811656
#> 50  23.7575758 0.75181134 1.5606143 2.736126
#> 51  24.2424242 1.49517587 2.2935634 3.462656
#> 52  24.7272727 2.19716984 3.2213680 4.748996
#> 53  25.2121212 2.57318006 3.6982625 5.326687
#> 54  25.6969697 2.78822249 3.8610268 5.580876
#> 55  26.1818182 2.88343720 3.9080684 5.578449
#> 56  26.6666667 2.86133530 3.8499181 5.379054
#> 57  27.1515152 2.77097576 3.7317946 5.244247
#> 58  27.6363636 2.72439259 3.6257553 5.181638
#> 59  28.1212121 2.59867195 3.4888543 5.072430
#> 60  28.6060606 2.43051149 3.3407217 4.969331
#> 61  29.0909091 2.29789950 3.1901635 4.848801
#> 62  29.5757576 2.08515393 3.0668188 4.712939
#> 63  30.0606061 1.95236781 2.9470710 4.546822
#> 64  30.5454545 1.84167023 2.8116615 4.386261
#> 65  31.0303030 1.71471145 2.6941128 4.231198
#> 66  31.5151515 1.57940320 2.5538748 4.080795
#> 67  32.0000000 1.45129558 2.4064379 3.949390
#> 68  32.4848485 1.32364329 2.3023396 3.848258
#> 69  32.9696970 1.20115600 2.1994307 3.735524
#> 70  33.4545455 1.12202285 2.1107691 3.625645
#> 71  33.9393939 1.02981576 2.0097222 3.538036
#> 72  34.4242424 0.95263961 1.9086012 3.449922
#> 73  34.9090909 0.87602695 1.8135253 3.361777
#> 74  35.3939394 0.81296041 1.7254947 3.273652
#> 75  35.8787879 0.74906720 1.6453811 3.185718
#> 76  36.3636364 0.68537819 1.5709781 3.098777
#> 77  36.8484848 0.62709105 1.4856007 3.008572
#> 78  37.3333333 0.57402230 1.3955928 2.918205
#> 79  37.8181818 0.52733637 1.3336940 2.830498
#> 80  38.3030303 0.48444589 1.2651966 2.745383
#> 81  38.7878788 0.44504300 1.2071202 2.662791
#> 82  39.2727273 0.40884453 1.1452255 2.582654
#> 83  39.7575758 0.37491665 1.0906001 2.504903
#> 84  40.2424242 0.34170326 1.0442701 2.429472
#> 85  40.7272727 0.31143238 0.9999114 2.356294
#> 86  41.2121212 0.28384331 0.9562282 2.285305
#> 87  41.6969697 0.25869846 0.9105670 2.216442
#> 88  42.1818182 0.23578126 0.8669855 2.149643
#> 89  42.6666667 0.21516974 0.8254975 2.084848
#> 90  43.1515152 0.19677828 0.7860027 2.021998
#> 91  43.6363636 0.17917030 0.7510781 1.991557
#> 92  44.1212121 0.16255698 0.7164120 1.933398
#> 93  44.6060606 0.14806635 0.6833562 1.879239
#> 94  45.0909091 0.13486790 0.6504468 1.839574
#> 95  45.5757576 0.12284635 0.6165430 1.780311
#> 96  46.0606061 0.11189672 0.5842783 1.721986
#> 97  46.5454545 0.10192340 0.5558546 1.665571
#> 98  47.0303030 0.09283930 0.5265425 1.611005
#> 99  47.5151515 0.08456511 0.4979019 1.560130
#> 100 48.0000000 0.07702860 0.4719558 1.512686
# }
```
