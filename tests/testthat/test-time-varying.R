# Time-varying covariates and inter-occasion variability: the event-stepping
# path of the Stan program, run as standalone generated quantities with fixed
# parameters (no sampling).

stan_conc <- function(model, data, theta, beta = numeric(), kappa = NULL) {
  prep <- suppressMessages(prepare_data(model, data))
  pri <- resolve_priors(model, NULL, data_scale(model, prep))
  sd <- stan_data(model, prep, pri, FALSE)
  sd$want_ipred <- 1L
  v <- stats::setNames(log(theta), paste0("mu_raw[", seq_along(theta), "]"))
  if (length(beta)) v <- c(v, stats::setNames(beta, paste0("beta[", seq_along(beta), "]")))
  ne <- sd$n_eta
  if (ne) {
    v <- c(v, stats::setNames(rep(0.1, ne), paste0("omega[", seq_len(ne), "]")),
           stats::setNames(rep(0, ne), paste0("zbar[", seq_len(ne), "]")))
    for (i in seq_len(sd$N - 1)) for (e in seq_len(ne)) v[sprintf("u[%d,%d]", e, i)] <- 0
  }
  ns <- if (sd$err == 3) 2 else 1
  v <- c(v, stats::setNames(rep(0.1, ns), paste0("sigma[", seq_len(ns), "]")))
  if (sd$n_iov) {
    v <- c(v, stats::setNames(rep(1, sd$n_iov), paste0("omega_iov[", seq_len(sd$n_iov), "]")))
    for (q in seq_len(sd$n_iov)) for (o in seq_len(sd$n_occ)) {
      v[sprintf("z_iov[%d,%d]", o, q)] <- if (is.null(kappa)) 0 else kappa[o]
    }
  }
  dm <- matrix(v, 1, dimnames = list(NULL, names(v)))
  gq <- utils::capture.output(res <- rstan::gqs(stanmodels$popk, data = sd, draws = dm))
  list(conc = as.vector(rstan::extract(res, "ipred")$ipred), prep = prep)
}

tv_data <- function(doses, times, switch_at = 24) {
  d <- do.call(rbind, lapply(1:2, function(i) rbind(
    data.frame(ID = i, doses, DV = NA, EVID = 1),
    data.frame(ID = i, TIME = times, AMT = 0, RATE = 0, SS = 0, II = 0, ADDL = 0, DV = 1, EVID = 0))))
  d$OCC <- ifelse(d$TIME < switch_at, 1, 2)
  d$WT <- ifelse(d$TIME < switch_at, 70, 100)
  d[order(d$ID, d$TIME, -d$EVID), ]
}

# Classical RK4 on the compartment ODEs, parameters given as a function of time.
rk4_conc <- function(times, doses, parf, structure, route, h = 0.002) {
  oral <- route == "oral"
  n <- (structure == "2cmt") + 1 + oral
  cc <- oral + 1
  f <- function(t, x) {
    p <- parf(t)
    dx <- numeric(n)
    if (oral) {
      ka <- p[length(p)]
      dx[1] <- -ka * x[1]
      dx[cc] <- ka * x[1]
    }
    dx[cc] <- dx[cc] - p[1] / p[2] * x[cc]
    if (structure == "2cmt") {
      k12 <- p[3] / p[2]
      k21 <- p[3] / p[4]
      dx[cc] <- dx[cc] - k12 * x[cc] + k21 * x[cc + 1]
      dx[cc + 1] <- k12 * x[cc] - k21 * x[cc + 1]
    }
    dx
  }
  x <- numeric(n)
  out <- numeric(length(times))
  for (t in seq(0, max(times), by = h)) {
    for (j in which(abs(doses$time - t) < h / 2)) x[if (oral) 1 else cc] <- x[if (oral) 1 else cc] + doses$amt[j]
    for (j in which(abs(times - t) < h / 2)) out[j] <- x[cc] / parf(t)[2]
    k1 <- f(t, x); k2 <- f(t + h / 2, x + h / 2 * k1)
    k3 <- f(t + h / 2, x + h / 2 * k2); k4 <- f(t + h, x + h * k3)
    x <- x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  out
}

test_that("segments carry covariates forward and index occasions", {
  d <- data.frame(ID = c(1, 1, 1, 1, 2, 2, 2), TIME = c(0, 1, 24, 30, 0, 2, 5),
                  AMT = c(100, 0, 100, 0, 100, 0, 0), DV = c(NA, 2, NA, 1, NA, 3, 2),
                  WT = c(70, ".", 80, ".", 60, 60, 60), OCC = c(1, 1, 2, 2, 1, 1, 1))
  m <- pk_model("1cmt", "iv", iov = "CL", covariates = list(CL ~ (WT / 70)^0.75))
  p <- suppressWarnings(prepare_data(m, d))
  expect_true(p$tv)
  expect_equal(p$seg$start, c(-Inf, 24, -Inf))
  expect_equal(p$seg$WT, c(70, 80, 60))
  expect_equal(p$seg$occ, c(1L, 2L, 3L))
  expect_equal(p$cov$WT, c(70, 60))
  m2 <- pk_model("1cmt", "iv", covariates = list(CL ~ (WT / 70)^0.75))
  expect_false(suppressMessages(prepare_data(m2, d[d$ID == 2, ]))$tv)
  expect_error(prepare_data(pk_model("1cmt", "iv", iov = "CL"), d[, names(d) != "OCC"]), "OCC")
  expect_error(pk_model("1cmt", "iv", iov = "KA"), "Unknown")
})

test_that("event stepping equals the closed form when parameters are constant", {
  skip_on_cran()
  times <- c(0.5, 1, 2, 5, 11, 12.5, 23, 24, 25, 30, 47, 49)
  cases <- list(
    list("1cmt", "iv", c(CL = 3, V = 30), data.frame(TIME = 0, AMT = 100, RATE = 0, SS = 0, II = 12, ADDL = 3)),
    list("1cmt", "iv", c(CL = 3, V = 30), data.frame(TIME = 0, AMT = 100, RATE = 50, SS = 0, II = 12, ADDL = 3)),
    list("1cmt", "oral", c(CL = 3, V = 30, KA = 1.2), data.frame(TIME = 0, AMT = 100, RATE = 0, SS = 1, II = 12, ADDL = 3)),
    list("2cmt", "iv", c(CL = 3, V1 = 20, Q = 5, V2 = 50), data.frame(TIME = 0, AMT = 100, RATE = 40, SS = 1, II = 12, ADDL = 3)),
    list("2cmt", "iv", c(CL = 3, V1 = 20, Q = 5, V2 = 50), data.frame(TIME = 0, AMT = 100, RATE = 0, SS = 1, II = 12, ADDL = 3)),
    list("2cmt", "oral", c(CL = 3, V1 = 20, Q = 5, V2 = 50, KA = 0.8),
         data.frame(TIME = c(0, 24), AMT = c(100, 300), RATE = 0, SS = 0, II = 0, ADDL = 0)))
  for (cs in cases) {
    m <- pk_model(cs[[1]], cs[[2]], iiv = "CL", iov = "CL")
    r <- suppressWarnings(stan_conc(m, tv_data(cs[[4]], times), cs[[3]]))
    one <- r$prep$obs$sid == 1
    ref <- pk_conc(r$prep$obs$time[one], r$prep$dose[r$prep$dose$sid == 1, ], cs[[3]], cs[[1]], cs[[2]])
    expect_equal(r$conc[one], ref, tolerance = 1e-10)
  }
})

test_that("time-varying covariates and occasion effects match an ODE solution", {
  skip_on_cran()
  times <- c(1, 5, 12.5, 23, 25.25, 30, 47.5)
  doses <- data.frame(TIME = c(0, 24), AMT = c(100, 300), RATE = 0, SS = 0, II = 0, ADDL = 0)
  th <- c(CL = 3, V1 = 20, Q = 5, V2 = 50, KA = 0.8)
  dose_tab <- data.frame(time = c(0, 24), amt = c(100, 300))

  m <- pk_model("2cmt", "oral", iiv = "CL", covariates = list(CL ~ (WT / 70)^0.75, V1 ~ (WT / 70)))
  r <- stan_conc(m, tv_data(doses, times), th)
  parf <- function(t) {
    p <- th
    if (t >= 24) p[1:2] <- p[1:2] * c((100 / 70)^0.75, 100 / 70)
    p
  }
  expect_equal(r$conc[r$prep$obs$sid == 1], rk4_conc(times, dose_tab, parf, "2cmt", "oral"), tolerance = 1e-6)

  m <- pk_model("2cmt", "oral", iiv = "CL", iov = "CL")
  r <- suppressWarnings(stan_conc(m, tv_data(doses, times), th, kappa = c(0.3, -0.4, 0.3, -0.4)))
  parf <- function(t) {
    p <- th
    p[1] <- p[1] * exp(if (t >= 24) -0.4 else 0.3)
    p
  }
  expect_equal(r$conc[r$prep$obs$sid == 1], rk4_conc(times, dose_tab, parf, "2cmt", "oral"), tolerance = 1e-6)
})

test_that("fits with occasions and time-varying covariates run and predict", {
  skip_on_cran()
  set.seed(3)
  rows <- lapply(1:8, function(i) {
    wt <- c(60, 75) + i
    cl <- 3 * exp(rnorm(1, 0, 0.2)) * exp(rnorm(2, 0, 0.2)) * (wt / 70)^0.75
    obs_t <- c(1, 2, 4, 8, 12)
    c1 <- pk_conc(obs_t, dose_regimen(100), c(CL = cl[1], V = 30, KA = 1), "1cmt", "oral")
    c2 <- pk_conc(obs_t, dose_regimen(100), c(CL = cl[2], V = 30, KA = 1), "1cmt", "oral")
    rbind(data.frame(ID = i, TIME = c(0, 48), AMT = 100, DV = NA, EVID = 1, OCC = 1:2, WT = wt),
          data.frame(ID = i, TIME = c(obs_t, 48 + obs_t), AMT = 0, DV = c(c1, c2) * exp(rnorm(10, 0, 0.1)),
                     EVID = 0, OCC = rep(1:2, each = 5), WT = rep(wt, each = 5)))
  })
  d <- do.call(rbind, rows)
  d <- d[order(d$ID, d$TIME), ]
  m <- pk_model("1cmt", "oral", iiv = c("CL", "V"), iov = "CL", covariates = list(CL ~ (WT / 70)^0.75))
  fit <- suppressWarnings(bpk_fit(m, d, chains = 1, iter = 300, seed = 1, refresh = 0))
  sm <- summary(fit)
  expect_true("omega_iov_CL" %in% sm$variable)
  expect_true(all(is.finite(sm$q50)))
  pr <- predict(fit, ndraws = 20)
  expect_equal(nrow(pr), nrow(fit$prep$obs))
  expect_true(all(is.finite(pr$q50)))
  grid <- predict(fit, times = c(0, 6, 54), ndraws = 20)
  expect_equal(nrow(grid), 3 * fit$prep$N)
  reg <- predict(fit, regimen = dose_regimen(100, ii = 24, n = 2), ndraws = 20, covariates = list(WT = 70))
  expect_true(all(is.finite(reg$q50)))
})
