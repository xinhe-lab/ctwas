test_that("ctwas_ser_rss works", {
  n = 1000
  p = 100
  # prior_weights = rep(1/p,p)
  prior_weights = rep(0.005,p)
  prior_variance_beta = 0.05
  prior_variance_z = prior_variance_beta * n
  V = matrix(rep(prior_variance_z, p), nrow = 1)
  simulated_data <- simulate_single_group(n, p,
                                          prior_weights,
                                          prior_variance = V,
                                          effect_scale = "z",
                                          compute_R = TRUE,
                                          seed = 1)
  z <- simulated_data$z
  R <- simulated_data$R

  # Fit SER model (summary statistics version) to z-scores
  ser_rss_res <- ctwas_ser_rss(z,
                               prior_variance = V,
                               prior_weights = prior_weights,
                               null_method = "susie")

  # Fit susie_rss with L = 1
  null_weight = max(0, 1 - sum(prior_weights))
  scaled_prior_weights = prior_weights/(1-null_weight)

  susie_rss_res <- susie_rss(z,
                             R,
                             prior_weights = scaled_prior_weights,
                             prior_variance = V,
                             estimate_prior_variance = FALSE,
                             L = 1,
                             max_iter = 1,
                             null_weight = null_weight,
                             warn_converge_fail = FALSE)

  expect_equal(drop(susie_rss_res$alpha)[1:p], drop(ser_rss_res$alpha))
  expect_equal(drop(susie_rss_res$mu2[1:p]), drop(ser_rss_res$mu2))
})

test_that("ctwas_ser_rss works under the null", {
  n = 1000
  p = 100
  # prior_weights = rep(1/p,p)
  prior_weights = rep(0.005,p)
  prior_variance_beta = 0.05
  prior_variance_z = prior_variance_beta * n
  V <- matrix(rep(prior_variance_z, p), nrow = 1)

  simulated_data <- simulate_single_group(n, p,
                                          prior_weights,
                                          prior_variance = V,
                                          effect_scale = "z",
                                          simulate_null_model = TRUE,
                                          compute_R = TRUE,
                                          seed = 1)
  z <- simulated_data$z
  R <- simulated_data$R

  ser_rss_susie_res <- ctwas_ser_rss(z,
                                     prior_variance = V,
                                     prior_weights = prior_weights,
                                     null_method = "susie")

  null_weight = max(0, 1 - sum(prior_weights))
  scaled_prior_weights = prior_weights/(1-null_weight)

  susie_rss_res <- susie_rss(z,
                             R,
                             prior_weights = scaled_prior_weights,
                             prior_variance = V,
                             estimate_prior_variance = FALSE,
                             L = 1,
                             max_iter = 1,
                             null_weight = null_weight,
                             warn_converge_fail = FALSE)

  expect_equal(drop(susie_rss_res$alpha)[1:p], drop(ser_rss_susie_res$alpha))
  expect_equal(drop(susie_rss_res$mu2)[1:p], drop(ser_rss_susie_res$mu2))
})

# simulate genotypes (0/1/2) and a phenotype with one causal variant
simulate_genotype_data <- function(n = 500, p = 30, causal = 3) {
  maf <- runif(p, 0.05, 0.5)
  X <- sapply(maf, function(f) as.numeric(rbinom(n, 2, f)))
  y <- 5 + 0.5 * X[, causal] + rnorm(n, sd = 2)
  list(X = X, y = y)
}

test_that("ctwas_ser matches susie with L = 1 using raw genotypes", {
  set.seed(1)
  dat <- simulate_genotype_data()
  p <- ncol(dat$X)
  prior_weights <- rep(0.005, p)
  scaled_prior_variance <- 0.05

  ser_res <- ctwas_ser(dat$X, dat$y,
                       scaled_prior_variance = scaled_prior_variance,
                       prior_weights = prior_weights,
                       null_method = "susie")

  null_weight <- 1 - sum(prior_weights)
  # susie adds a column for the null weight
  susie_res <- susie(dat$X, drop(scale(dat$y)),
                     scaled_prior_variance = matrix(scaled_prior_variance, nrow = 1, ncol = p + 1),
                     L = 1,
                     max_iter = 1,
                     residual_variance = 1,
                     prior_weights = prior_weights/(1-null_weight),
                     estimate_residual_variance = FALSE,
                     estimate_prior_variance = FALSE,
                     null_weight = null_weight,
                     standardize = TRUE,
                     intercept = TRUE,
                     warn_converge_fail = FALSE)

  expect_equal(ser_res$alpha, drop(susie_res$alpha)[1:p])
  expect_equal(ser_res$mu, drop(susie_res$mu)[1:p])
  expect_equal(ser_res$mu2, drop(susie_res$mu2)[1:p])
})

test_that("ctwas_ser matches ctwas_ser_rss using z-scores", {
  set.seed(1)
  dat <- simulate_genotype_data()
  n <- nrow(dat$X)
  p <- ncol(dat$X)
  prior_weights <- runif(p, 0.001, 0.02)
  z <- drop(cor(dat$X, dat$y)) * sqrt(n - 1)

  for (null_method in c("ctwas", "susie", "none")) {
    ser_res <- ctwas_ser(dat$X, dat$y,
                         scaled_prior_variance = 0.05,
                         prior_weights = prior_weights,
                         null_method = null_method)
    ser_rss_res <- ctwas_ser_rss(z,
                                 prior_variance = rep(0.05 * (n - 1), p),
                                 prior_weights = prior_weights,
                                 null_method = null_method)

    expect_equal(ser_res$alpha, ser_rss_res$alpha, label = null_method)
    expect_equal(ser_res$loglik, ser_rss_res$loglik, label = null_method)
    expect_equal(ser_res$mu2, ser_rss_res$mu2 / (n - 1), label = null_method)
  }

  # results do not depend on the location and scale of X and y
  res1 <- ctwas_ser(dat$X, dat$y, scaled_prior_variance = 0.05)
  res2 <- ctwas_ser(10 * dat$X - 3, dat$y / 4 + 1, scaled_prior_variance = 0.05)
  expect_equal(res1, res2)
})

test_that("ctwas_ser handles constant variables", {
  set.seed(1)
  dat <- simulate_genotype_data()
  dat$X[, 5] <- 1

  res <- ctwas_ser(dat$X, dat$y, scaled_prior_variance = 0.05)

  expect_false(anyNA(unlist(res)))
  # no information: BF = 1, posterior is the same as the prior
  expect_equal(res$lbf[5], 0)
  expect_equal(res$mu[5], 0)
  expect_equal(res$post_var[5], 0.05)
})

test_that("ctwas_ser checks the lengths of inputs", {
  X <- matrix(rnorm(40), nrow = 10)
  y <- rnorm(10)

  expect_error(ctwas_ser(X, y[-1], 0.05), "number of rows in X")
  expect_error(ctwas_ser(X, y, 0.05, prior_weights = c(0.1, 0.1)), "Prior weights must have length")
  expect_error(ctwas_ser(X, y, c(0.05, 0.1)), "scaled_prior_variance must have length")
})
