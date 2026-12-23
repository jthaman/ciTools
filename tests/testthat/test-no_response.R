test_that("glm simulation methods work when df omits the response variable", {
  # Gamma GLM (reprex from issue #45)
  mod_gamma <- glm(mpg ~ disp, family = Gamma(), data = mtcars)
  new_df <- data.frame(disp = seq(min(mtcars$disp), max(mtcars$disp), length.out = 5))
  new_with_resp <- transform(new_df, mpg = 999)

  set.seed(123)
  pi_no_y <- add_pi(new_df, mod_gamma, nSims = 100)
  set.seed(123)
  pi_with_y <- add_pi(new_with_resp, mod_gamma, nSims = 100)
  pi_with_y$mpg <- NULL
  expect_equal(pi_no_y, pi_with_y)
  expect_true(all(c("pred", "LPB0.025", "UPB0.975") %in% names(pi_no_y)))

  # Poisson GLM: add_pi, add_probs, add_quantile
  mod_pois <- glm(carb ~ disp, family = poisson(), data = mtcars)
  expect_warning(
    pi_pois <- add_pi(new_df, mod_pois, nSims = 50),
    "approximate"
  )
  expect_warning(
    probs_pois <- add_probs(new_df, mod_pois, q = 2, nSims = 50),
    "approximate"
  )
  expect_warning(
    quant_pois <- add_quantile(new_df, mod_pois, p = 0.5, nSims = 50),
    "approximate"
  )
  expect_equal(nrow(pi_pois), nrow(new_df))
  expect_equal(nrow(probs_pois), nrow(new_df))
  expect_equal(nrow(quant_pois), nrow(new_df))

  # Quasipoisson GLM (overdispersed): add_pi, add_quantile
  set.seed(7)
  qp_dat <- data.frame(x = 1:30, y = MASS::rnegbin(30, mu = exp(1 + 0.05 * (1:30)), theta = 2))
  mod_qp <- glm(y ~ x, family = quasipoisson(), data = qp_dat)
  qp_new <- data.frame(x = c(5, 15, 25))
  expect_warning(
    pi_qp <- add_pi(qp_new, mod_qp, nSims = 50),
    "approximate"
  )
  quant_qp <- add_quantile(qp_new, mod_qp, p = 0.5, nSims = 50)
  expect_equal(nrow(pi_qp), nrow(qp_new))
  expect_equal(nrow(quant_qp), nrow(qp_new))
})

test_that("glm handles poly, factor subsets, x = TRUE, single row, and intercept-only without response", {
  dat <- transform(mtcars, fcyl = factor(cyl))
  mod <- glm(mpg ~ poly(disp, 2) + fcyl, family = Gamma(), data = dat, x = TRUE)
  new_df <- data.frame(disp = c(100, 200), fcyl = "4")

  res <- add_pi(new_df, mod, nSims = 50)
  expect_equal(nrow(res), 2)
  expect_equal(res$pred, as.numeric(predict(mod, newdata = new_df, type = "response")))

  # Single-row newdata
  res_one <- add_pi(new_df[1, , drop = FALSE], mod, nSims = 50)
  expect_equal(nrow(res_one), 1)

  # Intercept-only model
  mod_int <- glm(carb ~ 1, family = poisson(), data = mtcars)
  expect_warning(
    res_int <- add_pi(data.frame(disp = c(100, 200)), mod_int, nSims = 50),
    "approximate"
  )
  expect_equal(nrow(res_int), 2)
})

test_that("negbin methods work when df omits the response variable", {
  set.seed(11)
  nb_dat <- data.frame(x = 1:40, y = MASS::rnegbin(40, mu = exp(1 + 0.04 * (1:40)), theta = 3))
  mod_nb <- MASS::glm.nb(y ~ x, data = nb_dat)
  new_df <- data.frame(x = c(5, 20, 35))
  new_with_resp <- transform(new_df, y = 999)

  set.seed(123)
  pi_no_y <- add_pi(new_df, mod_nb, nSims = 50)
  set.seed(123)
  pi_with_y <- add_pi(new_with_resp, mod_nb, nSims = 50)
  pi_with_y$y <- NULL
  expect_equal(pi_no_y, pi_with_y)

  probs_nb <- add_probs(new_df, mod_nb, q = 3, nSims = 50)
  quant_nb <- add_quantile(new_df, mod_nb, p = 0.5, nSims = 50)
  expect_equal(nrow(probs_nb), nrow(new_df))
  expect_equal(nrow(quant_nb), nrow(new_df))
})

test_that("survreg add_probs works when df omits survival response variables", {
  sdat <- survival::stanford2[, 1:4]
  sdat <- sdat[complete.cases(sdat), ]
  mod_surv <- survival::survreg(
    survival::Surv(time, status) ~ age + I(age^2),
    data = sdat,
    dist = "lognormal"
  )
  snew <- data.frame(age = c(30, 40, 50))
  snew_with_resp <- transform(snew, time = 100, status = 1)

  probs_no_y <- add_probs(snew, mod_surv, q = 500)
  probs_with_y <- add_probs(snew_with_resp, mod_surv, q = 500)
  probs_with_y$time <- NULL
  probs_with_y$status <- NULL
  expect_equal(probs_no_y, probs_with_y)
})
