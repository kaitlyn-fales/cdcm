toy_dat <- list(
  times = c(2, 4, 6, 8),
  u = matrix(c(
    0,
    1,
    0,
    1
  ), ncol = 1),
  y_obs = matrix(c(
    0.1, 0.2,
    0.0, 0.1,
    0.2, 0.3,
    0.1, 0.4
  ), ncol = 2, byrow = TRUE)
)

toy_idxs <- list(
  A_idxs = matrix(c(
    1, 1,
    2, 1,
    1, 2,
    2, 2
  ), ncol = 2, byrow = TRUE),
  B_idxs = matrix(c(
    2, 1, 1
  ), ncol = 3, byrow = TRUE),
  C_idxs = matrix(c(
    1, 1
  ), ncol = 2, byrow = TRUE)
)

test_that("get_stan_dat returns a list and warns for weak toy design", {
  expect_warning(
    stan_dat <- get_stan_dat(toy_dat, toy_idxs),
    "Experimental design may not satisfy sufficient identifiability conditions"
  )

  expect_type(stan_dat, "list")
  expect_true(length(stan_dat) > 0)
})

test_that("get_stan_dat errors for malformed idxs", {
  bad_idxs <- list(
    A_idxs = matrix(c(1, 1), ncol = 2),
    B_idxs = NULL,
    C_idxs = matrix(c(1, 1), ncol = 2)
  )

  expect_error(
    get_stan_dat(toy_dat, bad_idxs),
    "`hypothesis_idxs\\$B_idxs` must be a matrix."
  )
})

test_that("get_stan_dat errors when u has wrong number of rows", {
  bad_dat <- toy_dat
  bad_dat$u <- bad_dat$u[-1, , drop = FALSE]

  expect_error(
    get_stan_dat(bad_dat, toy_idxs),
    "same number of rows"
  )
})

test_that("get_stan_dat errors when times are not strictly increasing", {
  bad_dat <- toy_dat
  bad_dat$times <- c(1, 2, 2, 3)

  expect_error(
    get_stan_dat(bad_dat, toy_idxs),
    "strictly increasing"
  )
})

test_that("get_stan_dat errors when times are not equally spaced", {
  bad_dat <- toy_dat
  bad_dat$times <- c(1, 2, 4, 5)

  expect_error(
    get_stan_dat(bad_dat, toy_idxs),
    "equally spaced"
  )
})

test_that("get_stan_dat errors when times are not positive", {
  bad_dat <- toy_dat
  bad_dat$times <- c(0, 1, 2, 3)

  expect_error(
    get_stan_dat(bad_dat, toy_idxs),
    "positive values"
  )
})

test_that("get_stan_dat passes the ar1 flag and sigma_rho", {
  stan_dat <- suppressWarnings(get_stan_dat(toy_dat, toy_idxs))
  expect_identical(stan_dat$ar1, 0L)
  expect_equal(stan_dat$sigma_rho, 0.5)

  stan_dat <- suppressWarnings(get_stan_dat(toy_dat, toy_idxs, ar1 = TRUE, sigma_rho = 0.3))
  expect_identical(stan_dat$ar1, 1L)
  expect_equal(stan_dat$sigma_rho, 0.3)

  expect_error(get_stan_dat(toy_dat, toy_idxs, ar1 = 1), "`ar1` must be TRUE or FALSE.")
  expect_error(get_stan_dat(toy_dat, toy_idxs, sigma_rho = 0), "`sigma_rho` must be")
})

test_that("get_stan_dat defaults to the TR-grid convolution", {
  stan_dat <- suppressWarnings(get_stan_dat(toy_dat, toy_idxs))
  expect_equal(stan_dat$micro, 0L)
  expect_equal(stan_dat$M, 1L)
  expect_equal(stan_dat$micro_index, 0L)
  expect_equal(stan_dat$hrf_length, 32)
})

test_that("get_stan_dat passes micro-time settings", {
  stan_dat <- suppressWarnings(
    get_stan_dat(toy_dat, toy_idxs, micro = TRUE, M = 4, micro_index = 1)
  )
  expect_equal(stan_dat$micro, 1L)
  expect_equal(stan_dat$M, 4L)
  expect_equal(stan_dat$micro_index, 1L)
})

test_that("get_stan_dat validates micro-time settings", {
  expect_error(
    suppressWarnings(get_stan_dat(toy_dat, toy_idxs, micro = TRUE, ode_solver_type = 0)),
    "requires the piecewise analytic solver"
  )
  expect_error(get_stan_dat(toy_dat, toy_idxs, M = 0), "`M` must be a single positive integer.")
  expect_error(get_stan_dat(toy_dat, toy_idxs, micro_index = 2), "`micro_index` must be 0 or 1.")

  shifted <- toy_dat
  shifted$times <- toy_dat$times + 1
  expect_error(
    suppressWarnings(get_stan_dat(shifted, toy_idxs, micro = TRUE, M = 2)),
    "requires `data\\$times\\[1\\]` to equal the TR"
  )
})
