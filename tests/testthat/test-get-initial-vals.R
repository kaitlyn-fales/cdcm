test_that("get_initial_vals returns backup values when pathfinder fails", {
  fake_mod <- list(
    pathfinder = function(...) {
      stop("simulated pathfinder failure")
    }
  )

  toy_data <- list(
    m = 2,
    d_A = 3,
    d_B = 1,
    d_C = 1
  )

  expect_message(
    result <- get_initial_vals(fake_mod, toy_data),
    "Pathfinder failed"
  )

  # Same flat named-list shape as a successful pathfinder run
  expect_type(result, "list")
  expect_named(result, c("sigma", "nu_A", "nu_B", "nu_C", "beta"))

  expect_equal(result$sigma, rep(1, 2))
  expect_equal(result$nu_A, rep(0, 3))
  expect_equal(result$nu_B, rep(0, 1))
  expect_equal(result$nu_C, rep(0, 1))
  expect_null(result$z0)
  expect_equal(result$beta, rep(0, 2))
})

test_that("get_initial_vals fallback ignores custom pathfinder_init and uses backup defaults", {
  fake_mod <- list(
    pathfinder = function(...) {
      stop("simulated pathfinder failure")
    }
  )

  toy_data <- list(
    m = 2,
    d_A = 2,
    d_B = 1,
    d_C = 1
  )

  custom_init <- list(
    sigma = c(9, 9),
    nu_A = c(8, 8),
    nu_B = 7,
    nu_C = 6,
    beta = c(4, 4)
  )

  result <- get_initial_vals(fake_mod, toy_data, pathfinder_init = custom_init)

  expect_equal(result$sigma, c(1, 1))
  expect_equal(result$nu_A, c(0, 0))
  expect_null(result$z0)
})

test_that("get_initial_vals errors when required data components are missing", {
  fake_mod <- list(
    pathfinder = function(...) {
      stop("simulated pathfinder failure")
    }
  )

  bad_data <- list(
    m = 2,
    d_A = 3,
    d_B = 1
  )

  expect_error(
    get_initial_vals(fake_mod, bad_data),
    "missing required component"
  )
})

test_that("get_initial_vals backup includes rho only when ar1 = 1", {
  fake_mod <- list(
    pathfinder = function(...) {
      stop("simulated pathfinder failure")
    }
  )

  toy_data <- list(m = 2, d_A = 3, d_B = 1, d_C = 1, ar1 = 1L)

  result <- suppressMessages(get_initial_vals(fake_mod, toy_data))
  expect_equal(result$rho, rep(0, 2))

  toy_data$ar1 <- 0L
  result <- suppressMessages(get_initial_vals(fake_mod, toy_data))
  expect_null(result$rho)
})

test_that("get_initial_vals passes the seed to pathfinder (default 1234)", {
  seen_seed <- NULL
  fake_mod <- list(
    pathfinder = function(..., seed) {
      seen_seed <<- seed
      stop("simulated pathfinder failure")
    }
  )

  toy_data <- list(m = 2, d_A = 3, d_B = 1, d_C = 1)

  suppressMessages(get_initial_vals(fake_mod, toy_data))
  expect_equal(seen_seed, 1234)

  suppressMessages(get_initial_vals(fake_mod, toy_data, seed = 2001))
  expect_equal(seen_seed, 2001)
})
