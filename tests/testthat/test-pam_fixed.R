test_that("pam_fixed respects fixed medoids", {
  d <- as.matrix(dist(matrix(runif(20), ncol = 2)))
  res <- pam_fixed(d, k = 2, fixed_ids = 1)
  expect_true(1 %in% res$medoids)
})


test_that("pam_fixed uses a supplied start and respects max_iter", {
  d <- as.matrix(dist(c(1:5, 101:105)))
  cost <- function(meds) sum(apply(d[, meds], 1, min))

  # no passes allowed: the start is returned untouched
  stopped <- pam_fixed(d, k = 2, fixed_ids = integer(0), init = c(1, 2), max_iter = 0)
  expect_setequal(stopped$medoids, c(1, 2))
  expect_equal(stopped$total_cost, cost(c(1, 2)))

  # free to run: finds the middle of each group from the same poor start
  solved <- pam_fixed(d, k = 2, fixed_ids = integer(0), init = c(1, 2))
  expect_setequal(solved$medoids, c(3, 8))
})

test_that("pam_fixed keeps fixed medoids when given a start", {
  d <- as.matrix(dist(c(1:5, 101:105)))
  res <- pam_fixed(d, k = 2, fixed_ids = 1, init = 2)
  expect_setequal(res$medoids, c(1, 8))
})

test_that("pam_fixed ignores dimnames, which stop matching positions after dropout", {
  d <- as.matrix(dist(c(1:5, 101:105)))[-(1:2), -(1:2)] # names 3-10, positions 1-8

  # no passes, so that this is the PAM start itself
  named <- pam_fixed(d, k = 2, fixed_ids = integer(0), max_iter = 0)
  unnamed <- pam_fixed(unname(d), k = 2, fixed_ids = integer(0), max_iter = 0)

  expect_setequal(named$medoids, c(2, 6))
  expect_setequal(named$medoids, unnamed$medoids)
})
