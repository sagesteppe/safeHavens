test_that("bootstrap iteration returns valid solution size", {
  d <- as.matrix(dist(matrix(runif(40), ncol = 2)))
  df <- data.frame(lat = runif(20), lon = runif(20))
  
  res <- run_bootstrap_iteration(
    distances = d,
    sites_df = df,
    n = 3,
    seeds = integer(0),
    available_sites = 1:20,
    uncertain_idx = integer(0),
    n_local_search_iter = 10,
    n_restarts = 1,
    distance_type = "geographic"
  )
  
  expect_length(res$solution, 3)
})


test_that("restarts never worsen the solution, and can improve it", {

  solve_with <- function(d, n_restarts) {
    run_bootstrap_iteration(
      distances = d,
      sites_df = data.frame(lat = numeric(20), lon = numeric(20)),
      n = 5,
      seeds = 3L,
      available_sites = 1:20,
      uncertain_idx = integer(0),
      n_local_search_iter = 100,
      n_restarts = n_restarts,
      distance_type = "geographic"
    )
  }

  set.seed(1)
  gain <- replicate(25, {
    d <- as.matrix(dist(matrix(runif(40), ncol = 2)))
    one <- solve_with(d, 1)
    many <- solve_with(d, 10)

    expect_true(3L %in% many$solution) # required site survives random starts
    expect_length(unique(many$solution), 5)
    many$objective - one$objective
  })

  expect_true(all(gain >= 0))
  expect_true(any(gain > 1e-8))
})

test_that("restarts work when every selected site is required", {
  d <- as.matrix(dist(1:6))
  res <- run_bootstrap_iteration(
    distances = d,
    sites_df = data.frame(lat = 1:6, lon = 1:6),
    n = 2,
    seeds = c(1L, 2L),
    available_sites = 1:6,
    uncertain_idx = integer(0),
    n_local_search_iter = 10,
    n_restarts = 3,
    distance_type = "geographic"
  )
  expect_setequal(res$solution, c(1, 2))
})
