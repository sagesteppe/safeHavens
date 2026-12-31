library(testthat)

test_that("KMedoidsBasedSample returns expected structure", {

  # Create 5 points
  n_sites <- 5
  df <- data.frame(
    site_id = 1:n_sites,
    lat = runif(n_sites, 0, 10),
    lon = runif(n_sites, 0, 10),
    required = c(TRUE, rep(FALSE, n_sites-1)),
    coord_uncertainty = 0
  )

  dist_mat <- sapply(seq_len(nrow(df)), function(i) {
    greatCircleDistance(df$lat[i], df$lon[i], df$lat, df$lon)
  })

  input_data <- list(distances = dist_mat, sites = df)

  res <- KMedoidsBasedSample(input_data, n = 3, n_bootstrap = 10, n_restarts = 1, n_local_search_iter = 5, verbose = FALSE)

  expect_true(all(c("input_data", "selected_sites", "stability_score", "stability", "settings") %in% names(res)))
  expect_equal(nrow(res$input_data), n_sites)
  expect_true(all(res$input_data$selected %in% c(TRUE, FALSE)))
  expect_true(is.numeric(res$stability_score))
})

test_that("KMedoidsBasedSample respects required sites", {

  df <- data.frame(
    site_id = 1:4,
    lat = c(0, 1, 2, 3),
    lon = c(0, 1, 2, 3),
    required = c(TRUE, FALSE, FALSE, FALSE),
    coord_uncertainty = 0
  )

  dist_mat <- sapply(seq_len(nrow(df)), function(i) {
    greatCircleDistance(df$lat[i], df$lon[i], df$lat, df$lon)
  })

  input_data <- list(distances = dist_mat, sites = df)

  res <- KMedoidsBasedSample(input_data, n = 2, n_bootstrap = 5, n_restarts = 1, n_local_search_iter = 3, verbose = FALSE)

  # required site should always be in the solution
  expect_true(all(df$site_id[df$required] %in% res$selected_sites))
})

test_that("required column is created if missing", {

  df <- data.frame(
    site_id = 1:5,
    lat = runif(5),
    lon = runif(5),
    coord_uncertainty = 0
  )

  dist_mat <- sapply(seq_len(nrow(df)), function(i) {
    greatCircleDistance(df$lat[i], df$lon[i], df$lat, df$lon)
  })

  res <- KMedoidsBasedSample(
    input_data = list(distances = dist_mat, sites = df),
    n = 2,
    n_bootstrap = 1,
    n_restarts = 1,
    verbose = FALSE
  )

  expect_true("required" %in% names(res$input_data))
})

test_that("dropout disabled works", {

  df <- data.frame(
    site_id = 1:6,
    lat = runif(6),
    lon = runif(6),
    required = FALSE,
    coord_uncertainty = 0
  )

  dist_mat <- sapply(seq_len(nrow(df)), function(i) {
    greatCircleDistance(df$lat[i], df$lon[i], df$lat, df$lon)
  })

  res <- KMedoidsBasedSample(
    list(distances = dist_mat, sites = df),
    n = 3,
    dropout_prob = 0,
    n_bootstrap = 2,
    n_restarts = 1,
    verbose = FALSE
  )

  expect_length(res$selected_sites, 3)
})


test_that("environmental distance skips jitter", {

  df <- data.frame(
    site_id = 1:5,
    lat = runif(5),
    lon = runif(5),
    required = FALSE,
    coord_uncertainty = 50000
  )

  dist_mat <- matrix(runif(25), 5)

  res <- KMedoidsBasedSample(
    list(distances = dist_mat, sites = df),
    n = 2,
    n_bootstrap = 1,
    n_restarts = 1,
    distance_type = "environmental",
    verbose = FALSE
  )

  expect_length(res$selected_sites, 2)
})

test_that("pam_fixed respects fixed medoids", {

  set.seed(1)
  dist_mat <- matrix(runif(25), 5)
  diag(dist_mat) <- 0

  res <- pam_fixed(dist_mat, k = 2, fixed_ids = 1)

  expect_true(1 %in% res$medoids)
  expect_length(res$medoids, 2)
})


test_that("greatCircleDistance returns zero for identical points", {
  d <- greatCircleDistance(0, 0, 0, 0)
  expect_equal(d, 0)
})


test_that("jitter_coords handles zero and NA uncertainty", {

  j <- jitter_coords(
    lat = c(0, 1),
    lon = c(0, 1),
    uncertainty_m = c(NA, 0)
  )

  expect_equal(j$jittered_lat, c(0, 1))
  expect_equal(j$jittered_lon, c(0, 1))
})

# small deterministic input for the `verbose` and jitter tests
kmedoids_test_data <- function() {
  df <- data.frame(
    site_id = 1:6,
    lat = c(0, 1, 2, 5, 6, 9),
    lon = c(0, 2, 1, 6, 5, 9),
    required = c(TRUE, rep(FALSE, 5)),
    coord_uncertainty = 0
  )

  dist_mat <- sapply(seq_len(nrow(df)), function(i) {
    greatCircleDistance(df$lat[i], df$lon[i], df$lat, df$lon)
  })

  list(distances = dist_mat, sites = df)
}

test_that("verbose = FALSE is silent", {

  expect_silent(
    KMedoidsBasedSample(
      kmedoids_test_data(),
      n = 2,
      n_bootstrap = 3,
      n_restarts = 1,
      verbose = FALSE
    )
  )
})

test_that("verbose = TRUE prints run settings and a completed progress bar", {

  out <- capture.output(
    res <- KMedoidsBasedSample(
      kmedoids_test_data(),
      n = 2,
      n_bootstrap = 3,
      n_restarts = 1,
      verbose = TRUE
    )
  )
  out <- paste(out, collapse = "\n")

  expect_match(
    out,
    "Sites: 6 | Seeds: 1 | Requested: 2 | Coord. Uncertain: 0 | BS Replicates: 3",
    fixed = TRUE
  )
  expect_match(out, "100%", fixed = TRUE)
})

test_that("verbose does not alter the results", {

  run <- function(verbose) {
    set.seed(42)
    KMedoidsBasedSample(
      kmedoids_test_data(),
      n = 2,
      n_bootstrap = 5,
      dropout_prob = 0.2, # drop a site per replicate, so that the RNG is used
      n_restarts = 1,
      verbose = verbose
    )
  }

  quiet <- run(FALSE)
  capture.output(loud <- run(TRUE))

  expect_identical(loud, quiet)
})

test_that("update_distances_jitter moves only the uncertain sites", {

  set.seed(1)
  input <- kmedoids_test_data()
  input$sites$coord_uncertainty[2] <- 50000 # meters

  res <- update_distances_jitter(input$distances, input$sites, uncertain_idx = 2)

  # distances to and from the uncertain site change, by no more than its uncertainty
  shift <- abs(res[2, -2] - input$distances[2, -2])
  expect_true(all(shift > 0))
  expect_true(all(shift <= 50 * 1.01)) # km, small tolerance for degree conversion
  expect_equal(res, t(res))
  expect_equal(res[2, 2], 0)

  # distances among all other sites are untouched
  expect_equal(res[-2, -2], input$distances[-2, -2])
})

test_that("more required sites than n is an error, but as many as n is not", {

  input <- kmedoids_test_data()
  input$sites$required[1:3] <- TRUE

  expect_error(
    KMedoidsBasedSample(input, n = 2, n_bootstrap = 1, verbose = FALSE),
    "required sites \\(3\\) exceeds"
  )

  res <- KMedoidsBasedSample(input, n = 3, n_bootstrap = 2, verbose = FALSE)
  expect_setequal(res$selected_sites, 1:3)
})
