library(testthat)
library(sf)

test_that("PrioritizeSample returns sf object with correct columns", {

  # Create a simple test polygon
  poly_g <- sf::st_as_sf(
    data.frame(ID = 1),
    geometry = sf::st_sfc(
      sf::st_polygon(list(rbind(
        c(0,0), c(0,10), c(10,10), c(10,0), c(0,0)
      )))
    ),
    crs = 32617
  )

  res <- PrioritizeSample(poly_g, n_breaks = 3, verbose = FALSE, metric = "var")

  expect_s3_class(res$Geometry, "sf")
  expect_true(all(c("ID", "SampleOrder", "Level", "geometry") %in% colnames(res$Geometry)))
  expect_true(all(res$Geometry$Level %in% 1:3))
  expect_equal(sf::st_crs(res$Geometry), sf::st_crs(poly_g))
})

test_that("PrioritizeSample handles multiple polygons", {

  polys <- sf::st_as_sf(
    data.frame(ID = 1:2),
    geometry = sf::st_sfc(
      sf::st_polygon(list(rbind(c(0,0),c(0,10),c(10,10),c(10,0),c(0,0)))),
      sf::st_polygon(list(rbind(c(20,0),c(20,10),c(30,10),c(30,0),c(20,0))))
    ),
    crs = 32617
  )

  res <- PrioritizeSample(polys, n_breaks = 2, metric = "sd", verbose = FALSE)
  expect_equal(unique(res$Geometry$ID), 1:2)
  expect_true(all(res$Geometry$Level %in% 1:2))
})

test_that("PrioritizeSample stops for longlat coordinates", {
  library(sf)
  poly <- sf::st_read(system.file("shape/nc.shp", package="sf"), quiet = TRUE) |>
        dplyr::select(NAME) |>
        sf::st_transform(5070)  #
  poly_ll <- sf::st_transform(poly, 4326)
  expect_error(PrioritizeSample(poly_ll), "requires planar")
})

test_that("PrioritizeSample repairs invalid voronoi cells before intersecting", {
  square <- sf::st_as_sf(
    data.frame(ID = 1),
    geometry = sf::st_sfc(
      sf::st_polygon(list(rbind(c(0,0), c(0,10), c(10,10), c(10,0), c(0,0))))
    ),
    crs = 32617
  )

  # GEOS only rarely returns a self-intersecting cell, so supply one
  bowtie <- sf::st_polygon(list(rbind(c(-1,-1), c(11,11), c(11,-1), c(-1,11), c(-1,-1))))
  intersected <- NULL
  real_intersection <- sf::st_intersection
  testthat::local_mocked_bindings(
    st_voronoi = function(x, ...) {
      sf::st_sfc(sf::st_geometrycollection(list(bowtie)), crs = sf::st_crs(x))
    },
    st_intersection = function(x, y, ...) {
      intersected <<- x
      real_intersection(x, y, ...)
    },
    .package = "sf"
  )

  res <- PrioritizeSample(square, n_breaks = 3, verbose = FALSE)
  expect_true(all(sf::st_is_valid(intersected)))
  expect_s3_class(res$Geometry, "sf")
})

test_that("PrioritizeSample handles units with an empty distance band", {
  sq <- function(x0, w) {
    list(rbind(c(x0,0), c(x0,w), c(x0+w,w), c(x0+w,0), c(x0,0)))
  }
  # two distant parts: no points are a middling distance from the center
  x <- sf::st_as_sf(
    data.frame(ID = 1:2),
    geometry = sf::st_sfc(
      sf::st_multipolygon(list(sq(0, 10), sq(100, 9))),
      sf::st_polygon(sq(200, 10))
    ),
    crs = 32617
  )

  res <- PrioritizeSample(x, n_breaks = 3, verbose = FALSE)$Geometry
  expect_equal(res$Level, c(1, 3, 1, 2, 3))
  expect_equal(unname(lengths(split(res$Level, res$SampleOrder))), c(2, 3))
})

test_that("PrioritizeSample labels each unit with its ID and visit position", {
  sq <- function(x0) {
    sf::st_polygon(list(rbind(c(x0,0), c(x0,10), c(x0+10,10), c(x0+10,0), c(x0,0))))
  }
  # IDs which are not row numbers, as when some units have been filtered out
  x <- sf::st_sf(
    ID = c(4, 7, 9),
    geometry = sf::st_sfc(lapply(c(0, 20, 60), sq), crs = 32617)
  )

  # visit row 2, then 3, then 1: not its own inverse, so ranks differ from it
  testthat::local_mocked_bindings(
    order_by_distance_variance = function(...) c(2L, 3L, 1L)
  )
  res <- sf::st_drop_geometry(PrioritizeSample(x, verbose = FALSE)$Geometry)
  labels <- unique(res[c("ID", "SampleOrder")])
  expect_equal(labels$ID, c(4, 7, 9))
  expect_equal(labels$SampleOrder, c(3, 1, 2))

  x$ID <- NULL
  res <- PrioritizeSample(x, verbose = FALSE)$Geometry
  expect_equal(unique(res$ID), 1:3)
})
