#' Project current environmental clusters onto a future climate scenario
#'
#' Main entry point for the future-projection workflow.  The steps are:
#'
#' 1. Rescale future predictors with current betas (`rescaleFuture`).
#' 2. Run `dismo::mess` to identify novel climate cells.
#' 3. Predict known-climate cells with the existing KNN classifier.
#' 4. If novel cells exist and `cluster_novel = TRUE`, cluster them
#'    independently with `NbClust` (`cluster_novel_areas`).
#' 5. Sample points from every cluster (existing + novel), force them onto a
#'    single tree, and extract nearest-existing-cluster relationships via
#'    silhouette (`analyze_cluster_relationships`).
#' 6. Polygonise and calculate area / centroid changes.
#'
#' @param eSDM_object output from `elasticSDM()`.
#' @param current_clusters Output list from `EnvironmentalBasedSample()`.
#' @param future_predictors SpatRaster of future climate.
#' Layer names must match those retained in `current_model`.
#' @param current_predictors SpatRaster of current climate (used for MESS reference and for `rescaleFuture` standardisation).
#' @param thresholds current era thresholds from `postProcessSDM`
#' @param planar_proj EPSG code or proj4 string for a planar projection in metres (same as used in the current analysis).
#' @param coord_wt Numeric, default `0.001`. Coordinate weighting passed to `add_weighted_coordinates`.
#' @param mess_threshold MESS values below this are treated as novel climate. Default `0`.
#' @param cluster_novel Boolean, default `TRUE`. If `TRUE` and novel cells exist, cluster them independently with NbClust.
#'  If `FALSE` novel cells are left as `NA`.
#'   At least two novel clusters are returned whenever 10 or more novel cells
#'   can be sampled, even if their climate is uniform; with fewer, all novel
#'   cells form a single cluster.
#' @param n_novel_pts Numeric, default 500. Number of points to sample from novel areas for clustering.
#' @param n_sample_per_cluster Number of points to sample from each cluster
#'   (existing *and* novel) for the relationship tree.  Default `50`.
#' @param nbclust_args Named list of arguments forwarded to `NbClust::NbClust`.
#' Sensible defaults are set internally (`min.nc = 2`, `max.nc = 20`, `method = "ward.D2"`, `index = "all"`).
#' @param thresh_metric Character. Default 'sensitivity', dismo::threshold to use for cutting the future sdm into a binary surface.
#'
#' @returns A named list:
#'   \item{clusters_sf}{`sf` polygons with column `ID`.}
#'   \item{suitable_habitat}{Raster of masked suitable habitat under future conditions}
#'   \item{novel_mask}{`SpatRaster` — logical, `TRUE` where MESS < threshold.}
#'   \item{mess}{`SpatRaster` — raw MESS scores (minimum across all variables).}
#'   \item{changes}{`data.frame` — per-cluster area and centroid-shift metrics.}
#'   \item{novel_similarity}{`data.frame` — nearest existing cluster and mean
#'     silhouette width for each novel cluster.  Zero-row data frame if none.}
#'
#' @export
projectClusters <- function(
  eSDM_object,
  current_clusters,
  future_predictors,
  current_predictors,
  planar_proj,
  coord_wt = 0.001,
  mess_threshold = 0,
  cluster_novel = TRUE,
  n_novel_pts = 500,
  n_sample_per_cluster = 50,
  nbclust_args = list(),
  thresh_metric = 'sensitivity',
  thresholds
) {
  ## subset some items from eSDMmodel
  test_points = eSDM_object$TestData
  train_points = eSDM_object$TrainData
  predict_matrix = eSDM_object$PredictMatrix
  current_model = eSDM_object$Model

  # ---- 0. Extract model variables ----
  coef_mat <- as.matrix(stats::coef(current_model))
  vars <- rownames(coef_mat) #[coef_mat[, 1] != 0]
  vars <- vars[vars != "(Intercept)"]

  # ---- 1. SDM prediction on ORIGINAL future climate ----
  predfun <- function(model, data, ...) {
    stats::predict(model, newx = as.matrix(data), type = 'response')
  }

  future_sdm <- terra::predict(
    future_predictors[[vars]],
    model = current_model,
    fun = predfun,
    na.rm = TRUE
  )

  # Threshold to binary habitat suitability
  cut <- thresholds[[thresh_metric]]
  suitable_habitat <- future_sdm >= cut

  # ---- 2. MESS — identify novel climate (species-relevant vars only) ----
  ref_matrix <- terra::as.data.frame(
    current_predictors[[vars]],
    na.rm = TRUE
  )

  mess_result <- terra::rast(
    dismo::mess(
      x = raster::stack(future_predictors[[vars]]),
      v = ref_matrix,
      full = FALSE
    )
  )
  mess_overall <- mess_result[[terra::nlyr(mess_result)]]
  novel_climate <- mess_overall < mess_threshold

  # ---- 3. similar habitat to existing, but forecast ----
  suitable_known <- terra::ifel(suitable_habitat & !novel_climate, 1, NA)

  # Suitable habitat that is in NOVEL climate
  suitable_novel <- terra::ifel(suitable_habitat & novel_climate, 1, NA)

  # Binary versions for output
  suitable_habitat_binary <- terra::ifel(suitable_habitat, 1, NA)
  novel_mask_binary <- terra::ifel(novel_climate, 1, NA)

  # ---- 4. Rescale future for clustering (KNN needs rescaled data) ----
  # nocov start
  future_rescaled <- rescaleFuture(
    model = current_model,
    future_predictors = future_predictors,
    current_predictors = current_predictors,
    training_data = train_points,
    pred_mat = predict_matrix
  )

  # Add weighted coordinates
  future_rescaled <- add_weighted_coordinates(future_rescaled, coord_wt)
  # nocov end

  # ---- 5. Project t0 clusters into suitable+known areas ----
  known_clusters <- terra::predict(
    future_rescaled,
    model = current_clusters$fit.knn,
    na.rm = TRUE
  )

  # Restrict to suitable+known zone only
  known_clusters <- terra::mask(known_clusters, suitable_known)

  # Restrict to suitable+known zone only
  areas_needing_clustering <- terra::ifel(
    !is.na(suitable_novel) & is.na(known_clusters),
    1,
    NA
  )
  n_novel_cells <- terra::global(suitable_novel, "sum", na.rm = TRUE)[[1]]

  # ---- 6. Cluster suitable+novel areas independently ----
  suitable_habitat_binary <- terra::ifel(suitable_habitat, 1, NA)

  if (cluster_novel && !is.na(n_novel_cells) && n_novel_cells > 0) {
    # nocov start
    novel_result <- cluster_novel_areas(
      future_rescaled = future_rescaled,
      novel_mask = suitable_novel, # Only suitable novel areas
      n_novel_pts = n_novel_pts,
      next_cluster_id = max(current_clusters$Geometry$ID) + 1,
      nbclust_args = nbclust_args
    )
    # nocov end


    novel_clusters <- novel_result$clusters_raster
    # ---- Merge: combine known + novel ----

    # Overlay novel clusters (they should be in different areas due to masks)
    # Use terra::cover to fill NAs in known_clusters with novel values
    # novel_clusters already carries offset IDs (see next_cluster_id above).
    known_numeric <- cluster_labels_to_int(known_clusters)
    novel_numeric <- cluster_labels_to_int(novel_clusters)
    final_clusters <- terra::cover(known_numeric, novel_numeric)

    # ---- 7. Relationship analysis ----
    # nocov start
    novel_similarity <- analyze_cluster_relationships(
      clusters_raster = final_clusters,
      future_rescaled = future_rescaled,
      existing_ids = unique(current_clusters$Geometry$ID),
      novel_ids = as.numeric(unlist(terra::unique(novel_numeric))),
      n_sample_per_cluster = n_sample_per_cluster
    )
    # nocov end

  } else {
    final_clusters <- known_clusters
    novel_similarity <- data.frame(
      novel_cluster_id = integer(),
      nearest_existing_id = integer(),
      avg_silhouette_width = numeric()
    )
  }

  # ---- 8. Smooth noise ----
  template <- terra::rast(final_clusters)
  final_clusters <- terra::mask(final_clusters, suitable_habitat_binary)
  agg <- terra::aggregate(
    final_clusters,
    fact = 2,
    fun = terra::modal,
    na.rm = TRUE
  )

  final_clean <- terra::resample(agg, template, method = "near")

  # ---- 9. Polygonize ----
  clusters_sf <- terra::as.polygons(final_clean) |>
    sf::st_as_sf() |>
    sf::st_make_valid()
  names(clusters_sf)[1] <- "ID"

  # ---- 10. Change metrics ----
  # nocov start
  changes <- calculate_changes(
    current_sf = current_clusters$Geometry,
    future_sf = clusters_sf,
    planar_proj = planar_proj
  )
  # nocov end

  # ---- 11. Return ----
  list(
    clusters_raster = final_clean,
    clusters_sf = clusters_sf,
    suitable_habitat = suitable_habitat_binary,
    novel_mask = novel_mask_binary,
    mess = mess_overall,
    changes = changes,
    novel_similarity = novel_similarity
  )
}
# ------------------------------------------------------------------------------

#' Rescale future climate predictors using current model coefficients
#'
#' Standardises future predictors using the mean and SD from *current* climate,
#' then applies the glmnet beta weights.  This is the same weighting applied
#' upstream in `RescaleRasters` — here we just do it against a different
#' raster stack.
#'
#' @param model glmnet model object from `elasticSDM_noPCNM()$Model`.
#' @param future_predictors SpatRaster of future climate variables.  Names must
#'   match those retained in `model`.
#' @param current_predictors SpatRaster of current climate (provides the
#'   standardisation parameters).
#' @param training_data the same data that went into the glmnet model, this is used
#' for calculating variance which is required for the scaling process. From `elasticSDM`
#' @param pred_mat the Prediction matrix from `elasticSDM`
#'
#' @returns SpatRaster with rescaled future predictors (one layer per
#'   non-zero coefficient).
#' @export
rescaleFuture <- function(
  model,
  future_predictors,
  current_predictors,
  training_data,
  pred_mat
) {
  # Custom SD function (matches RescaleRasters)
  sdN <- function(x) {
    sqrt((1 / length(x)) * sum((x - mean(x))^2))
  }

  # ---- 1. Extract coefficients (same as RescaleRasters) ----
  coef_mat <- as.matrix(stats::coef(model))
  coef_vec <- coef_mat[, 1]
  coef_names <- rownames(coef_mat)
  coef_tab <- data.frame(
    Variable = coef_names,
    Coefficient = coef_vec,
    row.names = NULL
  )

  # Drop intercept
  coef_tab <- coef_tab[coef_tab$Variable != "(Intercept)", , drop = FALSE]

  # ---- 2. Response variance (from current/training) ----
  yvar <- sdN(as.numeric(training_data$occurrence) - 1)

  # ---- 3. Predictor SDs from CURRENT pred_mat ----
  stopifnot(all(coef_tab$Variable %in% colnames(pred_mat)))

  x_sd <- vapply(
    coef_tab$Variable,
    function(v) sdN(pred_mat[, v]),
    numeric(1)
  )

  # ---- 4. Compute beta coefficients ----
  coef_tab$BetaCoefficient <- (coef_tab$Coefficient / yvar) * x_sd

  # ---- 5. Rescale FUTURE predictors using CURRENT parameters ----
  future_sub <- terra::subset(future_predictors, coef_tab$Variable)
  layer_names <- names(future_sub)

  out_layers <- lapply(layer_names, function(lyr_name) {
    # Use CURRENT pred_mat statistics (not future!)
    vals <- pred_mat[, lyr_name]

    scaled <- terra::app(
      future_sub[[lyr_name]],
      fun = function(x) {
        (x - mean(vals)) / sdN(vals)
      }
    )

    beta <- abs(
      coef_tab$BetaCoefficient[coef_tab$Variable == lyr_name]
    )

    scaled * beta
  })

  future_rescaled <- terra::rast(out_layers)
  names(future_rescaled) <- layer_names
  future_rescaled
}

# ------------------------------------------------------------------------------

#' Convert a raster of cluster labels to integer cluster IDs
#'
#' KNN predictions are categorical rasters. `terra::as.int` returns the position
#' of each category (1, 2, 3), not its label (21, 22, 23), so novel clusters
#' would take the IDs of existing ones. This converts by label instead.
#'
#' @param x SpatRaster of cluster IDs, categorical or numeric.
#'
#' @returns Numeric SpatRaster, with the same layer name as `x`.
#' @keywords internal
#' @noRd
cluster_labels_to_int <- function(x) {
  out <- terra::as.int(x)
  if (terra::is.factor(x)) {
    lv <- terra::cats(x)[[1]]
    out <- terra::classify(
      out,
      cbind(lv[[1]], as.integer(as.character(lv[[2]])))
    )
  }
  names(out) <- names(x)
  out
}

#' Randomly sample cells from a mask
#'
#' `terra::spatSample(na.rm = TRUE)` can return far fewer points than requested
#' when the mask covers little of the raster. This draws from the masked cells
#' directly, so `size` cells are returned whenever that many exist.
#'
#' @param mask SpatRaster, cells to sample from have a value of 1.
#' @param size Maximum number of cells to return.
#'
#' @returns Vector of cell numbers.
#' @keywords internal
#' @noRd
sample_mask_cells <- function(mask, size) {
  cells <- which(terra::values(mask, mat = FALSE) == 1)
  cells[sample.int(length(cells), min(size, length(cells)))]
}

#' Cluster novel climate areas independently using NbClust
#'
#' Only called when MESS identifies novel cells.  Samples from novel space,
#' lets NbClust pick the optimal number of clusters, then trains a KNN to
#' paint the novel mask.
#'
#' @param future_rescaled SpatRaster — rescaled + coordinate-weighted predictors.
#' @param novel_mask      Logical SpatRaster identifying novel cells.
#' @param n_novel_pts     Number of points to sample.
#' @param next_cluster_id First integer ID to assign (typically `max(existing) + 1`).
#' @param nbclust_args    User overrides for NbClust.
#'
#' @returns List with single element `clusters_raster` — a SpatRaster covering
#'   only the novel mask extent (NA elsewhere).
#' @keywords internal
#' @noRd
cluster_novel_areas <- function(
  future_rescaled,
  novel_mask,
  n_novel_pts,
  next_cluster_id,
  nbclust_args
) {
  message("Clustering novel climate areas...")

  # Sample from novel cells only. Oversample, as some cells may be missing
  # predictor values, then keep the first n_novel_pts complete records.
  novel_cells <- sample_mask_cells(novel_mask, n_novel_pts * 10)
  novel_pts <- terra::extract(future_rescaled, novel_cells)
  novel_pts <- novel_pts[stats::complete.cases(novel_pts), , drop = FALSE]
  novel_pts <- utils::head(novel_pts, n_novel_pts)

  clust_data <- novel_pts[, !names(novel_pts) %in% c("x", "y"), drop = FALSE]

  # Guard: too few points to meaningfully cluster
  if (nrow(clust_data) < 10) {
    warning(
      "Too few novel climate points for clustering. Assigning single novel cluster."
    )
    novel_clusters <- terra::ifel(novel_mask == 1, next_cluster_id, NA)
    return(list(clusters_raster = novel_clusters))
  }

  # remove highly collinear features for nbclust
  clust_data <- prep_for_nbclust(clust_data)

  # Each cluster needs at least (ncol + 1) points for W to be non-singular.
  # Cap max.nc so NbClust never attempts more clusters than the data can support.
  max_safe_nc <- max(2L, floor(nrow(clust_data) / (ncol(clust_data) + 1L)))
  if (max_safe_nc < 2L) {
    warning(
      "Too few novel points relative to variables for clustering. Assigning single novel cluster."
    )
    novel_clusters <- terra::ifel(novel_mask == 1, next_cluster_id, NA)
    return(list(clusters_raster = novel_clusters))
  }

  # Distance matrix & NbClust
  d <- stats::dist(clust_data, method = "euclidean")

  # nocov start
  nbclust_defaults <- list(
    data = clust_data,
    diss = d,
    distance = NULL,
    min.nc = 2,
    max.nc = min(20L, max_safe_nc),
    method = "ward.D2",
    index = "all"
  )

  nb_args <- utils::modifyList(nbclust_defaults, nbclust_args)
  nb_args$max.nc <- min(nb_args$max.nc, max_safe_nc)

  nb_result <- suppressMessages(
    do.call(NbClust::NbClust, nb_args)
  )
  # nocov end


  optimal_k <- max(nb_result$Best.partition)
  # Cut the tree
  hc <- stats::hclust(d, method = "ward.D2")
  cluster_assignments <- stats::cutree(hc, k = optimal_k) + next_cluster_id - 1

  # Train KNN on novel clusters to paint the raster
  train_data <- novel_pts[, !names(novel_pts) %in% c("x", "y"), drop = FALSE]
  train_data$ID <- factor(cluster_assignments)

  # nocov start
  novel_knn <- suppressMessages(
    caret::train(
      ID ~ .,
      data = train_data,
      method = "knn",
      trControl = caret::trainControl(method = "cv", number = 5),
      metric = "Accuracy"
    )
  )

  # Predict onto masked raster only
  novel_clusters <- terra::predict(
    terra::mask(future_rescaled, novel_mask),
    model = novel_knn,
    na.rm = TRUE
  )
  # nocov end

  list(clusters_raster = novel_clusters)
}


# ------------------------------------------------------------------------------

#' Analyze hierarchical relationships between existing and novel clusters
#'
#' Samples an equal number of points from every cluster (existing and novel),
#' builds a single hierarchical tree on that combined sample, then extracts
#' nearest-neighbour relationships via `cluster::silhouette`.
#'
#' @param clusters_raster      Combined SpatRaster (existing + novel IDs).
#' @param future_rescaled      Rescaled predictor SpatRaster (for extraction).
#' @param existing_ids         Integer vector of existing cluster IDs.
#' @param novel_ids            Integer vector of novel cluster IDs.
#' @param n_sample_per_cluster Points to draw from each cluster.
#'
#' @returns data.frame with columns `novel_cluster_id`, `nearest_existing_id`,
#'   `avg_silhouette_width`.
#' @keywords internal
#' @noRd
analyze_cluster_relationships <- function(
  clusters_raster,
  future_rescaled,
  existing_ids,
  novel_ids,
  n_sample_per_cluster
) {
  if (length(novel_ids) == 0) {
    return(data.frame(
      novel_cluster_id = integer(),
      nearest_existing_id = integer(),
      avg_silhouette_width = numeric()
    ))
  }

  message("Analyzing relationships between existing and novel clusters...")

  # ---- Convert cluster raster to categorical ----
  all_ids <- c(existing_ids, novel_ids)

  # Create a categorical version with explicit levels
  clusters_cat <- terra::as.factor(clusters_raster)

  # Stack with predictors
  stack_for_sampling <- c(future_rescaled, clusters_cat)
  names(stack_for_sampling)[terra::nlyr(stack_for_sampling)] <- "cluster_id"

  # Sample (almost) equally from each cluster
  pts <- terra::spatSample(
    clusters_raster,
    size = n_sample_per_cluster,
    method = "stratified",
    na.rm = TRUE,
    xy = TRUE
  ) |>
    as.data.frame() |>
    sf::st_as_sf(coords = c('x', 'y'), crs = terra::crs(clusters_raster))

  clust_data <- terra::extract(future_rescaled, pts, ID = FALSE)
  complete <- stats::complete.cases(clust_data)
  clust_data <- clust_data[complete, , drop = FALSE]

  # ---- Distance matrix ----
  cluster_ids <- as.integer(pts[['class']])[complete]

  if (length(cluster_ids) < 2 || length(unique(cluster_ids)) < 2) {
    warning("Insufficient data for silhouette analysis")
    return(data.frame(
      novel_cluster_id = integer(),
      nearest_existing_id = integer(),
      avg_silhouette_width = numeric()
    ))
  }

  d <- stats::dist(clust_data, method = "euclidean")

  # ---- Silhouette ----
  sil <- cluster::silhouette(cluster_ids, d)

  if (!is.matrix(sil)) {
    warning("Silhouette returned non-matrix result")
    return(data.frame(
      novel_cluster_id = integer(),
      nearest_existing_id = integer(),
      avg_silhouette_width = numeric()
    ))
  }

  # Nearest existing cluster for every point, by mean distance to its members.
  # The silhouette neighbour is not used, as it can be another novel cluster.
  sampled_existing <- intersect(existing_ids, cluster_ids)
  if (length(sampled_existing) > 0) {
    d_mat <- as.matrix(d)
    mean_dist <- vapply(
      sampled_existing,
      function(id) rowMeans(d_mat[, cluster_ids == id, drop = FALSE]),
      numeric(nrow(d_mat))
    )
    nearest_existing <- sampled_existing[max.col(-mean_dist, ties.method = "first")]
  } else {
    nearest_existing <- rep(NA_integer_, length(cluster_ids))
  }

  # Aggregate: for each novel cluster, the most common nearest existing cluster
  data.frame(
    cluster = sil[, "cluster"],
    nearest = nearest_existing,
    sil_width = sil[, "sil_width"]
  ) |>
    dplyr::filter(cluster %in% novel_ids) |>
    dplyr::group_by(novel_cluster_id = cluster) |>
    dplyr::summarise(
      nearest_existing_id = if (all(is.na(nearest))) {
        NA_integer_
      } else {
        as.integer(names(sort(table(nearest), decreasing = TRUE)[1]))
      },
      avg_silhouette_width = mean(sil_width),
      .groups = "drop"
    )
}


# ------------------------------------------------------------------------------

#' Calculate per-cluster area and centroid-shift changes
#'
#' Compares current and future cluster polygons.  Handles clusters that
#' persist, disappear, or are newly gained.
#'
#' @param current_sf  SF object of current clusters (must have `$ID`).
#' @param future_sf   SF object of future clusters (must have `$ID`).
#' @param planar_proj Planar projection for area / distance calculations.
#'
#' @returns data.frame with columns `cluster_id`, `current_area_km2`,
#'   `future_area_km2`, `area_change_pct`, `centroid_shift_km`.
#' @keywords internal
#' @noRd
calculate_changes <- function(current_sf, future_sf, planar_proj) {
  current_p <- sf::st_transform(current_sf, planar_proj)
  future_p  <- sf::st_transform(future_sf,  planar_proj)

  current_p$area <- as.numeric(sf::st_area(current_p)) / 1e6
  future_p$area  <- as.numeric(sf::st_area(future_p))  / 1e6

  sf::st_agr(current_p) <- "constant"
  sf::st_agr(future_p)  <- "constant"
  current_cents <- sf::st_point_on_surface(current_p)
  future_cents  <- sf::st_point_on_surface(future_p)

  # Reused for any empty result
  empty_changes <- data.frame(
    cluster_id        = integer(0),
    current_area_km2  = numeric(0),
    future_area_km2   = numeric(0),
    area_change_pct   = numeric(0),
    centroid_shift_km = numeric(0)
  )

  # ---------- clusters present in both ----------
  common_ids <- as.integer(intersect(current_sf$ID, future_sf$ID))

  persists <- if (length(common_ids) == 0) {
    empty_changes
  } else {
    data.frame(
      cluster_id       = common_ids,
      current_area_km2 = current_p$area[match(common_ids, as.integer(current_sf$ID))],
      future_area_km2  = future_p$area[match(common_ids,  as.integer(future_sf$ID))]
    ) |>
      dplyr::mutate(
        area_change_pct   = 100 * (future_area_km2 - current_area_km2) / current_area_km2,
        centroid_shift_km = as.numeric(sf::st_distance(
          current_cents[match(common_ids, as.integer(current_sf$ID)), ],
          future_cents[match(common_ids,  as.integer(future_sf$ID)),  ],
          by_element = TRUE
        )) / 1000
      )
  }

  # ---------- lost clusters ----------
  lost_ids <- as.integer(setdiff(current_sf$ID, future_sf$ID))

  lost <- if (length(lost_ids) == 0) {
    empty_changes
  } else {
    data.frame(
      cluster_id        = lost_ids,
      current_area_km2  = current_p$area[match(lost_ids, as.integer(current_sf$ID))],
      future_area_km2   = 0,
      area_change_pct   = -100,
      centroid_shift_km = NA_real_
    )
  }

  # ---------- gained clusters ----------
  gained_ids <- as.integer(setdiff(future_sf$ID, current_sf$ID))

  gained <- if (length(gained_ids) == 0) {
    empty_changes
  } else {
    data.frame(
      cluster_id        = gained_ids,
      current_area_km2  = 0,
      future_area_km2   = future_p$area[match(gained_ids, as.integer(future_sf$ID))],
      area_change_pct   = NA_real_,
      centroid_shift_km = NA_real_
    )
  }

  dplyr::bind_rows(persists, lost, gained) |>
    dplyr::arrange(cluster_id)
}