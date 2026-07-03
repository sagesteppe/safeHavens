#' Cluster environmental space using posterior beta draws
#'
#' @description
#' Implements option D of the Bayesian clustering workflow: draws K sets of
#' beta coefficients from the posterior, produces a weighted environmental
#' raster for each draw, samples points from each, and records how often pairs
#' of sample points are assigned to the same cluster. The resulting co-occurrence
#' probability matrix is then used to derive a consensus clustering.
#'
#' Cells that co-cluster with probability near 1 across all draws are robustly
#' similar in environmental space. Cells near boundaries that shift across draws
#' - where the model is uncertain which variables matter most - will have
#' intermediate co-occurrence probability. This boundary-instability surface is
#' returned separately as `StabilityRaster` and is directly meaningful for
#' targeting collection effort.
#'
#' @param model A `brmsfit` object from [bayesianSDM()].
#' @param predictors A `SpatRaster` stack (`$Predictors` from [bayesianSDM()]).
#' @param f_rasts The rasters output from [bayesianSDM()], used to define the
#'   spatial mask and domain. Specifically uses `$RasterPredictions`.
#' @param pred_mat Data frame or matrix (`$PredictMatrix` from [bayesianSDM()]).
#' @param training_data `sf` object (`$TrainData` from [bayesianSDM()]).
#' @param n_draws Integer. Number of posterior beta draws to cluster over.
#'   Defaults to `100`. Values between 50-200 give stable co-occurrence
#'   matrices for typical SDM datasets (< 2000 obs, < 20 vars).
#' @param n Integer. Per-draw segmentation ceiling, and the upper bound for the
#'   automatic consensus-K search. Draws are cut finely at `n`; the final number
#'   of consensus clusters is chosen data-drivenly (CH / Hartigan), not fixed.
#' @param n_pts Integer. Points to sample per draw for clustering. Defaults to
#'   `1000`. The same points are used across all draws (fixed spatial frame)
#'   so co-occurrence is directly comparable.
#' @param lyr Character. Layer name in `f_rasts` to use as the spatial domain
#'   mask. Defaults to `"Threshold"` (the [PostProcessSDM()] output
#'   name).
#' @param planar_proj Numeric EPSG or proj4 string for planar projection.
#' @param coord_wt Numeric. Coordinate weight, as in [EnvironmentalBasedSample()].
#'   Defaults to `1`.
#' @param consensus_method Character. How to derive the final clustering from
#'   the co-occurrence matrix. One of:
#'   \describe{
#'     \item{`"hierarchical"`}{Average-linkage hierarchical clustering on
#'       `(1 - co_occurrence)` as a dissimilarity. Stable and interpretable.
#'       Default.}
#'     \item{`"pam"`}{Partitioning Around Medoids on the dissimilarity matrix.
#'       More robust to outliers than hierarchical.}
#'   }
#' @param beta_draws Optional matrix of pre-drawn posterior samples (rows =
#'   draws, cols = parameters, as from [brms::as_draws_matrix()]). If `NULL`,
#'   draws are taken internally. Supply this to reuse draws across multiple
#'   calls.
#' @param seed Integer. Random seed. Defaults to `42`.
#'
#' @returns A list:
#' \describe{
#'   \item{`Geometry`}{`sf` polygon layer of consensus clusters (compatible
#'     with [EnvironmentalBasedSample()] `$Geometry` output).}
#'   \item{`CoOccurrenceMatrix`}{Numeric matrix (n_pts x n_pts). Each tupple
#'     is the proportion of draws in which points i and j were assigned to the
#'     same cluster.}
#'   \item{`StabilityRaster`}{`SpatRaster` of per-cell cluster-assignment
#'     stability, predicted via KNN regression from the sample point stability
#'     scores. Values in (0,1); low values flag environmentally ambiguous
#'     boundary regions.}
#'   \item{`ConsensusRaster`}{`SpatRaster` of final consensus (rank1) cluster
#'     IDs, geographically reordered.}
#'   \item{`Rank2Raster`}{`SpatRaster` of second-most-frequent cluster
#'     assignments across draws. Where a point was always assigned to one
#'     cluster, rank2 = rank1.}
#'   \item{`Rank3Raster`}{`SpatRaster` of third-most-frequent cluster
#'     assignments. Where fewer than 3 unique clusters were assigned, rank3 =
#'     rank1.}
#'   \item{`Top3Lookup`}{Data frame with columns: `point_id`, `x`, `y`,
#'     `rank1_cluster`, `rank1_pct`, `rank2_cluster`, `rank2_pct`,
#'     `rank3_cluster`, `rank3_pct`, `uncertainty` (= 100 - rank1_pct).
#'     Tabular summary of cluster assignment frequencies at sample points.}
#'   \item{`DrawClusterings`}{Integer matrix (n_pts x n_draws) of per-draw
#'     cluster assignments. Retained for diagnostics.}
#'   \item{`SamplePoints`}{`sf` object of the fixed sample points used.}
#'   \item{`KNN_Cluster`}{Trained KNN model for rank1 cluster assignment. Can
#'     be reused to classify new points.}
#'   \item{`KNN_Rank2`}{Trained KNN model for rank2 clusters.}
#'   \item{`KNN_Rank3`}{Trained KNN model for rank3 clusters.}
#'   \item{`KNN_Stability`}{Trained KNN regression model for stability scores.
#'     Can be reused to predict stability at new locations.}
#'   \item{`"hierarchical"`}{Average-linkage hierarchical clustering on the
#'     co-association metric `sqrt(1 - co_occurrence)`, cut at the
#'     auto-selected k. Stable and interpretable. Default.}
#'   \item{`KSelection`}{List from the consensus-k sweep: `k` (chosen, =
#'     Hartigan), `k_hart`/`k_ch`/`k_gamma` (per-index picks), and the full
#'     `ks`/`H`/`ch`/`gamma`/`wss` vectors for plotting and per-dataset audit of
#'     whether high K reflects genuine structure (all three indices climb) or
#'     WGSS over-splitting (Hartigan climbs, Gamma does not).}
#' }
#'
#' @seealso [RescaleRasters_bayes()], [EnvironmentalBasedSample()],
#'   [bayesianSDM()]
#' @export
PosteriorCluster <- function(
  model,
  predictors,
  f_rasts,
  pred_mat,
  training_data,
  n_draws = 100,
  n = 20,
  n_pts = 1000,
  lyr = "occurrence_prob_mean",
  planar_proj,
  coord_wt = 1,
  consensus_method = c("hierarchical", "pam"),
  beta_draws = NULL,
  seed = 42
) {
  set.seed(seed)
  consensus_method <- match.arg(consensus_method)

  # -- 1. Identify environmental predictor names --------------------------------
  # Drop GP coordinate columns; keep only named fixed effects
  fe_names <- rownames(brms::fixef(model))
  fe_names <- sub("^b_", "", fe_names)
  # Filter out: Intercept, old GP terms (sgp/sdgp/lscale), and GAM smooth basis terms (s*)
  fe_names <- fe_names[
    !grepl("^(Intercept|sgp|sdgp|lscale|s\\(|s[gp])", fe_names)
  ]
  env_vars <- fe_names[fe_names %in% names(predictors)]

  if (length(env_vars) == 0) {
    stop(
      "No environmental fixed effects matched raster layer names. ",
      "Check that predictor names in the model match raster layer names."
    )
  }

  # -- 2. Draw posterior beta samples --------------------------------------------
  if (is.null(beta_draws)) {
    message(sprintf("Drawing %d posterior beta samples ...", n_draws))
    beta_draws <- extract_beta_draws(model, env_vars, n_draws)
  }
  # beta_draws: n_draws x length(env_vars), named columns

  # -- 3. Posterior mean betas (fixed across draws) -----------------------------
  # `predictors` has already been processed by RescaleRasters_bayes upstream,
  # so pt_env values are on the scale: ((raw - mu) / sd) * |mean_beta|.
  # We do NOT recompute var_mu/var_sd from pred_mat here - doing so and passing
  # them to rescale_points_by_betas would triple-transform the data.
  # Instead, per-draw reweighting is applied as a beta ratio in the draw loop.
  mean_betas <- colMeans(beta_draws)

  # Drop variables with negligible standardized beta contribution.
  # Horseshoe priors shrink coefficients toward zero but rarely collapse them
  # exactly; low-weight variables add noise to KNN distances without
  # contributing signal. Threshold at 1% of total |beta| weight.
  # env_vars_all is the pre-filter set needed by downstream brms prediction
  # and MESS (which must see all original model variables).
  env_vars_all <- env_vars
  contrib    <- abs(mean_betas) / sum(abs(mean_betas))
  low_contrib <- contrib < 0.01
  if (any(low_contrib)) {
    message(sprintf(
      "Dropping %d variable(s) with < 1%% standardized beta contribution: %s",
      sum(low_contrib),
      paste(env_vars[low_contrib], collapse = ", ")
    ))
    env_vars   <- env_vars[!low_contrib]
    mean_betas <- mean_betas[!low_contrib]
    beta_draws <- beta_draws[, env_vars, drop = FALSE]
  }

  if (length(env_vars) == 0L) {
    stop(
      "All environmental variables have < 1% standardized beta contribution. ",
      "Check that the model contains meaningful fixed effects."
    )
  }

  # -- 4. Fix sample points across all draws ------------------------------------
  # Points are sampled once from the SDM prediction surface and held constant.
  # This is essential: co-occurrence is only meaningful when comparing the
  # same spatial locations across draws.
  message("Sampling fixed point set from prediction surface ...")
  mask_rast <- f_rasts[[lyr]]
  sample_pts <- terra::spatSample(
    terra::trim(mask_rast),
    size = n_pts,
    method = "random",
    as.points = TRUE,
    na.rm = TRUE
  )

  # Extract predictor values at these fixed points
  pt_env <- terra::extract(predictors[[env_vars]], sample_pts, ID = FALSE)
  complete_rows <- stats::complete.cases(pt_env)
  sample_pts <- sample_pts[complete_rows, ]
  pt_env <- pt_env[complete_rows, , drop = FALSE]
  n_pts_actual <- nrow(pt_env)

  message(sprintf(
    "  %d of %d requested points have complete predictor data.",
    n_pts_actual,
    n_pts
  ))

  # -- 5. Compute habitat cost-distance MDS coordinates -------------------------
  # Coordinates are computed once (they don't vary across beta draws).
  # Cost-distances through the habitat surface replace Euclidean coordinates:
  # adjacent cells within a patch are only slightly closer than cells separated
  # by inhospitable habitat, so the MDS axes capture inter-patch structure
  # rather than within-patch grid noise.
  message("Computing habitat cost-distance MDS coordinates ...")
  mds_result    <- compute_habitat_mds(sample_pts, mask_rast, coord_wt, predictors, env_vars)
  mds_coords    <- mds_result$mds_coords
  tps_models    <- mds_result$tps_models

  pt_env_coords              <- pt_env
  pt_env_coords$coord_x_w   <- mds_coords[, 1]
  pt_env_coords$coord_y_w   <- mds_coords[, 2]

  # -- 6. Cluster over posterior draws ------------------------------------------
  message(sprintf("Clustering over %d posterior draws ...", n_draws))
  draw_clusterings <- matrix(
    NA_integer_,
    nrow = n_pts_actual,
    ncol = n_draws
  )
  hc_list  <- vector("list", n_draws)  # saved dendrograms for adaptive k
  pt_sizes <- integer(n_draws)          # complete-case row counts per draw

  for (d in seq_len(n_draws)) {
    if (d %% 25 == 0) {
      message(sprintf("  Draw %d / %d", d, n_draws))
    }

    betas_d <- beta_draws[d, , drop = FALSE] # Keep as 1-row matrix to preserve names
    betas_d <- as.numeric(betas_d) # Convert to vector
    names(betas_d) <- colnames(beta_draws) # Restore column names as names

    # Reweight by beta ratio: pt_env is already scaled by |mean_beta| via
    # RescaleRasters_bayes. Multiply by |beta_d| / |mean_beta| to get the
    # draw-specific weighting without re-standardising.
    pt_scaled <- pt_env
    for (v in env_vars) {
      pt_scaled[[v]] <- pt_env[[v]] * (abs(betas_d[v]) / abs(mean_betas[v]))
    }

    # Append (already-weighted) coordinates - same across draws
    pt_full <- cbind(
      pt_scaled,
      pt_env_coords[, c("coord_x_w", "coord_y_w"), drop = FALSE]
    )
    pt_full <- pt_full[stats::complete.cases(pt_full), , drop = FALSE]

    # Hierarchical clustering on Euclidean distances
    dist_d        <- stats::dist(pt_full, method = "euclidean")
    hc_d          <- stats::hclust(dist_d, method = "ward.D2")
    hc_list[[d]]  <- hc_d
    pt_sizes[d]   <- nrow(pt_full)
    draw_clusterings[seq_len(nrow(pt_full)), d] <- stats::cutree(hc_d, k = n)
  }

  # -- 7. Build co-occurrence matrix --------------------------------------------
  message("Computing co-occurrence matrix ...")
  co_mat <- build_cooccurrence_matrix(draw_clusterings, n_pts_actual, n_draws)

  # -- 8. Consensus clustering ---------------------------------------------------
# -- 8. Consensus clustering --------------------------------------------------
  # Distances are sqrt(1 - co_mat): co_mat is PSD with unit diagonal, so this is
  # the metric whose squared form is exactly (1 - co_mat). That lets the CH /
  # Hartigan sweep read sums of squares straight off the co-association in closed
  # form - no ordination, no truncated embedding, no information lost projecting.
  message("Deriving consensus clustering ...")
  diss_mat <- stats::as.dist(sqrt(1 - co_mat))
  hc       <- stats::hclust(diss_mat, method = "average")

  # Data-driven, generous-but-stable K. CH (distance-based pseudo-F) anchors at
  # its max; Hartigan leans high; take the more generous of the two. Replaces the
  # old hard k = n. n is now just the ceiling on the search (and per-draw cut).
  ksel        <- select_consensus_k(hc, 1 - co_mat, k_min = 2L, k_max = n)
  k_consensus <- ksel$k
  message(sprintf(
    "  Consensus k = %d  [Hartigan = %d (primary), CH = %d, Gamma = %d].",
    k_consensus, ksel$k_hart, ksel$k_ch, ksel$k_gamma
  ))

  consensus_labels <- switch(
    consensus_method,
    hierarchical = stats::cutree(hc, k = k_consensus),
    pam          = cluster::pam(diss_mat, k = k_consensus, diss = TRUE)$clustering
  )

  # -- 8b. Re-cut per-draw partitions at the consensus k ------------------------
  # co_mat was accumulated from the fine (k = n) per-draw cuts - finer base
  # partitions give cleaner pairwise evidence, which is the whole point of
  # evidence accumulation. But the downstream rank2/rank3 + label_lookup path
  # assumes per-draw labels share the consensus label cardinality, so re-cut the
  # saved dendrograms to k_consensus before the top-3 tally. This is the only
  # reason hc_list is held past the co-occurrence step.
  for (d in seq_len(n_draws)) {
    draw_clusterings[seq_len(pt_sizes[d]), d] <-
      stats::cutree(hc_list[[d]], k = k_consensus)
  }
  rm(hc_list)
  # -- 9. Stability surface ------------------------------------------------------
  # For each point, stability = mean co-occurrence with all other points
  # sharing its consensus cluster label (its "within-cluster cohesion")
  stability_scores <- compute_stability_scores(co_mat, consensus_labels)

  # -- 9b. Top-3 cluster rankings -----------------------------------------------
  message("Computing top-3 cluster assignments per point ...")
  top3_results <- compute_top3_clusters(draw_clusterings, n_pts_actual, n_draws)

  # -- 10. Project clusters back to raster --------------------------------------
  message("Projecting consensus clusters to raster ...")

  # Compute posterior mean betas
  mean_betas <- colMeans(beta_draws)

  rast_list <- project_consensus_to_raster(
    sample_pts       = sample_pts,
    consensus_labels = consensus_labels,
    stability_scores = stability_scores,
    top3_labels      = top3_results$labels_matrix,
    predictors       = predictors,
    env_vars         = env_vars,
    mean_betas       = mean_betas,
    mds_coords       = mds_coords,
    tps_models       = tps_models,
    mask_rast        = mask_rast,
    planar_proj      = planar_proj
  )

  # -- 11. Geographic reordering -------------------------------------------------
  reordered <- reorder_clusters_geographically(rast_list$cluster_raster)
  final_raster <- terra::project(reordered$raster, terra::crs(f_rasts),  method = "near")
  cluster_vects <- sf::st_transform(reordered$vectors, terra::crs(f_rasts))

  # --- 11b. Extract raw->geographic label mapping and retrain KNNs ---------------
  # The KNNs in rast_list were trained on raw cutree labels (1:n). After
  # geographic reordering the raster uses different IDs. We extract the mapping
  # by sampling the pre- and post-reorder rasters at the fixed sample points,
  # then retrain all KNNs on the remapped labels so future predictions return
  # geographically-ordered IDs consistent with Geometry$ID.
  label_lookup <- .build_label_lookup(
    raw_raster = rast_list$cluster_raster,
    geo_raster = reordered$raster
  )

  # Remap consensus_labels and top3 matrices to geographic IDs
  consensus_labels_geo <- unname(label_lookup[as.character(consensus_labels)])
  top3_geo <- apply(
    top3_results$labels_matrix, 2,
    function(col) unname(label_lookup[as.character(col)])
  )

  # Retrain KNNs on remapped labels using the same feature matrix
  rast_list_geo <- .retrain_knns_with_geo_labels(
    rast_list        = rast_list,
    sample_pts       = sample_pts,
    consensus_labels = consensus_labels_geo,
    top3_labels      = top3_geo,
    stability_scores = stability_scores,
    predictors       = predictors,
    env_vars         = env_vars,
    mds_coords       = mds_coords
  )

  # Project stability raster back to original CRS
  stability_final <- terra::project(
    rast_list_geo$stability_raster,
    terra::crs(f_rasts)
  )

  # Project top-3 rasters
  rank2_final <- terra::project(rast_list_geo$rank2_raster, terra::crs(f_rasts), method = "near")
  rank3_final <- terra::project(rast_list_geo$rank3_raster, terra::crs(f_rasts), method = "near")

  # Build tabular lookup with geographically-ordered cluster IDs
  sample_pts_sf <- sf::st_as_sf(sample_pts)
  coords_df <- as.data.frame(sf::st_coordinates(sample_pts_sf))

  top3_lookup <- data.frame(
    point_id = seq_len(nrow(top3_geo)),
    x = coords_df$X,
    y = coords_df$Y,
    rank1_cluster = top3_geo[, 1],
    rank1_pct = round(top3_results$pct_matrix[, 1], 1),
    rank2_cluster = top3_geo[, 2],
    rank2_pct = round(top3_results$pct_matrix[, 2], 1),
    rank3_cluster = top3_geo[, 3],
    rank3_pct = round(top3_results$pct_matrix[, 3], 1),
    uncertainty = round(100 - top3_results$pct_matrix[, 1], 1)
  )

  final_raster <- terra::as.factor(final_raster)
  rank2_final  <- terra::as.factor(rank2_final)
  rank3_final  <- terra::as.factor(rank3_final)
  
  main_r <- c(final_raster, stability_final)
  names(main_r) <- c('consensus', 'stability')

  ranked_r <- c(rank2_final, rank3_final)
  names(ranked_r) <- c('rank2_final', 'rank3_final')

  list(
    Geometry = cluster_vects,

    # Summary_rasters
    SummaryRaster = main_r,

    # Addtl_rank_rasters
    RankRaster = ranked_r,

    ## Cluster_data
    ClusterData = list(
      Top3Lookup = top3_lookup,
      DrawClusterings = draw_clusterings,
      KSelection = ksel
    ),

    SamplePoints = sample_pts_sf,

    # KNN_pixel_assign_models - all trained on geographically-ordered labels
    KNNModels = list(
      KNN_Cluster   = rast_list_geo$knn_cluster,
      KNN_Rank2     = rast_list_geo$knn_rank2,
      KNN_Rank3     = rast_list_geo$knn_rank3,
      KNN_Stability = rast_list_geo$knn_stability
    ),

    # Scaling moments, posterior mean betas, and the full beta draw matrix used
    # to build the current-era feature space. Exposed here so that
    # projectClustersBayes() can:
    #   (a) rescale future predictors on exactly the same scale, and
    #   (b) replay draws on the future surface to compute forward-looking
    #       stability without re-sampling from the posterior.
    ScalingParams = list(
      env_vars_all = env_vars_all, # character: all model env vars (pre-horseshoe filter)
      mean_betas   = mean_betas,   # named numeric: posterior mean |beta| per var (filtered)
      beta_draws   = beta_draws,   # matrix n_draws x n_vars: raw posterior draws (filtered)
      coord_wt     = coord_wt,     # numeric: coordinate weight used in clustering
      tps_models   = tps_models    # list(axis1, axis2): Tps models for projecting MDS coords to raster
    ),

    # raw cutree ID -> geographic ID lookup (from reassign_cluster_ids).
    # Exposed for inspection/debugging - KNNModels are already trained on
    # geo-ordered labels so this does not need to be applied downstream.
    LabelLookup = label_lookup
  )
}


# ==============================================================================
#  Internal helpers
# ==============================================================================

#' Train a regression KNN for predicting continuous stability scores
#'
#' Uses caret to train a k-nearest-neighbors regression model for stability.
#' Differs from trainKNN (which does classification) by using continuous y.
#'
#' @param X Data frame of predictor features (rescaled env + coords)
#' @param y Numeric vector of stability scores
#' @return Trained caret model object
#' @keywords internal
#' @noRd
train_regression_knn <- function(X, y) {
  # caret::train uses createDataPartition(y) internally for CV splits.
  # createDataPartition calls cut() on numeric y, which fails when y is
  # constant (zero variance). Add negligible noise so CV can stratify.
  if (length(unique(y)) == 1L)
    y <- y + stats::rnorm(length(y), sd = 1e-8)

  data_for_knn <- X
  data_for_knn$y <- y

  caret::train(
    y ~ .,
    data = data_for_knn,
    method = "knn",
    tuneGrid = data.frame(k = c(3, 5, 7, 9)),
    trControl = caret::trainControl(method = "cv", number = 5)
  )
}


#' Extract top-3 most frequent cluster assignments per point across draws
#'
#' For each sample point, tallies which cluster it was assigned to across all
#' posterior draws, then extracts the 3 most frequent assignments and their
#' percentages.
#'
#' @param draw_clusterings integer matrix n_pts x n_draws
#' @param n_pts integer
#' @param n_draws integer
#' @return List with `labels_matrix` (n_pts x 3, cluster IDs) and
#'   `pct_matrix` (n_pts x 3, percentages)
#' @keywords internal
#' @noRd
compute_top3_clusters <- function(draw_clusterings, n_pts, n_draws) {
  labels_matrix <- matrix(NA_integer_, nrow = n_pts, ncol = 3)
  pct_matrix <- matrix(NA_real_, nrow = n_pts, ncol = 3)

  for (i in seq_len(n_pts)) {
    # Tally cluster assignments for point i across all draws
    assignments <- draw_clusterings[i, ]
    assignments <- assignments[!is.na(assignments)]

    if (length(assignments) == 0) {
      next
    }

    freq_table <- table(assignments)
    freq_table <- sort(freq_table, decreasing = TRUE)

    # Extract top 3 (or fewer if < 3 unique clusters were ever assigned)
    top_n <- min(3, length(freq_table))
    top_clusters <- as.integer(names(freq_table)[seq_len(top_n)])
    top_counts <- as.numeric(freq_table[seq_len(top_n)])
    top_pcts <- (top_counts / length(assignments)) * 100

    # Fill in the matrices
    labels_matrix[i, seq_len(top_n)] <- top_clusters
    pct_matrix[i, seq_len(top_n)] <- top_pcts

    # If fewer than 3 unique clusters, replicate rank1 into empty slots
    if (top_n < 3) {
      for (j in (top_n + 1):3) {
        labels_matrix[i, j] <- top_clusters[1]
        pct_matrix[i, j] <- top_pcts[1]
      }
    }
  }

  list(
    labels_matrix = labels_matrix,
    pct_matrix = pct_matrix
  )
}


#'
#' @param model brmsfit
#' @param env_vars character vector of predictor names (no b_ prefix)
#' @param n_draws integer
#' @return matrix n_draws x length(env_vars), colnames = env_vars
#' @keywords internal
#' @noRd
extract_beta_draws <- function(model, env_vars, n_draws) {
  all_draws <- brms::as_draws_matrix(model)

  # brms stores fixed effects as "b_varname"
  b_cols <- paste0("b_", env_vars)
  found <- b_cols[b_cols %in% colnames(all_draws)]

  if (length(found) == 0) {
    stop("No posterior draw columns matched environmental variable names.")
  }

  missing <- setdiff(b_cols, found)
  if (length(missing) > 0) {
    warning(sprintf(
      "These beta columns not found in draws: %s",
      paste(sub("^b_", "", missing), collapse = ", ")
    ))
  }

  n_total <- nrow(all_draws)
  idx <- sample.int(n_total, size = min(n_draws, n_total), replace = FALSE)
  out <- all_draws[idx, found, drop = FALSE]
  colnames(out) <- sub("^b_", "", colnames(out))
  as.matrix(out)
}


#' Rescale a point matrix by a specific draw's beta coefficients
#'
#' @param pt_env data frame of raw predictor values at sample points
#' @param env_vars character vector of variable names
#' @param var_mu named numeric vector of training means
#' @param var_sd named numeric vector of training SDs
#' @param betas named numeric vector of beta coefficients for this draw
#' @return data frame of scaled, beta-weighted values
#' @keywords internal
#' @noRd
rescale_points_by_betas <- function(pt_env, env_vars, var_mu, var_sd, betas) {
  out <- as.data.frame(matrix(
    NA_real_,
    nrow = nrow(pt_env),
    ncol = length(env_vars)
  ))
  colnames(out) <- env_vars

  for (v in env_vars) {
    out[[v]] <- ((pt_env[[v]] - var_mu[v]) / var_sd[v]) * abs(betas[v])
  }
  out
}


#' Add coordinate columns weighted to match the env layer range
#'
#' Mirrors the logic in [add_weighted_coordinates()] but operates on a
#' data frame of point values rather than a raster stack.
#'
#' @param sample_pts SpatVector of sample points
#' @param pt_env data frame of predictor values (no coordinate cols yet)
#' @param coord_wt numeric weight
#' @param env_vars character vector of variable names
#' @return data frame with additional columns coord_x_w and coord_y_w
#' @keywords internal
#' @noRd
add_coord_weights_to_points <- function(
  sample_pts,
  pt_env,
  coord_wt,
  env_vars
) {
  coords <- terra::crds(sample_pts)
  sdN <- function(x) sqrt(mean((x - mean(x, na.rm = TRUE))^2, na.rm = TRUE))

  env_ranges <- apply(pt_env[, env_vars, drop = FALSE], 2, function(x) {
    x <- x[is.finite(x)]          # strip NA/NaN/Inf before range()
    if (length(x) < 2L) return(0) # nothing left to compute a range from
    diff(range(x))
  })
  target_range <- if (length(env_ranges) == 0L || all(env_ranges == 0)) {
    1
  } else {
    max(env_ranges) * coord_wt
  }

  scale_to_range <- function(v, tgt) {
    rng <- diff(range(v, na.rm = TRUE))
    if (!is.finite(rng) || rng == 0) return(rep(0, length(v)))
    (v - mean(v, na.rm = TRUE)) / rng * tgt
  }

  pt_env$coord_x_w <- scale_to_range(coords[, 1], target_range)
  pt_env$coord_y_w <- scale_to_range(coords[, 2], target_range)
  pt_env
}

#' Select consensus cluster count: Hartigan (primary) with CH and Gamma alongside
#'
#' Hartigan is the returned primary - it carries its own stopping rule (add
#' clusters while H(k) > threshold), which is what you want when high K is
#' welcome but unbounded argmax is not. CH (distance-based pseudo-F, read at a
#' knee within `ch_tol` of its peak) and Gamma (Baker-Hubert rank concordance)
#' are reported alongside as a genuine cross-family consensus: WGSS-curvature,
#' WGSS-separation, and rank-based, respectively. Agreement is meaningful
#' because they *could* disagree; divergence is diagnostic, not noise.
#'
#' All three are computed from `sq_dist = 1 - co_mat` with no embedding. CH and
#' Hartigan use the pairwise-distance identity for sums of squares; Gamma uses a
#' distance-value bucketing that exploits the discreteness of co-association
#' (values are multiples of 1/n_draws), so per-k cost is O(P) counting rather
#' than O(P log P) sorting. P = N(N-1)/2 grows quadratically in N - at a few
#' thousand points the one-time pair vectors (ii/jj/dvec/bk) dominate memory;
#' budget ~160 MB at N = 4000, ~360 MB at N = 6000.
#'
#' @param hc An `hclust` object built on the co-association distances.
#' @param sq_dist Numeric matrix `1 - co_mat` (full N x N, squared distances).
#' @param k_min,k_max Integer search bounds.
#' @param hartigan_threshold Numeric. Hartigan stop rule. Default `10`.
#' @param ch_tol Numeric. CH knee tolerance: smallest k whose CH is within this
#'   fraction of the peak. Default `0.05`.
#' @return List: `k` (= Hartigan, primary), `k_hart`, `k_ch`, `k_gamma`, and
#'   `ks`/`wss`/`ch`/`gamma`/`H` for diagnostics and curve inspection.
#' @keywords internal
#' @noRd
select_consensus_k <- function(hc, sq_dist, k_min = 2L, k_max = 20L,
                               hartigan_threshold = 10, ch_tol = 0.05) {
  N     <- nrow(sq_dist)
  k_max <- min(k_max, N - 1L)
  ks    <- seq.int(k_min, k_max)

  # -- one-time precompute for the Gamma sweep ---------------------------------
  # Upper-triangle pair indices (column-major, matching sq_dist[upper.tri])
  # built arithmetically; cbind() matrix-indexing pulls the P pairwise distances
  # in O(P) without ever materialising an N x N logical mask.
  ii   <- sequence(seq_len(N - 1L))             # 1, 1,2, 1,2,3, ...
  jj   <- rep.int(2:N, times = seq_len(N - 1L))
  dvec <- sq_dist[cbind(ii, jj)]

  # Bucket pairs by distance value once. co_mat is discrete (k/n_draws), so G is
  # small (<= n_draws + 1) however large N is - this is the whole trick.
  v          <- sort(unique(dvec))
  G          <- length(v)
  bk         <- match(dvec, v)                  # bucket index per pair, 1:G
  tot_bucket <- tabulate(bk, nbins = G)         # total pairs per bucket

  gamma_at <- function(lab) {
    within   <- lab[ii] == lab[jj]
    w_cnt    <- tabulate(bk[within], nbins = G)
    b_cnt    <- as.numeric(tot_bucket - w_cnt)
    w_before <- c(0, cumsum(w_cnt)[-G])         # within-pairs strictly closer
    total_w  <- sum(w_cnt)
    s_plus   <- sum(b_cnt * w_before)                         # within < between
    s_minus  <- sum(b_cnt * (total_w - w_before - w_cnt))     # within > between
    denom    <- s_plus + s_minus
    if (denom == 0) NA_real_ else (s_plus - s_minus) / denom
  }

  # -- single sweep over k: WSS (for CH + Hartigan) and Gamma together ----------
  tss   <- sum(dvec) / N                        # total SS via pairwise identity
  wss   <- numeric(length(ks))
  gamma <- numeric(length(ks))
  for (i in seq_along(ks)) {
    lab    <- stats::cutree(hc, k = ks[i])      # cut once, reused by both
    wss[i] <- sum(vapply(split(seq_len(N), lab), function(idx) {
      if (length(idx) < 2L) return(0)
      sub <- sq_dist[idx, idx, drop = FALSE]
      sum(sub[upper.tri(sub)]) / length(idx)    # WSS_c = (1/n_c) Sum_{i<j} d^2
    }, numeric(1)))
    gamma[i] <- gamma_at(lab)
  }
  wss <- pmax(wss, .Machine$double.eps)

  # -- Hartigan (PRIMARY): smallest k clearing the H(k) <= threshold stop -------
  m      <- length(ks)
  H      <- (wss[-m] / wss[-1] - 1) * (N - ks[-m] - 1)
  cross  <- which(H <= hartigan_threshold)[1]
  k_hart <- if (is.na(cross)) k_max else ks[-m][cross]

  # -- CH (corroborating): knee within ch_tol of the peak, not bare argmax ------
  ch   <- ((tss - wss) / (ks - 1)) / (wss / (N - ks))
  k_ch <- ks[which(ch >= max(ch) * (1 - ch_tol))[1]]

  # -- Gamma (corroborating, rank-based): maximum value -------------------------
  k_gamma <- ks[which.max(gamma)]

  list(k = k_hart, k_hart = k_hart, k_ch = k_ch, k_gamma = k_gamma,
       ks = ks, wss = wss, ch = ch, gamma = gamma, H = H)
}

#' Build symmetric co-occurrence probability matrix from draw clusterings
#'
#' For large n_pts this inner loop is the computational hotspot. The
#' implementation uses vectorised outer-equality checks per draw, which is
#' fast enough for n_pts ≤ 1000 and n_draws ≤ 200.
#'
#' @param draw_clusterings integer matrix n_pts x n_draws
#' @param n_pts integer
#' @param n_draws integer
#' @return numeric matrix n_pts x n_pts, values in [0, 1]
#' @keywords internal
#' @noRd
build_cooccurrence_matrix <- function(draw_clusterings, n_pts, n_draws) {
  co_mat <- matrix(0.0, nrow = n_pts, ncol = n_pts)

  for (d in seq_len(n_draws)) {
    labels <- draw_clusterings[, d]
    # outer() produces an n_pts x n_pts logical matrix of same-cluster pairs
    same_clust <- outer(labels, labels, FUN = "==")
    same_clust[is.na(same_clust)] <- FALSE
    co_mat <- co_mat + same_clust
  }

  co_mat / n_draws
}


#' Compute per-point cluster stability scores
#'
#' Stability of point i = mean co-occurrence of i with all other points
#' sharing its consensus label. Points near cluster boundaries that were
#' frequently re-assigned in other draws will score low.
#'
#' @param co_mat numeric n_pts x n_pts co-occurrence matrix
#' @param consensus_labels integer vector length n_pts
#' @return numeric vector length n_pts, values in [0, 1]
#' @keywords internal
#' @noRd
compute_stability_scores <- function(co_mat, consensus_labels) {
  n_pts <- nrow(co_mat)
  stability <- numeric(n_pts)

  for (i in seq_len(n_pts)) {
    cluster_i <- consensus_labels[i]
    same_cluster <- which(consensus_labels == cluster_i)
    same_cluster <- setdiff(same_cluster, i) # exclude self

    if (length(same_cluster) == 0) {
      stability[i] <- 1.0 # singleton: assign maximum stability
    } else {
      stability[i] <- mean(co_mat[i, same_cluster], na.rm = TRUE)
    }
  }
  stability
}


#' Interpolate point stability scores to a raster surface
#'
#' Uses inverse-distance-weighted interpolation (terra::interpIDW) to
#' produce a continuous stability surface from the discrete sample points.
#'
#' @param sample_pts SpatVector of sample points
#' @param stability_scores numeric vector, length = nrow(sample_pts)
#' @param mask_rast SpatRaster defining extent and resolution
#' @return SpatRaster named "cluster_stability", values in [0, 1]
#' @keywords internal
#' @noRd
interpolate_stability_to_raster <- function(
  sample_pts,
  stability_scores,
  mask_rast
) {
  pts_df <- as.data.frame(terra::crds(sample_pts))
  pts_df$stability <- stability_scores

  stability_vect <- terra::vect(
    pts_df,
    geom = c("x", "y"),
    crs = terra::crs(mask_rast)
  )

  stab_rast <- terra::interpIDW(
    mask_rast,
    stability_vect,
    field = "stability",
    radius = terra::xres(mask_rast) * 10,
    power = 2
  )
  stab_rast <- terra::mask(stab_rast, mask_rast)
  names(stab_rast) <- "cluster_stability"
  stab_rast
}


#' Paint a class raster from smoothed KNN probability surfaces
#'
#' Predicts per-class probabilities, applies a small focal mean to each class
#' layer (spatial coherence on *confidence*, not on labels), then takes the
#' per-cell argmax. Confident small patches survive; diffuse low-confidence
#' flecks near feature-space boundaries get overruled by their neighbours.
#'
#' @param model trained KNN (the `$fit.knn` object)
#' @param pred_rescale SpatRaster feature stack (already masked)
#' @param mask_rast SpatRaster domain mask
#' @param w integer focal window side length (cells). Default 3.
#' @return SpatRaster of class IDs (factor levels of `model`)
#' @keywords internal
#' @noRd
paint_smoothed_class <- function(model, pred_rescale, mask_rast, w = 3) {
  lv   <- model$levels                 # ordered class levels (post-droplevels)
  n_lv <- length(lv)

  # Force all prob columns back as layers (terra's index default can return 1).
  prob <- terra::predict(
    pred_rescale, model = model, type = "prob",
    index = seq_len(n_lv), na.rm = TRUE
  )

  win    <- matrix(1, w, w)
  prob_s <- terra::rast(lapply(seq_len(terra::nlyr(prob)), function(i) {
    terra::focal(prob[[i]], w = win, fun = "mean",
                 na.policy = "omit", na.rm = TRUE)
  }))

  # which.max returns the LAYER index; layers are in model$levels order, so
  # index i -> as.integer(lv[i]). No raster-name parsing => no "X3" trap.
  lab_idx <- terra::which.max(prob_s)
  out <- terra::mask(
    terra::subst(lab_idx, from = seq_len(n_lv), to = as.integer(lv)),
    mask_rast
  )

  names(out) <- 'class'
  out
}


#' Project consensus clusters to full raster using KNN trained on original points
#'
#' Trains KNN classifiers using:
#' - Response: consensus cluster labels (rank1) and top-3 cluster rankings
#' - Features: posterior-mean-rescaled predictor values + weighted coordinates
#'
#' This ensures the spatial projection is faithful to the consensus clustering
#' rather than being a separate clustering exercise.
#'
#' @param sample_pts SpatVector of the original fixed sample points
#' @param consensus_labels Integer vector of consensus cluster IDs (length = nrow(sample_pts))
#' @param stability_scores Numeric vector of stability scores (length = nrow(sample_pts))
#' @param top3_labels Integer matrix (n_pts x 3) of top-3 cluster assignments
#' @param predictors SpatRaster of raw environmental predictors
#' @param env_vars Character vector of predictor names
#' @param mean_betas Named numeric vector of posterior mean betas
#' @param mds_coords Numeric matrix (n_pts x 2) of MDS coordinates
#' @param tps_models List of Tps models for MDS raster interpolation
#' @param mask_rast SpatRaster defining spatial domain
#' @param planar_proj CRS for planar projection
#' @param smooth_window Integer focal window side length for class painting. Default 3.
#' @return List with cluster_raster, stability_raster, rank2/3 rasters, knn models
#' @keywords internal
#' @noRd
project_consensus_to_raster <- function(
  sample_pts,
  consensus_labels,
  stability_scores,
  top3_labels,
  predictors,
  env_vars,
  mean_betas,
  mds_coords,
  tps_models,
  mask_rast,
  planar_proj,
  smooth_window = 3
) {
  planar_proj <- planar_proj_terra(planar_proj)

  zero_beta_vars <- env_vars[abs(mean_betas[env_vars]) < .Machine$double.eps]
  if (length(zero_beta_vars) > 0L) {
    warning(sprintf(
      paste0(
        "project_consensus_to_raster: %d predictor(s) have a posterior mean ",
        "beta \u2248 0 and will be excluded from KNN training and raster ",
        "projection: %s. This is expected to be extremely rare; consider ",
        "increasing n_draws if it occurs repeatedly."
      ),
      length(zero_beta_vars),
      paste(zero_beta_vars, collapse = ", ")
    ))
    env_vars   <- setdiff(env_vars, zero_beta_vars)
    mean_betas <- mean_betas[env_vars]
  }

  if (length(env_vars) == 0L) {
    stop(
      "project_consensus_to_raster: all predictors have posterior mean beta ",
      "\u2248 0. Cannot build a rescaled feature space for KNN training. ",
      "Check your model or increase n_draws."
    )
  }


  # -- 1. Extract predictor values at the fixed points ------------------------
  # `predictors` is already RescaleRasters_bayes-scaled: values are on the
  # scale ((raw - mu) / sd) * |mean_beta|. Use them directly - no further
  # standardisation needed.
  pt_env <- terra::extract(predictors[[env_vars]], sample_pts, ID = FALSE)
  pt_rescaled <- as.data.frame(pt_env)

  # -- 3. Attach pre-computed MDS coordinate features -------------------------
  pt_rescaled$coord_x_w <- mds_coords[, 1]
  pt_rescaled$coord_y_w <- mds_coords[, 2]

  # -- 4. Attach response variables and filter complete cases -----------------
  pt_rescaled$rank1_cluster <- factor(consensus_labels)
  pt_rescaled$rank2_cluster <- factor(top3_labels[, 2])
  pt_rescaled$rank3_cluster <- factor(top3_labels[, 3])
  pt_rescaled$stability <- stability_scores

  complete_rows <- stats::complete.cases(pt_rescaled)
  pt_train <- pt_rescaled[complete_rows, ]

  if (nrow(pt_train) < 50) {
    stop("Fewer than 50 complete cases for KNN training. Check for NA values.")
  }

  # -- 5. Train KNNs -----------------------------------------------------------
  cluster_features <- setdiff(
    names(pt_train),
    c("rank1_cluster", "rank2_cluster", "rank3_cluster", "stability")
  )

  # Helper to check if a factor has enough levels for train/test split.
  # Requires enough per class that the test split (1 - split_prop) is non-empty.
  can_train_knn <- function(y, split_prop = 0.8) {
    if (length(unique(y)) < 2L) return(FALSE)
    counts <- table(y)
    min_needed <- ceiling(1 / (1 - split_prop))
    all(counts >= min_needed)
  }

  # Rank1 (consensus) clusters - drop classes too small for train/test split.
  min_needed <- ceiling(1 / (1 - 0.8))
  rank1_counts <- table(pt_train$rank1_cluster)
  keep_rank1 <- names(rank1_counts[rank1_counts >= min_needed])

  dropped <- setdiff(names(rank1_counts), keep_rank1)
  if (length(dropped) > 0L)
    message("Noise clusters (< ", min_needed, " pts), removing from downstream analysis: ",
            paste(dropped, collapse = ", "))

  if (length(keep_rank1) == 0L) {
    stop(
      "All rank1 clusters are noise (< ", min_needed, " pts each). ",
      "Try increasing n_pts or decreasing n (number of clusters)."
    )
  }

  if (length(keep_rank1) == 1L) {
    message(
      "Single rank1 cluster '", keep_rank1, "' remains after noise removal - ",
      "panmixia signal. Painting raster constant; KNN cluster models set to NULL."
    )
    pred_rescale <- predictors[[env_vars]]
    mds_rast     <- predict_mds_to_raster(tps_models, pred_rescale[[1]], mask_rast)
    pred_rescale <- c(pred_rescale, mds_rast)
    pred_rescale <- terra::mask(pred_rescale, mask_rast)

    knn_stability <- train_regression_knn(
      X = pt_train[, cluster_features, drop = FALSE],
      y = pt_train$stability
    )
    stability_raster <- terra::predict(pred_rescale, model = knn_stability, na.rm = TRUE)
    names(stability_raster) <- "cluster_stability"

    cluster_raster <- terra::rast(mask_rast)
    cluster_raster[] <- as.integer(keep_rank1)
    cluster_raster <- terra::mask(cluster_raster, mask_rast)
    names(cluster_raster) <- "class"  
    
    rank2_raster <- cluster_raster
    rank3_raster <- cluster_raster
    names(rank2_raster) <- "rank2_cluster"
    names(rank3_raster) <- "rank3_cluster"

    mask_planar <- terra::project(mask_rast, planar_proj)
    cluster_raster   <- terra::mask(terra::project(cluster_raster,   planar_proj, method = "near"), mask_planar)
    stability_raster <- terra::mask(terra::project(stability_raster, planar_proj), mask_planar)
    rank2_raster     <- terra::mask(terra::project(rank2_raster,     planar_proj, method = "near"), mask_planar)
    rank3_raster     <- terra::mask(terra::project(rank3_raster,     planar_proj, method = "near"), mask_planar)

    return(list(
      cluster_raster   = cluster_raster,
      stability_raster = stability_raster,
      rank2_raster     = rank2_raster,
      rank3_raster     = rank3_raster,
      knn_cluster      = NULL,
      knn_rank2        = NULL,
      knn_rank3        = NULL,
      knn_stability    = knn_stability
    ))
  }

  pt_rank1 <- pt_train[pt_train$rank1_cluster %in% keep_rank1, ]
  pt_rank1$rank1_cluster <- droplevels(pt_rank1$rank1_cluster)
  knn_data_rank1 <- pt_rank1[, cluster_features, drop = FALSE]
  knn_data_rank1$ID <- pt_rank1$rank1_cluster
  knn_rank1 <- trainKNN(knn_data_rank1, split_prop = 0.8)

  # Rank2 clusters - may have degenerate cases if all points assigned to same cluster
  if (can_train_knn(pt_train$rank2_cluster)) {
    knn_data_rank2 <- pt_train[, cluster_features, drop = FALSE]
    knn_data_rank2$ID <- pt_train$rank2_cluster
    knn_rank2 <- trainKNN(knn_data_rank2, split_prop = 0.8)
  } else {
    warning(
      "Rank2 clusters: insufficient variation for KNN training. Using rank1 model."
    )
    knn_rank2 <- knn_rank1 # Fallback
  }

  # Rank3 clusters
  if (can_train_knn(pt_train$rank3_cluster)) {
    knn_data_rank3 <- pt_train[, cluster_features, drop = FALSE]
    knn_data_rank3$ID <- pt_train$rank3_cluster
    knn_rank3 <- trainKNN(knn_data_rank3, split_prop = 0.8)
  } else {
    warning(
      "Rank3 clusters: insufficient variation for KNN training. Using rank1 model."
    )
    knn_rank3 <- knn_rank1 # Fallback
  }

  # Stability regression
  knn_stability <- train_regression_knn(
    X = pt_train[, cluster_features, drop = FALSE],
    y = pt_train$stability
  )

  # -- 6. Build prediction raster stack --------------------------------------
  # predictors is already RescaleRasters_bayes-scaled - use layers directly.
  pred_rescale <- predictors[[env_vars]]

  # Interpolate MDS axes to raster via Tps models fitted at sample points
  mds_rast     <- predict_mds_to_raster(tps_models, pred_rescale[[1]], mask_rast)
  pred_rescale <- c(pred_rescale, mds_rast)

  pred_rescale <- terra::mask(pred_rescale, mask_rast)

  # -- 7. Paint to full raster (smoothed-probability argmax) ------------------
  # Each rank painted via paint_smoothed_class: per-class probs, small focal
  # mean on the probability stack, then argmax. Suppresses low-confidence
  # flecks while preserving confident small patches. Stability stays a plain
  # regression predict (continuous, no argmax).
  cluster_raster <- paint_smoothed_class(
    knn_rank1$fit.knn, pred_rescale, mask_rast, w = smooth_window
  )

  rank2_raster <- paint_smoothed_class(
    knn_rank2$fit.knn, pred_rescale, mask_rast, w = smooth_window
  )
  names(rank2_raster) <- "rank2_cluster"

  rank3_raster <- paint_smoothed_class(
    knn_rank3$fit.knn, pred_rescale, mask_rast, w = smooth_window
  )
  names(rank3_raster) <- "rank3_cluster"

  stability_raster <- terra::predict(
    pred_rescale,
    model = knn_stability,
    na.rm = TRUE
  )
  names(stability_raster) <- "cluster_stability"

  # --- 8. Project to planar CRS -------------------------------------------
  # Categorical layers reproject with method = "near" to prevent ID bleed;
  # continuous stability stays bilinear (default).
  mask_planar <- terra::project(mask_rast, planar_proj)

  cluster_raster   <- terra::mask(terra::project(cluster_raster,   planar_proj, method = "near"), mask_planar)
  stability_raster <- terra::mask(terra::project(stability_raster, planar_proj), mask_planar)
  rank2_raster     <- terra::mask(terra::project(rank2_raster,     planar_proj, method = "near"), mask_planar)
  rank3_raster     <- terra::mask(terra::project(rank3_raster,     planar_proj, method = "near"), mask_planar)

  list(
    cluster_raster = cluster_raster,
    stability_raster = stability_raster,
    rank2_raster = rank2_raster,
    rank3_raster = rank3_raster,
    knn_cluster = knn_rank1$fit.knn,
    knn_rank2 = knn_rank2$fit.knn,
    knn_rank3 = knn_rank3$fit.knn,
    knn_stability = knn_stability
  )
}

# ==============================================================================
#  Label-remapping helpers for geographic reordering
# ------------------------------------------------------------------------------

#' Build a raw->geographic label lookup vector from pre/post reorder rasters
#'
#' Wraps `reassign_cluster_ids` to produce a named integer vector suitable
#' for remapping consensus_labels and top3 matrices from raw cutree IDs to
#' geographically-ordered IDs. Uses a stratified 1-point-per-class sample
#' so every class is guaranteed to appear in the lookup.
#'
#' @param raw_raster `SpatRaster` of raw cutree cluster IDs.
#' @param geo_raster `SpatRaster` of geographically-reordered cluster IDs.
#' @returns Named integer vector: names are raw labels, values are geo labels.
#'   Safe to use as a lookup via `lookup[as.character(raw_label_vector)]`.
#' @keywords internal
#' @noRd
.build_label_lookup <- function(raw_raster, geo_raster) {
  mapping <- reassign_cluster_ids(raw_raster, geo_raster)
  lookup_vec <- as.integer(mapping[, "new"])
  names(lookup_vec) <- as.character(mapping[, "old"])
  lookup_vec
}


#' Used to overwrite the original, raw, cluster ids. 
#' Allowing all reported values to follow the from NW most to SE most cluster ID numbering convention. 
#' @param old_rast SpatRast. The original classified raster
#' @param new_rast SpatRast. The re-numbered classified raster
#' @return A two column matrix, with nrows equal to the number of classes, with the old and new cluster IDs. 
#' @keywords internal
#' @noRd
reassign_cluster_ids <- function(old_rast, new_rast){

  class_pts <- terra::spatSample(
    x = old_rast,
    size = 1,
    method = 'stratified',
    as.points = TRUE
  )

  new_class <- terra::extract(
    x = new_rast,
    y = class_pts
  )

  setNames( # and figure out the return obj
    as.data.frame(
      cbind( 
        terra::as.data.frame(class_pts)[[1]],
        new_class[[2]]
      )
    ),
    nm = c('old', 'new')
  )
}

#' Retrain all KNNs using geographically-ordered cluster labels
#'
#' After geographic reordering the raw cutree labels no longer match the IDs
#' in Geometry$ID. This function rebuilds the feature matrix used in
#' project_consensus_to_raster and retrains KNN_Cluster, KNN_Rank2, KNN_Rank3,
#' and KNN_Stability on the remapped labels, so that all future KNN predictions
#' return geographically-ordered IDs.
#'
#' @param rast_list Return value of `project_consensus_to_raster` (used only
#'   for the stability raster and rank rasters; KNN models are replaced).
#' @param sample_pts `SpatVector` of fixed sample points.
#' @param consensus_labels Integer vector of geo-remapped rank1 labels.
#' @param top3_labels Integer matrix (n_pts x 3) of geo-remapped top-3 labels.
#' @param stability_scores Numeric vector of stability scores (unchanged).
#' @param predictors `SpatRaster` of raw environmental predictors.
#' @param env_vars Character vector of predictor names.
#' @param var_mu Named numeric vector of training-data means.
#' @param var_sd Named numeric vector of training-data SDs.
#' @param mean_betas Named numeric vector of posterior mean betas.
#' @param coord_wt Numeric coordinate weight.
#' @returns List mirroring `project_consensus_to_raster` output with KNN
#'   models retrained on geographic labels.
#' @keywords internal
#' @noRd
.retrain_knns_with_geo_labels <- function(
  rast_list,
  sample_pts,
  consensus_labels,
  top3_labels,
  stability_scores,
  predictors,
  env_vars,
  mds_coords
) {
  # Rebuild the same feature matrix as project_consensus_to_raster.
  # predictors is already RescaleRasters_bayes-scaled - extract directly,
  # no re-standardisation needed.
  pt_env      <- terra::extract(predictors[[env_vars]], sample_pts, ID = FALSE)
  pt_rescaled <- as.data.frame(pt_env)
  pt_rescaled$coord_x_w <- mds_coords[, 1]
  pt_rescaled$coord_y_w <- mds_coords[, 2]

  # Attach geo-remapped labels
  pt_rescaled$rank1_cluster <- factor(consensus_labels)
  pt_rescaled$rank2_cluster <- factor(top3_labels[, 2])
  pt_rescaled$rank3_cluster <- factor(top3_labels[, 3])
  pt_rescaled$stability      <- stability_scores

  complete_rows <- stats::complete.cases(pt_rescaled)
  pt_train      <- pt_rescaled[complete_rows, ]

  cluster_features <- setdiff(
    names(pt_train),
    c("rank1_cluster", "rank2_cluster", "rank3_cluster", "stability")
  )

  can_train_knn <- function(y, split_prop = 0.8) {
    if (length(unique(y)) < 2L) return(FALSE)
    min_needed <- ceiling(1 / (1 - split_prop))
    all(table(y) >= min_needed)
  }

  # Rank1 - drop classes too small for train/test split
  min_needed <- ceiling(1 / (1 - 0.8))
  rank1_counts <- table(pt_train$rank1_cluster)
  keep_rank1 <- names(rank1_counts[rank1_counts >= min_needed])

  dropped <- setdiff(names(rank1_counts), keep_rank1)
  if (length(dropped) > 0L)
    message("Noise clusters (< ", min_needed, " pts), removing from downstream analysis: ",
            paste(dropped, collapse = ", "))

  if (length(keep_rank1) == 0L) {
    stop(
      "All rank1 clusters are noise (< ", min_needed, " pts each). ",
      "Try increasing n_pts or decreasing n (number of clusters)."
    )
  }

  if (length(keep_rank1) == 1L) {
    knn_stability <- train_regression_knn(
      X = pt_train[, cluster_features, drop = FALSE],
      y = pt_train$stability
    )
    return(list(
      cluster_raster   = rast_list$cluster_raster,
      stability_raster = rast_list$stability_raster,
      rank2_raster     = rast_list$rank2_raster,
      rank3_raster     = rast_list$rank3_raster,
      knn_cluster      = NULL,
      knn_rank2        = NULL,
      knn_rank3        = NULL,
      knn_stability    = knn_stability
    ))
  }

  pt_rank1 <- pt_train[pt_train$rank1_cluster %in% keep_rank1, ]
  pt_rank1$rank1_cluster <- droplevels(pt_rank1$rank1_cluster)
  knn_data_rank1      <- pt_rank1[, cluster_features, drop = FALSE]
  knn_data_rank1$ID   <- pt_rank1$rank1_cluster
  knn_rank1           <- trainKNN(knn_data_rank1, split_prop = 0.8)

  # Rank2
  if (can_train_knn(pt_train$rank2_cluster)) {
    knn_data_rank2    <- pt_train[, cluster_features, drop = FALSE]
    knn_data_rank2$ID <- pt_train$rank2_cluster
    knn_rank2         <- trainKNN(knn_data_rank2, split_prop = 0.8)
  } else {
    knn_rank2 <- knn_rank1
  }

  # Rank3
  if (can_train_knn(pt_train$rank3_cluster)) {
    knn_data_rank3    <- pt_train[, cluster_features, drop = FALSE]
    knn_data_rank3$ID <- pt_train$rank3_cluster
    knn_rank3         <- trainKNN(knn_data_rank3, split_prop = 0.8)
  } else {
    knn_rank3 <- knn_rank1
  }

  # Stability regression (labels unchanged - stability scores are not IDs)
  knn_stability <- train_regression_knn(
    X = pt_train[, cluster_features, drop = FALSE],
    y = pt_train$stability
  )

  # Return same structure as project_consensus_to_raster, replacing KNNs
  # Rasters are taken from the original rast_list (they are painted by the
  # old KNN but the geographic reordering happens via reorder_clusters_geographically
  # on the raster directly, so they are already correct)
  list(
    cluster_raster   = rast_list$cluster_raster,
    stability_raster = rast_list$stability_raster,
    rank2_raster     = rast_list$rank2_raster,
    rank3_raster     = rast_list$rank3_raster,
    knn_cluster      = knn_rank1$fit.knn,
    knn_rank2        = knn_rank2$fit.knn,
    knn_rank3        = knn_rank3$fit.knn,
    knn_stability    = knn_stability
  )
}


# ==============================================================================
#  MDS coordinate helpers
# ==============================================================================

#' Compute habitat cost-distance MDS coordinates for sample points
#'
#' Uses the habitat suitability surface as a conductance layer: cells with
#' higher predicted suitability are easier to traverse. Pairwise cost-distances
#' between sample points are computed via `terra::costDist` (one Dijkstra pass
#' per source point), then reduced to two axes by classical MDS. Two thin-plate
#' spline models are fitted (one per axis) so that MDS values can be
#' interpolated to any raster grid in [predict_mds_to_raster()].
#'
#' @param sample_pts `SpatVector` of sample points (post complete-case filter).
#' @param habitat_rast `SpatRaster` used as conductance surface (e.g. the
#'   occurrence probability layer from [PostProcessSDM()]).
#' @param coord_wt Numeric. Scales MDS axes to `coord_wt x max(env range)`,
#'   matching the intent of the old Euclidean coordinate weighting.
#' @param env_rast `SpatRaster` of environmental predictors (used only to
#'   determine the target axis range).
#' @param env_vars Character vector of variable names in `env_rast`.
#' @return List with:
#'   \item{`mds_coords`}{Numeric matrix n_pts x 2 of scaled MDS coordinates.}
#'   \item{`tps_models`}{List `list(axis1, axis2)` of `fields::Tps` models
#'     mapping geographic coordinates to MDS values.}
#' @keywords internal
#' @noRd
compute_habitat_mds <- function(sample_pts, habitat_rast, coord_wt, env_rast, env_vars) {
  # Mask conductance to predictor domain - reduces cells processed without
  # trimming the extent, so future-scenario rasters (same extent) remain compatible
  hab_masked <- terra::mask(habitat_rast, env_rast[[env_vars[1]]])

  # Invert suitability to traversal cost: high suitability = low cost.
  # Clamp to a small positive floor so costDist never sees zero-cost cells.
  cost_rast <- terra::app(hab_masked, fun = function(x) 1 - x)
  cost_rast <- terra::clamp(cost_rast, lower = 1e-6, values = FALSE)

  # Pairwise accumulated cost-distances via terra::costDist - one Dijkstra pass
  # per source point. Terra-native: no gdistance / raster / sp conversion needed.
  # sample_pts is already a SpatVector (from spatSample as.points = TRUE).
  pts_v        <- sample_pts
  n_pts        <- nrow(pts_v)
  cost_mat     <- matrix(NA_real_, n_pts, n_pts)
  diag(cost_mat) <- 0

  for (i in seq_len(n_pts)) {
    cost_i <- cost_rast
    cost_i[terra::cellFromXY(cost_i, terra::crds(pts_v[i]))] <- 0
    cd <- terra::costDist(cost_i)
    cost_mat[i, ] <- as.numeric(terra::extract(cd, pts_v)[, 2])
  }
  cost_mat <- (cost_mat + t(cost_mat)) / 2  # enforce symmetry

  # Fully disconnected pairs get 10x the maximum finite cost
  max_fin <- max(cost_mat[is.finite(cost_mat)], na.rm = TRUE)
  cost_mat[!is.finite(cost_mat)] <- max_fin * 10

  # Classical MDS to 2 axes.
  # Degenerate cost matrices (uniform habitat -> all pairwise costs equal) produce
  # fewer than 2 positive eigenvalues. cmdscale warns and may return < 2 columns;
  # fall back to a zero matrix so scale_axis returns 0 for both axes (the Tps
  # models then predict 0 everywhere, making the coord features uninformative but
  # not crashing). Real data never hits this path.
  mds <- suppressWarnings(stats::cmdscale(cost_mat, k = 2))
  if (!is.matrix(mds) || ncol(mds) < 2L) {
    mds <- matrix(0.0, nrow = n_pts, ncol = 2L)
  }

  # Scale axes to coord_wt x max env range, matching old coord weight convention
  ranges     <- terra::global(env_rast[[env_vars]], fun = "range", na.rm = TRUE)
  target     <- max(abs(ranges$max - ranges$min), na.rm = TRUE) * coord_wt
  scale_axis <- function(v) {
    rng <- diff(range(v, na.rm = TRUE))
    if (!is.finite(rng) || rng == 0) return(rep(0, length(v)))
    (v - mean(v, na.rm = TRUE)) / rng * target
  }
  mds[, 1] <- scale_axis(mds[, 1])
  mds[, 2] <- scale_axis(mds[, 2])

  # Fit thin-plate splines: geographic coords -> MDS values, for raster prediction
  raw_coords <- terra::crds(sample_pts)

  invisible(utils::capture.output(
    tps1 <- fields::Tps(raw_coords, mds[, 1]),
    tps2 <- fields::Tps(raw_coords, mds[, 2]),
    type = "output"
  ))

  list(
    mds_coords = mds, 
    tps_models = list(
      axis1 = tps1, 
      axis2 = tps2,
      range1 = range(mds[, 1], na.rm = TRUE),
      range2 = range(mds[, 2], na.rm = TRUE)
    )
  )
}


#' Interpolate MDS coordinate axes to a raster surface
#'
#' Applies the thin-plate spline models from [compute_habitat_mds()] to
#' predict MDS axis values at every cell of a raster grid. The resulting two
#' layers (`coord_x_w`, `coord_y_w`) are the spatial features used by the KNN
#' classifiers, placing them in the same connectivity-aware coordinate space
#' used during clustering.
#'
#' @param tps_models List `list(axis1, axis2)` from [compute_habitat_mds()].
#' @param template_rast `SpatRaster` defining the prediction grid extent and
#'   resolution.
#' @param mask_rast `SpatRaster` used to mask NA cells from the output.
#' @return `SpatRaster` with two layers named `coord_x_w` and `coord_y_w`.
#' @keywords internal
#' @noRd
predict_mds_to_raster <- function(tps_models, template_rast, mask_rast) {
  # Crop to occupied extent before interpolation - skips ocean/unmodeled cells
  # (the bulk of compute for restricted-range species). terra::extend restores
  # the original extent with NA fill so output geometry is always consistent.
  mask_trimmed     <- terra::trim(mask_rast)
  template_cropped <- terra::crop(terra::rast(template_rast), mask_trimmed)

  r1 <- terra::interpolate(template_cropped, tps_models$axis1)
  r2 <- terra::interpolate(template_cropped, tps_models$axis2)

  if (!is.null(tps_models$range1)) {
    r1 <- terra::clamp(r1, tps_models$range1[1], tps_models$range1[2], values = TRUE)
    r2 <- terra::clamp(r2, tps_models$range2[1], tps_models$range2[2], values = TRUE)
  }
  
  r1 <- terra::mask(terra::extend(r1, template_rast), mask_rast)
  r2 <- terra::mask(terra::extend(r2, template_rast), mask_rast)

  out <- c(r1, r2)
  names(out) <- c("coord_x_w", "coord_y_w")
  out
}