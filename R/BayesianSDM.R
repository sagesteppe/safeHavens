#' Fit a Bayesian spatial GLMM as a species distribution model
#'
#' @description
#' A Bayesian alternative to [elasticSDM()] using `brms`. Fits a binomial GLMM
#' with a Gaussian process spatial random effect over the full pairwise distance
#' matrix (via a kernel covariance, no mesh approximation). All environmental
#' predictors are retained; shrinkage toward zero is handled by priors rather
#' than variable selection.
#'
#' Users should either (a) remove highly correlated predictors beforehand, or
#' (b) pass PCA axes as predictors (see `pca_predictors` argument), which is
#' the recommended workflow.
#'
#' The function returns an object structurally compatible with the `safeHavens`
#' downstream workflow: the same named list slots are populated where
#' meaningful, with Bayesian-specific additions (posterior draws, LOO-CV).
#'
#' @param x An `sf` object of occurrence points. Must have an `occurrence`
#'   column coded 0/1, OR the function will assume all rows are presences and
#'   generate pseudo-absences (matching [elasticSDM()] behaviour).
#' @param predictors A `terra` SpatRaster stack of environmental predictors.
#' @param planar_projection Numeric EPSG code or proj4 string for a planar
#'   (metre-unit) CRS. Used for spatial thinning and to derive GP coordinates.
#'   See [elasticSDM()] for guidance.
#' @param quantile_v Numeric thinning quantile passed to [spThin::thin()].
#'   Defaults to `0.025`. Set to `0.001` for essentially no thinning.
#' @param resample Boolean, Defaults to FALSE. Used to place 15% of the requested points in areas undersampled by sdm::background functions.
#' @param prior_type Character. Prior family placed on the fixed-effect
#'   environmental coefficients. One of:
#'   \describe{
#'     \item{`"horseshoe"`}{Regularised horseshoe (Piironen & Vehtari 2017).
#'       Best when many predictors may be irrelevant. Requires the expected
#'       number of non-zero coefficients via `p0` (see `...`).}
#'     \item{`"normal"`}{`Normal(0, prior_scale)`. Simple and fast; reasonable
#'       when predictors are pre-selected or are PCA axes.}
#'     \item{`"student"`}{Student-t(3, 0, prior_scale). Heavier tails than
#'       Normal; a middle ground.}
#'   }
#'   Defaults to `"horseshoe"`.
#' @param prior_scale Numeric. Scale parameter for `"normal"` and `"student"`
#'   priors. Ignored for `"horseshoe"`. Defaults to `1` (weakly informative on
#'   the log-odds scale when predictors are standardised).
#' @param pca_predictors Logical. If `TRUE`, replace the raw predictor stack
#'   with its principal components before fitting. The number of axes retained
#'   is controlled by `pca_axes`. Defaults to `FALSE`.
#' @param pca_axes Integer. Number of PCA axes to retain when
#'   `pca_predictors = TRUE`. Defaults to `5`.
#' @param gp_scale_prior A `brms` prior object for the GP length-scale
#'   parameter, or `NULL` to use brms default. The default `NULL` uses
#'   `inv_gamma(3, 1)`, which is weakly informative and appropriate for most
#'   ecological datasets. Override only if you have strong prior knowledge about
#'   the spatial range of your species (e.g., `prior(inv_gamma(5, 2), class = lscale, coef = "")`
#'   for tighter spatial autocorrelation).
#' @param feature_selection Character. Variable selection method to apply before
#'   Bayesian model fitting. One of:
#'   \describe{
#'     \item{`"ffs"`}{Forward feature selection via CAST::ffs(). Uses spatial CV
#'       folds to select variables. Fast and spatially-aware. Default.}
#'     \item{`"none"`}{No feature selection; use all predictors (or all PCA axes).
#'       Relies on horseshoe prior for shrinkage.}
#'   }
#' @param vif Boolean, default TRUE, Whether to run usdm::vifcor to remove highly collinear features, default theta used.
#' @param min_ffs_var Integer. Minium number of ffs vars to start with.
#' @param chains Integer. Number of MCMC chains. Defaults to `4`.
#' @param iter Integer. Total iterations per chain (including warmup). Defaults
#'   to `5000`.
#' @param warmup Integer. Warmup iterations per chain; must be less than `iter`.
#'   Defaults to `2000`.
#' @param cores Integer. Parallel cores. Defaults to 8.
#' @param loo_subsample_n Integer or `NULL`. When the training set exceeds 5 000
#'   observations, LOO is computed via subsampling. If `NULL` (default), the
#'   subsample size is set automatically (20 \% at n = 5 000, tapering to 5 \%
#'   at n >= 10 000). Supply an integer (e.g. `500`) to override this — useful
#'   on machines with limited memory or when a quick diagnostic run is needed.
#' @param k Integer. Number of spatial CV folds (CAST `knndm`). Defaults to
#'   `5`.
#' @param seed Integer. Random seed for reproducibility. Defaults to `42`.
#' @param backend Character. Stan backend passed to [brms::brm()]. One of
#'   `"cmdstanr"` (recommended, faster) or `"rstan"`. Defaults to
#'   `"cmdstanr"`.
#' @param ... Additional arguments forwarded to [brms::brm()]. Also accepts
#'   `p0` (integer, expected non-zero predictors) for the horseshoe prior;
#'   defaults to `floor(ncol(pred_matrix) / 2)`. If you intend to save the
#'   fitted model and run `loo_moment_match` in a later session, pass
#'   `output_dir = "/persistent/path"` here so cmdstanr writes its CSV files to
#'   a non-temporary location; without this the compiled model binary is lost
#'   when the session ends and moment matching will fail on reload.
#' @param fact Numeric, default 3.
#'  Factor to multiple the number of occurrence records by to generate the number of background (absence) points. #'
#' @returns A named list with the following elements, mirroring [elasticSDM()]:
#' \describe{
#'   \item{`RasterPredictions`}{`SpatRaster` of posterior mean predicted
#'     occurrence probability.}
#'   \item{`RasterPredictions_sd`}{`SpatRaster` of posterior SD (uncertainty).}
#'   \item{`Predictors`}{The predictor raster stack actually used (may be PCA
#'     axes if `pca_predictors = TRUE`).}
#'   \item{`PCNM`}{Always `NULL`; slot retained for workflow compatibility.}
#'   \item{`Model`}{The fitted `brmsfit` object.}
#'   \item{`CVStructure`}{CAST `knndm` object with fold indices.}
#'   \item{`LOO`}{`loo` object from approximate leave-one-out cross-validation
#'     via PSIS-LOO. Replaces `ConfusionMatrix`.}
#'   \item{`ConfusionMatrix`}{A simple threshold-based confusion matrix
#'     (threshold = 0.5 on posterior mean) on the held-out test fold, for
#'     comparability with [elasticSDM()] output.}
#'   \item{`TrainData`}{`sf` object used for model fitting.}
#'   \item{`TestData`}{`sf` object held out for evaluation.}
#'   \item{`PredictMatrix`}{The numeric matrix of predictor values used for
#'     the spatial raster prediction.}
#'   \item{`PCAModel`}{The `prcomp` object if `pca_predictors = TRUE`,
#'     otherwise `NULL`. Retained so users can project new data onto the same
#'     axes.}
#'   \item{`Diagnostics`}{Named list: `Rhat` (max R-hat across all parameters),
#'     `BulkESS` (min bulk ESS), `TailESS` (min tail ESS). Flags convergence
#'     problems automatically.}
#' }
#'
#' @examples
#' \dontrun{
#' library(sf)
#' library(terra)
#'
#' x <- read.csv(file.path(system.file(package = "dismo"), "ex", "bradypus.csv"))
#' x <- sf::st_as_sf(x[, c("lon", "lat")], coords = c("lon", "lat"), crs = 4326)
#'
#' files <- list.files(
#'   path    = file.path(system.file(package = "dismo"), "ex"),
#'   pattern = "grd",
#'   full.names = TRUE
#' )
#' predictors <- terra::rast(files)
#'
#' # Recommended workflow: PCA axes as predictors, horseshoe prior
#' result <- bayesianSDM(
#'   x                 = x,
#'   predictors        = predictors,
#'   planar_projection = 5070,
#'   pca_predictors    = TRUE,
#'   pca_axes          = 5,
#'   prior_type        = "horseshoe",
#'   chains            = 4,
#'   iter              = 2000,
#'   warmup            = 1000
#' )
#'
#' terra::plot(result$RasterPredictions)
#' terra::plot(result$RasterPredictions_sd)  # uncertainty surface
#' print(result$Diagnostics)
#' }
#'
#' @seealso [elasticSDM()] for the elastic-net alternative,
#'   [brms::brm()], [CAST::knndm()]
#' @export
bayesianSDM <- function(
  x,
  predictors,
  planar_projection,
  quantile_v = 0.025,
  prior_type = c("horseshoe", "normal", "student"),
  prior_scale = 1,
  pca_predictors = TRUE,
  pca_axes = 5,
  gp_scale_prior = NULL,
  resample = FALSE,
  feature_selection = c("ffs", "none"),
  vif = TRUE,
  min_ffs_var = 5,
  chains = 4,
  iter = 5000,
  warmup = 2000,
  cores = 8,
  k = 5,
  seed = 42,
  backend = "cmdstanr",
  fact = 3,
  loo_subsample_n = NULL,
  ...
) {
  prior_type <- match.arg(prior_type)
  dots <- list(...)

  if (warmup >= iter) {
    stop(sprintf(
      "`warmup` (%d) must be less than `iter` (%d); otherwise no posterior draws are kept.",
      as.integer(warmup), as.integer(iter)
    ), call. = FALSE)
  }

  # ----0. Optional VIFcor on covariables --------------------------------------
  # remove highly collinear features before the feature selection pass.
  if (vif) {
    vif_results <- usdm::vifcor(predictors)
    predictors <- terra::subset(predictors, vif_results@results$Variables)
  }

  # --- 0. Optional PCA on raster surface ----------------------------------
  # Run PCA BEFORE background generation so eDist method works on orthogonal axes
  # rather than potentially collinear raw predictors (avoids singular covariance)
  pca_model <- NULL
  if (pca_predictors) {
    pca_result <- run_pca_on_raster(predictors, pca_axes)
    predictors <- pca_result$raster # SpatRaster of PC axes
    pred_names <- pca_result$pc_names
    pca_model <- pca_result$pca_model
  } else {
    pred_names <- names(predictors)
  }

  if (min_ffs_var >= terra::nlyr(predictors)) {
    min_ffs_var = 2
  }

  # --- 1. Background points & occurrence column -------------------------------
  if (!"occurrence" %in% names(x)) {
    x$occurrence <- 1L
    pa <- generate_background_points(predictors, x, fact, resample)
    x <- dplyr::bind_rows(x, pa)
  }
  x <- dplyr::mutate(x, occurrence = as.integer(as.character(occurrence)))

  # --- 2. Spatial thinning ----------------------------------------------------
  x <- thin_occurrence_points(x, quantile_v)

  # --- 3. Extract predictor values ---------------------------------------------
  x <- extract_predictors_to_points(x, predictors)

  # Drop any rows with NA in extracted predictors
  complete <- stats::complete.cases(sf::st_drop_geometry(x)[, pred_names])
  x <- x[complete, ]

  # --- 4. Train / test split --------------------------------------------------
  index <- unlist(caret::createDataPartition(factor(x$occurrence), p = 0.8))
  train <- x[index, ]
  test <- x[-index, ]

  # --- 5. Spatial CV folds (CAST knndm) ----------------------------------------
  cv_folds <- create_spatial_cv_folds(train, predictors, planar_projection, k = k)

  # --- 6. Optional feature selection -------------------------------------------
  feature_selection <- match.arg(feature_selection)
  if (feature_selection != "none") {  
    message(sprintf(
      "Running %s feature selection (step 6 / 14) ...",
      toupper(feature_selection)
    ))
    # nocov start
    selected_vars <- perform_feature_selection_bayes(
      train = train,
      pred_names = pred_names,
      cv_folds = cv_folds,
      min_ffs_var = min_ffs_var,
      method = feature_selection,
      cores = cores
    )
   # nocov end

    if (length(selected_vars) == 0) {
      warning("Feature selection returned 0 variables. Using all predictors.")
    } else {
      message(sprintf(
        "  Selected %d of %d variables: %s",
        length(selected_vars),
        length(pred_names),
        paste(selected_vars, collapse = ", ")
      ))
      pred_names <- selected_vars
      predictors <- predictors[[pred_names]] # Subset raster
    }
  }

  # --- 7. Build GP coordinates (planar, scaled) ---------------------------------
  # brms gp() uses raw coordinate columns; we work in km for numerical stability
  train <- add_planar_coords(train, planar_projection, scale_km = TRUE)
  test <- add_planar_coords(test, planar_projection, scale_km = TRUE)

  # --- 8. Assemble model formula -------------------------------------------------
  env_terms <- paste(pred_names, collapse = " + ")
  bf_formula <- stats::as.formula(
    sprintf(
      "occurrence ~ %s + s(gp_x, gp_y, bs = 'gp')",
      env_terms
    )
  )

  # --- 9. Priors ------------------------------------------------------------------
  # nocov start
  model_prior <- build_priors(
    prior_type = prior_type,
    prior_scale = prior_scale,
    pred_names = pred_names,
    n_obs = nrow(train),
    p0 = dots[["p0"]],
    gp_prior = gp_scale_prior
  )

  # --- 10. Fit model ------------------------------------------------------------------
  merged_control <- utils::modifyList(
    list(adapt_delta = 0.99),
    if (!is.null(dots[["control"]])) dots[["control"]] else list()
  )
  dots[["control"]] <- NULL

  threads_per_chain <- floor(cores / chains)
  use_threading <- backend == "cmdstanr" &&
    threads_per_chain > 1L &&
    nrow(train) > 2000L

  brm_args <- c(
    list(
      formula  = bf_formula,
      data     = sf::st_drop_geometry(train),
      family   = brms::bernoulli(link = "logit"),
      prior    = model_prior,
      chains   = chains,
      iter     = iter,
      warmup   = warmup,
      cores    = cores,
      seed     = seed,
      backend  = backend,
      save_pars = brms::save_pars(all = TRUE),
      control  = merged_control,
      init     = if (is.null(dots[["init"]])) 0.1 else dots[["init"]]
    ),
    if (backend == "cmdstanr") {
      out_dir <- if (!is.null(dots[["output_dir"]])) dots[["output_dir"]] else tempdir()
      list(save_cmdstan_config = TRUE, output_dir = out_dir)
    } else list(),
    if (use_threading) list(threads = brms::threading(threads_per_chain, static = TRUE)) else list(),
    dots[!names(dots) %in% c("init", "p0", "output_dir")]
  )

  message("Fitting model (step 10/14) [", format(Sys.time(),'%Y-%m-%d %H:%M:%S'),  "] ...")
  fit <- do.call(brms::brm, brm_args)

  # nocov end

  # --- 10b. Convergence diagnostics ----------------------------------------------------
  diagnostics <- check_convergence(fit)
  if (diagnostics$max_Rhat > 1.05) {
    warning(
      sprintf(
        "Max R-hat = %.3f > 1.05. Chains may not have converged. ",
        diagnostics$max_Rhat
      ),
      "Consider increasing `iter` or inspecting pairs/trace plots."
    )
  }

  # --- 11. LOO cross-validation ---------------------------------------------------------
  message("Computing PSIS-LOO (step 11/14) [", format(Sys.time(), '%H:%M:%S'),  "] ...")
  n_train <- nrow(train)
  if (n_train > 3000) {
    # Linear taper: 20 % at n=3000, 10 % at n>=10000
    frac <- if (n_train >= 10000) 0.10 else 0.20 - (n_train - 3000) * (0.10 / 7000)
    subsample_size <- if (!is.null(loo_subsample_n)) {
      as.integer(loo_subsample_n)
    } else {
      max(100L, as.integer(round(n_train * frac)))
    }
    message(sprintf(
      "  Large dataset (%d obs): using LOO subsampling (n = %d).",
      n_train, subsample_size
    ))
    log_lik_mat <- brms::log_lik(fit)
    r_eff       <- loo::relative_eff(
      exp(log_lik_mat),
      log      = FALSE,
      chain_id = rep(1:4, each = nrow(log_lik_mat) / 4),
      cores    = cores
    )
    obs_idx    <- sample(seq_len(ncol(log_lik_mat)), size = subsample_size)
    loo_result <- loo::loo(
      log_lik_mat[, obs_idx],
      r_eff = r_eff[obs_idx],
      cores = cores
    )
  } else {
    loo_result <- brms::loo(
      fit,
      cores        = cores,
      moment_match = TRUE,
      reloo        = TRUE
    )
  }

  # --- 12. Test-set confusion matrix ----------------------------------------------------
  message("Performing Model evaluation  (step 12/14) [", format(Sys.time(),'%H:%M:%S'),  "] ...")
  cm <- evaluate_bayes_model(fit, test, pred_names)

  # --- 13. Spatial raster predictions --------------------------------------------------
  # nocov start
  message("Predicting model onto raster surface (step 13/14) [", format(Sys.time(),'%H:%M:%S'),  "] ...")
  rast_list <- create_bayes_spatial_predictions(
    fit = fit,
    predictors = predictors,
    pred_names = pred_names,
    planar_projection = planar_proj_terra(planar_projection),
    iter = iter
  )

  # -- 14. Area of Applicability surface
  message("Computing Area of Applicability (AOA) (step 14/14) [", format(Sys.time(),'%H:%M:%S'),  "] ...")
  aoa_result <- compute_aoa_bayes(
    model = fit,
    train = train,
    predictors = predictors,
    cv_folds = cv_folds,
    use_posterior_mean = TRUE,
    LPD = TRUE, 
    cores = cores
  )
  # nocov end

  aoa_surf <- c(aoa_result$AOA, aoa_result$DI, aoa_result$LPD)
  names(aoa_surf) <- c('AOA', 'DI', 'LPD')

  list(
    RasterPredictions = rast_list$mean,
    RasterPredictions_sd = rast_list$sd,
    Predictors = predictors,
    PCNM = NULL,
    Model = fit,
    CVStructure = cv_folds,
    LOO = loo_result,
    ConfusionMatrix = cm,
    TrainData = train,
    TestData = test,
    PredictMatrix = rast_list$pred_matrix,
    AOA = aoa_surf,
    AOA_Diagnostics = list(
      threshold = aoa_result$parameters$threshold,
      AOA_coverage = sum(terra::values(aoa_result$AOA), na.rm = TRUE) /
        sum(!is.na(terra::values(aoa_result$AOA)))
    ),
    PCAModel = pca_model,
    Diagnostics = diagnostics
  )
}


# ==============================================================================
#  Internal helpers
# ==============================================================================

#' Perform feature selection before Bayesian model fitting
#'
#' Uses either CAST forward feature selection (spatially-aware)
#' to reduce predictor set before expensive Bayesian fitting.
#'
#' @param train sf object with training data
#' @param pred_names Character vector of predictor names
#' @param cv_folds CAST knndm object with CV fold indices
#' @param method Currently only "ffs"
#' @param min_ffs_var Minimum number of FFS variables to start with.
#' @param cores Number of cores to use.
#' @return Character vector of selected predictor names
#' @keywords internal
#' @noRd
perform_feature_selection_bayes <- function(
  train,
  pred_names,
  cv_folds,
  method,
  min_ffs_var,
  cores
) {
  train_df <- sf::st_drop_geometry(train)

  if (method == "ffs") {
    # Forward feature selection using spatial CV folds
    # nocov start
    ffs_cores <- if (.Platform$OS.type == "unix"){cores} else 1L
    ffs_result <- suppressMessages(
      CAST::ffs(
        predictors = train_df[, pred_names, drop = FALSE],
        response = factor(train_df$occurrence),
        method = "glm",
        minVar = min_ffs_var,
        family = stats::binomial(),
        metric = "Accuracy",
        trControl = caret::trainControl(
          method = "cv",
          index = cv_folds$indx_train,
          indexOut = cv_folds$indx_test,
          savePredictions = FALSE,
          verboseIter = FALSE
        ),
        verbose = FALSE,
        cores = ffs_cores
      )
    )
    # nocov end
    return(ffs_result$selectedvars)
  }

  # Fallback
  pred_names
}

#' Add scaled planar coordinates to an sf object
#'
#' Projects to `planar_projection`, extracts XY coordinates in kilometres,
#' and appends as columns `gp_x` and `gp_y`. Scaling to km avoids the
#' numerical issues that arise when GP length-scales must span millions of
#' metres.
#'
#' @param x sf object
#' @param planar_projection EPSG or proj4 string
#' @param scale_km Logical; divide metres by 1000? Defaults to TRUE.
#' @return sf object with `gp_x` and `gp_y` columns
#' @keywords internal
#' @noRd
add_planar_coords <- function(x, planar_projection, scale_km = TRUE) {
  coords <- sf::st_coordinates(sf::st_transform(x, planar_projection))
  divisor <- if (scale_km) 1000 else 1
  x$gp_x <- coords[, "X"] / divisor
  x$gp_y <- coords[, "Y"] / divisor
  x
}


#' Run PCA on raster predictors only
#'
#' Fits PCA on a random sample of raster cells (up to 50,000 for memory),
#' then projects the full raster onto the retained axes. This happens BEFORE
#' any point-based operations so that background sampling (eDist method) works
#' on orthogonal PC axes rather than potentially collinear raw predictors.
#'
#' @param predictors SpatRaster of raw environmental variables
#' @param pca_axes Integer, number of axes to retain
#' @return List: `raster` (SpatRaster of PCs), `pc_names` (character),
#'   `pca_model` (prcomp object)
#' @keywords internal
#' @noRd
run_pca_on_raster <- function(predictors, pca_axes) {
  pred_names <- names(predictors)

  # Fit PCA on raster values (sample for speed)
  rast_vals <- terra::spatSample(
    predictors,
    size = min(2500, terra::ncell(predictors)),
    method = "random",
    na.rm = TRUE
  )
  pca_model <- stats::prcomp(rast_vals, center = TRUE, scale. = TRUE)

  # Number of axes cannot exceed number of variables
  pca_axes <- min(pca_axes, length(pred_names))
  pc_names <- paste0("PC", seq_len(pca_axes))

  # Project raster - terra::predict calls stats::predict on a per-cell basis
  pc_raster <- terra::predict(
    predictors,
    model = pca_model,
    index = seq_len(pca_axes)
  )
  names(pc_raster) <- pc_names

  list(
    raster = pc_raster,
    pc_names = pc_names,
    pca_model = pca_model
  )
}


#' Build brms prior set
#'
#' @param prior_type One of "horseshoe", "normal", "student"
#' @param prior_scale Numeric scale for normal/student
#' @param pred_names Character vector of predictor names
#' @param n_obs Number of training observations
#' @param p0 Expected non-zero coefficients (horseshoe only)
#' @param gp_prior brms prior for GP length-scale
#' @return brms `brmsprior` object
#' @keywords internal
#' @noRd
build_priors <- function(
  prior_type,
  prior_scale,
  pred_names,
  n_obs,
  p0,
  gp_prior
) {
  p <- length(pred_names)

  env_prior <- switch(
    prior_type,
    horseshoe = {
      # Regularised horseshoe: Piironen & Vehtari (2017) default parameterisation
      # p0: expected number of non-zero slopes; if unset, use half of predictors
      p0_val <- if (is.null(p0)) floor(p / 2) else as.integer(p0)
      brms::prior(horseshoe(df = 1, par_ratio = NULL), class = b)
      # Note: brms handles the scale via global_scale = p0 / (p - p0) / sqrt(n)
      # exposed via set_prior() string form for full control:
      brms::set_prior(
        sprintf(
          "horseshoe(df = 1, scale_global = %f, df_global = 1, scale_slab = 2, df_slab = 4)",
          (p0_val / (p - p0_val + 0.5)) / sqrt(n_obs)
        ),
        class = "b"
      )
    },
    normal = brms::set_prior(
      sprintf("normal(0, %f)", prior_scale),
      class = "b"
    ),
    student = brms::set_prior(
      sprintf("student_t(3, 0, %f)", prior_scale),
      class = "b"
    )
  )

  intercept_prior <- brms::set_prior("normal(0, 2.5)", class = "Intercept")

  c(env_prior, intercept_prior)
}


#' Compute MCMC convergence diagnostics
#'
#' @param fit brmsfit object
#' @return Named list: max_Rhat, min_BulkESS, min_TailESS
#' @keywords internal
#' @noRd
check_convergence <- function(fit) {
  summ <- brms::posterior_summary(fit)
  rhats <- brms::rhat(fit)
  ess_b <- brms::neff_ratio(fit) # relative ESS

  # Raw ESS from posterior package
  draws <- brms::as_draws_df(fit)
  ess_raw <- posterior::summarise_draws(
    draws,
    bulk_ess = posterior::ess_bulk,
    tail_ess = posterior::ess_tail
  )

  list(
    max_Rhat = max(rhats, na.rm = TRUE),
    min_BulkESS = min(ess_raw$bulk_ess, na.rm = TRUE),
    min_TailESS = min(ess_raw$tail_ess, na.rm = TRUE),
    n_divergent = sum(brms::nuts_params(fit)$Value[
      brms::nuts_params(fit)$Parameter == "divergent__"
    ])
  )
}


#' Evaluate model on held-out test data and return a simple confusion matrix
#'
#' Posterior mean predicted probability is thresholded at 0.5.
#'
#' @param fit brmsfit
#' @param test_data sf object with `occurrence` and `gp_x`/`gp_y` columns
#' @param pred_names Character vector of predictor column names
#' @return caret confusionMatrix object
#' @keywords internal
#' @noRd
evaluate_bayes_model <- function(fit, test_data, pred_names) {
  pred_df <- sf::st_drop_geometry(test_data)

  # epred_rvars returns posterior distribution; rowMeans of draws = posterior mean
  epred <- brms::posterior_epred(
    fit,
    newdata = pred_df,
    allow_new_levels = TRUE # needed because GP is a new prediction location
  )
  # epred is draws x observations matrix
  prob_mean <- colMeans(epred)
  predicted <- factor(as.integer(prob_mean >= 0.5), levels = c(0, 1))
  observed <- factor(as.integer(pred_df$occurrence), levels = c(0, 1))

  caret::confusionMatrix(
    data = predicted,
    reference = observed,
    positive = "1"
  )
}

#' Generate posterior mean and SD raster predictions
#'
#' Uses terra::predict() with a custom wrapper function to efficiently
#' predict across the full raster. Much faster than manual chunking because
#' terra handles memory management and parallelization internally.
#'
#' @param fit brmsfit with s(gp_x, gp_y) spatial smooth (not gp() term)
#' @param predictors SpatRaster (possibly PCA)
#' @param pred_names Character vector of predictor column names
#' @param planar_projection EPSG or proj4 string
#' @param iter Number of iterations from parent function
#' @return List: `mean` SpatRaster, `sd` SpatRaster, `pred_matrix` data.frame
#' @keywords internal
#' @noRd
create_bayes_spatial_predictions <- function(fit, predictors, pred_names,
                                              planar_projection, iter) {
  
  template <- predictors[[1]]

  coords_ll <- terra::xyFromCell(template, 1:terra::ncell(template))
    coords_km <- sf::st_coordinates(
      sf::st_transform(
        sf::st_as_sf(as.data.frame(coords_ll), coords = c("x", "y"),
                     crs = sf::st_crs(terra::crs(template))),
        planar_projection
      )
    ) / 1000

  gp_x_rast <- terra::rast(template)
  gp_y_rast <- terra::rast(template)
  terra::values(gp_x_rast) <- coords_km[, 1]
  terra::values(gp_y_rast) <- coords_km[, 2]
  names(gp_x_rast) <- "gp_x"
  names(gp_y_rast) <- "gp_y"
  
  pred_stack <- c(predictors[[pred_names]], gp_x_rast, gp_y_rast)
  pred_vals     <- as.data.frame(pred_stack, xy = FALSE, na.rm = FALSE)
  complete_rows <- which(complete.cases(pred_vals))
  chunks        <- split(complete_rows, ceiling(seq_along(complete_rows) / 5000))
  ndraws_use    <- min(round(iter / 2, 0), 500L)

  out_mean <- rep(NA_real_, nrow(pred_vals))
  out_sd   <- rep(NA_real_, nrow(pred_vals))

  has_matrixStats <- requireNamespace("matrixStats", quietly = TRUE)
  if (!has_matrixStats)
    message("matrixStats not installed; using base R for column SDs. ",
            "Install matrixStats for faster posterior SD computation.")
  col_sds <- if (has_matrixStats) matrixStats::colSds else
    function(x) apply(x, 2, sd)

  process_chunk <- function(idx) {
    epred <- brms::posterior_epred(
      fit, newdata = pred_vals[idx, ],
      allow_new_levels = TRUE, ndraws = ndraws_use
    )
    list(mean = colMeans(epred), sd = col_sds(epred))
  }

  has_future <- requireNamespace("future.apply", quietly = TRUE)
  if (!has_future && length(chunks) > 1)
    message(length(chunks), " prediction chunks to process - ",
            "install future.apply to parallelize across a future plan.")
  chunk_results <- if (has_future) {
    future.apply::future_lapply(chunks, process_chunk, future.seed = TRUE)
  } else {
    lapply(chunks, process_chunk)
  }

  for (i in seq_along(chunks)) {
    out_mean[chunks[[i]]] <- chunk_results[[i]]$mean
    out_sd[chunks[[i]]]   <- chunk_results[[i]]$sd
  }

  rast_mean <- terra::rast(template)
  rast_sd   <- terra::rast(template)
  terra::values(rast_mean) <- out_mean
  terra::values(rast_sd)   <- out_sd
  names(rast_mean) <- "occurrence_prob_mean"
  names(rast_sd)   <- "occurrence_prob_sd"

  list(mean = rast_mean, sd = rast_sd, pred_matrix = pred_vals)
}


#' Compute Area of Applicability for Bayesian SDM
#'
#' @description
#' Computes the Area of Applicability (AOA) for a Bayesian SDM fitted with
#' [bayesianSDM()]. This is a wrapper around [CAST::aoa()] that extracts the
#' necessary components from the brmsfit object and formats them for CAST.
#'
#' @param sdm_result List output from [bayesianSDM()]. Must contain `Model`,
#'   `TrainData`, `Predictors`, and `CVStructure`.
#' @param newdata SpatRaster of predictors for which to compute AOA. Typically
#'   this is `sdm_result$Predictors`.
#' @param use_posterior_mean Logical. If `TRUE` (default), weights variables
#'   by posterior mean coefficient values. If `FALSE`, all variables weighted
#'   equally.
#' @param LPD Logical. Compute Local Point Density? Defaults to `TRUE`.
#' @param maxLPD Numeric or integer. Number of nearest neighbors for LPD.
#'   See [CAST::aoa()]. Defaults to `1` (use all training data).
#' @param ... Additional arguments passed to [CAST::aoa()].
#'
#' @details
#' The function extracts environmental predictor names from the brmsfit object,
#' computes variable weights from posterior mean coefficients (if
#' `use_posterior_mean = TRUE`), and formats the spatial CV folds from CAST
#' knndm for the AOA calculation.
#'
#' @returns An object of class `aoa` from CAST. See [CAST::aoa()] for details.
#' @keywords internal
#' @noRd
compute_aoa_bayes <- function(
  model,
  train,
  predictors,
  cv_folds,
  newdata = NULL,
  use_posterior_mean = TRUE,
  LPD = TRUE,
  maxLPD = 1,
  cores = 1L,
  ...
) {
  # --- 1. Extract environmental variable names ------------------------------------
  fe_names <- rownames(brms::fixef(model))
  fe_names <- sub("^b_", "", fe_names)
  # Filter out: Intercept and GAM smooth basis terms
  fe_names <- fe_names[!grepl("^(Intercept|s\\(|s[gp])", fe_names)]
  env_vars <- fe_names[fe_names %in% names(predictors)]

  if (length(env_vars) == 0) {
    stop("No environmental predictors matched between model and raster stack.")
  }

  message(sprintf(
    "Using %d environmental variables: %s",
    length(env_vars),
    paste(env_vars, collapse = ", ")
  ))

  # --- 2. Extract variable weights from posterior mean coefficients ---------------
  if (use_posterior_mean) {
    # Get posterior means (analogous to variable importance)
    fixef_summary <- brms::fixef(model, summary = TRUE)
    fixef_df <- as.data.frame(fixef_summary)
    fixef_df$Variable <- rownames(fixef_df)

    # Filter to env vars only
    fixef_df <- fixef_df[fixef_df$Variable %in% env_vars, ]

    # Use absolute value of Estimate as weight (like variable importance)
    weights <- abs(fixef_df$Estimate)
    names(weights) <- fixef_df$Variable

    # Normalize so they sum to something reasonable (optional, but helps interpretation)
    weights <- weights / sum(weights) * length(weights)

    # Format as data frame with one row (CAST expects this)
    weight_df <- as.data.frame(t(weights))
  } else {
    # Equal weights
    weight_df <- as.data.frame(t(rep(1, length(env_vars))))
    names(weight_df) <- env_vars
    message("Variables weighted equally.")
  }

  # ---- 3. Format CV folds for CAST ---------------------------------------------
  CVtest <- cv_folds$indx_test
  CVtrain <- cv_folds$indx_train

  # --- 4. Prepare training data -------------------------------------------------
  # CAST needs only the predictor columns, not occurrence
  train_predictors <- train[, env_vars, drop = FALSE] |>
    sf::st_drop_geometry()

  # ---- 5. Call CAST::aoa -------------------------------------------------------
  # nocov start
  aoa_linux <- Sys.info()[["sysname"]] == "Linux"
  aoa_cores <- if (aoa_linux) {cores} else 1L

  aoa_result <- withCallingHandlers(CAST::aoa(
    newdata = predictors,
    train = train_predictors,
    variables = env_vars,
    weight = weight_df,
    CVtest = CVtest,
    CVtrain = CVtrain,
    method = "L2",
    useWeight = use_posterior_mean,
    useCV = TRUE,
    LPD = LPD,
    maxLPD = maxLPD,
    parallel = aoa_linux,
    cores = aoa_cores,
    verbose = FALSE,
    ...
  ),
  message = function(m) {
    if (grepl("Progress cannot be visualized", conditionMessage(m), fixed = TRUE))
      invokeRestart("muffleMessage")
  })
  # nocov end

}
