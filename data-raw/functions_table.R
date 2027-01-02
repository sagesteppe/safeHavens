# Table of the main safeHavens functions, coloured to match the README flow chart.
#
# Only the functions needed to run each step are listed; optional helpers are
# left out (e.g. buildResistanceSurface can be run from populationResistance,
# and projectClusters calls rescaleFuture itself).
#
# Run from the package root:
#   Rscript data-raw/functions_table.R
# Writes to data-raw: functions_table.html (with links), .png (static), and the
# versions included by the function overview article and README.Rmd. Re-knit
# README.Rmd (update_readme.sh) afterwards.
# data-raw is in .Rbuildignore, so `gt` is not a dependency of the package.
# The .png also needs `webshot2` and a Chrome install.

library(gt)

out_dir <- "data-raw"
site <- "https://sagesteppe.github.io/safeHavens"

# ---- colours: the classDefs of the flow chart in README.Rmd ------------------
pal <- c(
  geo      = "#d95f02",
  rare     = "#e6ab02",
  ibr      = "#e7298a",
  env      = "#1b9e77",
  poly     = "#66a61e",
  decision = "#7570b3"
)

fn_class <- c(
  PointBasedSample         = "geo",
  EqualAreaSample          = "geo",
  OpportunisticSample      = "geo",
  IBDBasedSample           = "geo",
  KMedoidsBasedSample      = "rare",
  greatCircleDistance      = "rare", # not in the flow chart; only KMedoids needs it
  populationResistance     = "ibr",
  IBRSurface               = "ibr",
  elasticSDM               = "env",
  bayesianSDM              = "env",
  PostProcessSDM           = "env",
  RescaleRasters           = "env",
  RescaleRasters_bayes     = "env",
  EnvironmentalBasedSample = "env",
  PosteriorCluster         = "env",
  projectClusters          = "env", # 'PredictiveProvenance' in the flow chart
  projectClustersBayes     = "env",
  PolygonBasedSample       = "poly",
  PrioritizeSample         = "decision"
)

# ---- content -----------------------------------------------------------------
# required: other functions which must be run to complete the step, in run order
# optional: follow-ups which can be applied to the result
fn_row <- function(distance, fn, usage, required = character(),
                   optional = character(), vignette) {
  tibble::tibble(
    distance, fn, usage,
    required = list(required), optional = list(optional), vignette
  )
}

polygons <- c("PolygonBasedSample", "PrioritizeSample")

tab <- rbind(
  fn_row(
    "Geographic", "PointBasedSample",
    "Lays a regular grid of points over the species range and grows a polygon around each one. Needs only a range map; suits simple, continuous ranges.",
    optional = "PrioritizeSample", vignette = "GettingStarted"
  ),
  fn_row(
    "Geographic", "EqualAreaSample",
    "Splits the species range into n polygons of similar size using k-means. Use it when collections should represent similar amounts of land.",
    optional = "PrioritizeSample", vignette = "GettingStarted"
  ),
  fn_row(
    "Geographic", "OpportunisticSample",
    "Designs new collection areas around the collections you already hold. Use it to fill the geographic gaps in an existing set of accessions.",
    optional = "PrioritizeSample", vignette = "GettingStarted"
  ),
  fn_row(
    "Geographic", "IBDBasedSample",
    "Clusters the species range by great circle distance, reflecting isolation by distance. Suits patchy ranges.",
    optional = "PrioritizeSample", vignette = "GettingStarted"
  ),
  fn_row(
    "Geographic", "KMedoidsBasedSample",
    "Selects and ranks populations of rare species, allowing uncertain coordinates and missing sites. Accepts geographic or environmental distances.",
    required = "greatCircleDistance", vignette = "RareSpecies"
  ),
  fn_row(
    "Resistance", "IBRSurface",
    "Clusters the species range by landscape resistance. Use it when barriers, rather than distance alone, are likely to limit gene flow.",
    required = "populationResistance", optional = polygons,
    vignette = "IsolationByResistance"
  ),
  fn_row(
    "Environmental", "elasticSDM",
    "Fits an SDM by elastic net regression. Its coefficients weight the environmental variables used to cluster the range into similar habitats.",
    required = c("PostProcessSDM", "RescaleRasters", "EnvironmentalBasedSample"),
    optional = polygons, vignette = "SpeciesDistributionModels"
  ),
  fn_row(
    "Environmental", "bayesianSDM",
    "Fits a Bayesian SDM with a spatial effect. Clustering over posterior draws shows where environmental clusters are stable or uncertain.",
    required = c("PostProcessSDM", "RescaleRasters_bayes", "PosteriorCluster"),
    optional = polygons, vignette = "BayesianApproaches"
  ),
  fn_row(
    "Environmental", "projectClusters",
    "Predictive provenance: maps current elastic net clusters onto a climate scenario, flags novel climates, and reports cluster shifts.",
    required = c("elasticSDM", "PostProcessSDM", "RescaleRasters", "EnvironmentalBasedSample"),
    optional = polygons, vignette = "PredictiveProvenance"
  ),
  fn_row(
    "Environmental", "projectClustersBayes",
    "Bayesian predictive provenance: maps posterior clusters onto a climate scenario, flags novel climates, and calculates cluster stability.",
    required = c("bayesianSDM", "PostProcessSDM", "RescaleRasters_bayes", "PosteriorCluster"),
    optional = polygons, vignette = "BayesianApproaches"
  )
)

# ---- checks: fail if the table drifts from the package -----------------------
used <- unique(c(tab$fn, unlist(tab$required), unlist(tab$optional)))
n_char <- nchar(tab$usage)
exports <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", readLines("NAMESPACE"), value = TRUE))

stopifnot(
  "usage must be 100-150 characters" = all(n_char >= 100 & n_char <= 150),
  "function is not exported" = all(used %in% exports),
  "function has no colour" = all(used %in% names(fn_class)),
  "function has no help page" = all(file.exists(file.path("man", paste0(used, ".Rd")))),
  "vignette does not exist" = all(file.exists(file.path("vignettes", paste0(tab$vignette, ".Rmd"))))
)

# ---- cell html ---------------------------------------------------------------
fn_colour <- function(fn) unname(pal[fn_class[fn]])

# white is unreadable on the yellow used for rare species
text_on <- function(bg) ifelse(bg == pal[["rare"]], "#222222", "#ffffff")

fn_link <- function(fn, style) {
  sprintf('<a href="%s/reference/%s.html" style="%s">%s</a>', site, fn, style, fn)
}

chip <- function(fn, filled) {
  colour <- fn_colour(fn)
  look <- if (filled) {
    sprintf("background:%s;color:%s;border:1.5px solid %s;", colour, text_on(colour), colour)
  } else {
    sprintf("background:#ffffff;color:#222222;border:1.5px dashed %s;", colour)
  }
  fn_link(fn, paste0(
    look, "display:inline-block;border-radius:4px;padding:1px 6px;margin:2px;",
    "font-family:monospace;font-size:12px;text-decoration:none;"
  ))
}

chips <- function(required, optional) {
  out <- c(
    if (length(required)) paste(chip(required, filled = TRUE), collapse = " "),
    if (length(optional)) paste(chip(optional, filled = FALSE), collapse = " ")
  )
  paste(out, collapse = "<br>")
}

vignette_title <- function(name) {
  lines <- readLines(file.path("vignettes", paste0(name, ".Rmd")), n = 5)
  gsub('^title: *"|" *$', "", grep("^title:", lines, value = TRUE)[1])
}

# bold a word in the colour of its distance group
group_word <- function(text, word, class) {
  sub(
    word,
    sprintf('<span style="color:%s;font-weight:bold;">%s</span>', pal[[class]], word),
    text, fixed = TRUE
  )
}

# KMedoids accepts either distance, so its usage text points to both groups.
# Done here, not in `tab`, to keep html out of the length check and the README.
usage_html <- tab$usage
kmed <- tab$fn == "KMedoidsBasedSample"
usage_html[kmed] <- usage_html[kmed] |>
  group_word("geographic", "geo") |>
  group_word("environmental", "env")

cells <- tibble::tibble(
  distance = tab$distance,
  fn = fn_link(tab$fn, paste0(
    "color:", text_on(fn_colour(tab$fn)),
    ";font-family:monospace;font-weight:bold;text-decoration:none;"
  )),
  usage = usage_html,
  related = mapply(chips, tab$required, tab$optional),
  vignette = sprintf(
    '<a href="%s/articles/%s.html">%s</a>',
    site, tab$vignette, vapply(tab$vignette, vignette_title, character(1))
  )
)

# ---- table -------------------------------------------------------------------
key <- function(label, style) {
  sprintf(
    '<span style="border:1.5px %s #555555;border-radius:4px;padding:0 6px;%s">%s</span>',
    if (style == "filled") "solid" else "dashed",
    if (style == "filled") "background:#555555;color:#ffffff;" else "",
    label
  )
}

# gt has no rotation option; this css makes the text read from bottom to top
vertical <- paste(
  "writing-mode: vertical-rl; transform: rotate(180deg);",
  "text-align: center; vertical-align: middle; white-space: nowrap;"
)

functions_table <- gt(cells, groupname_col = "distance", row_group_as_column = TRUE) |>
  tab_stubhead(label = "Dist.") |>
  cols_label(
    fn = "Function", usage = "Usage",
    related = "Related functions", vignette = "Vignette"
  ) |>
  fmt_passthrough(columns = c(fn, usage, related, vignette), escape = FALSE) |>
  tab_source_note(html(paste(
    key("filled", "filled"), "also needed to complete the step, in the order shown.",
    key("dashed", "dashed"), "optional follow-up."
  ))) |>
  tab_style(cell_text(weight = "bold"), cells_column_labels()) |>
  tab_style(cell_text(weight = "bold"), cells_stubhead()) |>
  tab_style(cell_text(weight = "bold", v_align = "middle"), cells_row_groups()) |>
  tab_style(vertical, cells_row_groups()) |>
  tab_style(vertical, cells_stubhead()) |>
  tab_style(cell_text(v_align = "middle"), cells_body()) |>
  cols_width(
    distance ~ px(45), fn ~ px(190), usage ~ px(400), related ~ px(310), vignette ~ px(100)
  ) |>
  tab_options(table.font.size = px(14), data_row.padding = px(8))

for (i in seq_len(nrow(tab))) {
  functions_table <- tab_style(
    functions_table,
    style = cell_fill(color = fn_colour(tab$fn[i])),
    locations = cells_body(columns = fn, rows = !!i)
  )
}

# ---- markdown version for the README ------------------------------------------
# GitHub drops cell colours, so a small swatch image carries the colour instead.
for (cl in unique(fn_class[tab$fn])) {
  writeLines(
    sprintf(
      '<svg xmlns="http://www.w3.org/2000/svg" width="12" height="12"><rect width="12" height="12" rx="2" fill="%s"/></svg>',
      pal[[cl]]
    ),
    file.path("man", "figures", paste0("swatch-", cl, ".svg"))
  )
}

md_fn <- function(fn, swatch = TRUE) {
  paste0(
    if (swatch) sprintf('<img src="man/figures/swatch-%s.svg" alt="" /> ', fn_class[fn]),
    sprintf("[`%s`](%s/reference/%s.html)", fn, site, fn)
  )
}

md_related <- function(required, optional) {
  paste(c(
    if (length(required)) paste(md_fn(required, FALSE), collapse = ", "),
    if (length(optional)) paste0("*Optional:* ", paste(md_fn(optional, FALSE), collapse = ", "))
  ), collapse = "<br>")
}

md_rows <- sprintf(
  "| %s | %s | %s | [%s](%s/articles/%s.html) |",
  md_fn(tab$fn), tab$usage,
  mapply(md_related, tab$required, tab$optional),
  vapply(tab$vignette, vignette_title, character(1)), site, tab$vignette
)

# ---- write -------------------------------------------------------------------
# functions_table_fragment.html is included by vignettes/articles/FunctionOverview.Rmd
# functions_table.md is included by README.Rmd
gtsave(functions_table, file.path(out_dir, "functions_table.html"))
# links do nothing in the png, so show the vignette titles as ordinary text
functions_table |>
  opt_css('a[href*="/articles/"] { color: inherit !important; text-decoration: none !important; }') |>
  gtsave(file.path(out_dir, "functions_table.png"), vwidth = 1300, zoom = 2)
writeLines(
  as_raw_html(functions_table, inline_css = TRUE),
  file.path(out_dir, "functions_table_fragment.html")
)
writeLines(
  c(
    # non-breaking spaces stop the usage column being squeezed on GitHub
    paste0(
      "| Function | Usage", strrep("&nbsp;", 38),
      " | Related functions | Vignette |"
    ),
    "|----------|-------|-------------------|----------|",
    md_rows
  ),
  file.path(out_dir, "functions_table.md")
)
