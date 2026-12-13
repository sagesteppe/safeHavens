# Create a simple, theoretical, raster surface modelling Isolation by Distance.

Used in conjunction, preferably before `populationResistance` in the
`IBRBasedSample` workflow.

## Usage

``` r
buildResistanceSurface(
  base_raster,
  resistance_surface = NULL,
  oceans = NULL,
  lakes = NULL,
  rivers = NULL,
  tri = NULL,
  habitat = NULL,
  w_ocean = 100,
  w_lakes = 50,
  w_rivers = 20,
  w_tri = 1,
  w_habitat = 1,
  addtl_r = NULL,
  addtl_w = NULL
)
```

## Arguments

- base_raster:

  SpatRaster. Base raster for the study area. Provides template geometry
  and resolution.

- resistance_surface:

  SpatRaster. Optional pre-computed resistance raster. If provided, the
  raster-building arguments are ignored.

- oceans:

  SpatRaster. Binary (0/1) raster for ocean cells. Used to increase
  movement cost.

- lakes:

  SpatRaster. Binary (0/1) raster for lakes.

- rivers:

  SpatRaster. Binary (0/1) raster for rivers.

- tri:

  SpatRaster. Continuous raster of topographic roughness (TRI). Used to
  increase cost in mountainous terrain.

- habitat:

  SpatRaster. Continuous raster of habitat suitability. Low values
  increase cost.

- w_ocean:

  Numeric. Weight applied to oceans (default 2000).

- w_lakes:

  Numeric. Weight applied to lakes (default 200).

- w_rivers:

  Numeric. Weight applied to rivers (default 20).

- w_tri:

  Numeric. Weight applied to TRI (default 1).

- w_habitat:

  Numeric. Weight applied to habitat suitability (default 1).

- addtl_r:

  SpatRaster, 'raster stack'. Additional layers to include in the
  resistance surface

- addtl_w:

  Numeric vector. Must equal the length of addtl_r exactly. Weights for
  the additional rasters layers to include in the resistance surface

## Examples

``` r
# Build input rasters from the example data shipped with the package.
ext_dir <- system.file("extdata", package = "safeHavens")
tri_r <- terra::rast(file.path(ext_dir, "tri.tif"))

vect_ones <- function(f) { # read a vector layer and give it a value to rasterize
  v <- terra::vect(file.path(ext_dir, f))
  v$Value <- 1
  v
}
lakes_v <- vect_ones("lakes.gpkg")
lakes_v <- lakes_v[lakes_v$TYPE == "Lake", ] # drop reservoirs

ocean_r  <- terra::rasterize(vect_ones("oceans.gpkg"), tri_r, field = "Value", background = 0.1)
lakes_r  <- terra::rasterize(lakes_v, tri_r, field = "Value", background = 0.1)
rivers_r <- terra::rasterize(vect_ones("rivers.gpkg"), tri_r, field = "Value", background = 0.1)
base_rast <- terra::rast(ocean_r) # empty template raster

# Prepare resistance raster

# this also can run internally in `population resistance`,
# but for time sakes is best to prep ahead of time
# especially if treating multiple species in the same domain.
res <- buildResistanceSurface(
  base_raster = base_rast,
  oceans = ocean_r,
  lakes = lakes_r,
  rivers = rivers_r,
  tri = tri_r
)
```
