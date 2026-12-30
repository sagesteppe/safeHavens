<!-- README.md is generated from README.Rmd. Please edit that file -->

[![R build
status](https://github.com/sagesteppe/safeHavens/workflows/R-CMD-check/badge.svg)](https://github.com/sagesteppe/safeHavens/actions)
[![CodeFactor](https://www.codefactor.io/repository/github/sagesteppe/safeHavens/badge)](https://www.codefactor.io/repository/github/sagesteppe/safeHavens)
[![Project Status: Active - The project has reached a stable, usable
state and is being actively
developed.](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![](https://img.shields.io/badge/doi-10.5281/zenodo.18149377-orange.svg)](https://doi.org/10.5281/zenodo.18149377)
[![](https://codecov.io/gh/sagesteppe/safeHavens/branch/main/graph/badge.svg)](https://app.codecov.io/gh/sagesteppe/safeHavens)

# safeHavens <img src="/man/figures/logo.png" align="right" height="138" />

The goal of this package is to provide germplasm curators with easily
referable spatial data sets to help prioritize field collection efforts.

## Overview

It provides functionality for seven sampling schemes which various
curators are interested in, many of which are likely to outperform
others for certain species or areas. The package also creates species
distribution models, but with the goal of germplasm sampling, rather
than predicting ranges at fine resolutions, or making inference; if you
are interested in this functionality R has several dozen other packages
which are tailored for these purposes.

## Description

This package helps germplasm curators communicate areas of interest to
collection teams for them to collect new material for accession. It
provides seven different sampling approaches for curators to choose from
for each individual taxon they hope to process.

## Installation

`safeHavens` is available only on GitHub. It can be installed using
`remotes` or `devtools`

    install.packages('remotes') 
    remotes::install_github('sagesteppe/safeHavens')

Once installed it can be attached for use like any other package from
GitHub or CRAN

    library(safeHavens)

## Usage

`safeHavens` has only seven user facing functions for generating the
sampling schemes.

### Available Sampling Schemes

The following table shows the nine sampling approaches available in
safeHavens, with their computational complexity (Comp.) and
environmental data complexity5 (Envi.): L = Low, M = Medium, H = High.

| Function | Description | Comp. | Envi. |
|----|----|----|----|
| `PointBasedSample` | Creates points to make grids over area | L | L |
| `EqualAreaSample` | Breaks area into similar size pieces | L | L |
| `OpportunisticSample` | Using PBS with existing records | L | L |
| `IBDBasedSample` | Breaks species range into clusters | H | L |
| `IBRSurface` | Breaks species range into clusters | H | M |
| `PolygonBasedSample` | Using existing ecoregions or STZs | L | H |
| `EnvironmentalBasedSample` | Uses correlations from SDM to sample | H | H |
| `KMedoidsBasedSample` | For rare species with known occurrences | M | M |
| `PosteriorCluster` | Uses posteriors from an SDM to cluster | H | H |

An overview of the functionality in the package is below. An interactive
version, where each function links to its documentation, is on the
[package
website](https://sagesteppe.github.io/safeHavens/articles/FunctionOverview.html).

``` mermaid
%%{init: {'theme':'dark', 'themeVariables': { 
    'primaryTextColor':'#ffffff', 
    'lineColor':'#ffffff',
    'lineWidth':'24px',
    'fontSize':'30px', 
    'fontFamily':'Arial'}}}%%
flowchart LR
A[/Species Occurrence Data/]
B[/Environmental Covariates/]
A --> D(PointBasedSample)
A --> E(EqualAreaSample)
A --> F(OpportunisticSample)
A --> G(IBDBasedSample)
A --> J[elasticSDM]
A --> K[bayesianSDM]
A --> L(KMedoidsBasedSample)
B -.-> L
B --> J
B --> K
D --> N[PrioritizeSample]
E --> N
F --> N
G --> N
B --> H[buildResistanceSurface]
H --> V[populationResistance]
V --> W[IBRSurface]
W -.-> M[PolygonBasedSample]
M --> N
J --> O{PostProcessSDM}
K --> O
O --> P{RescaleRasters}
O --> S{RescaleRasters_bayes}
P --> Q(EnvironmentalBasedSample)
Q --> R[PredictiveProvenance]
Q -.-> M
R -.-> M
S --> T[PosteriorCluster]
T --> U2[projectClustersBayes]
U2 -.-> M
T -.-> M
classDef geoColor fill:#d95f02,color:#FFFFFF
classDef polyColor fill:#66a61e,color:#FFFFFF
classDef envColor fill:#1b9e77,color:#FFFFFF
classDef dataColor fill:#a6761d,color:#FFFFFF
classDef decisionColor fill:#7570b3,color:#FFFFFF
classDef rareColor fill:#e6ab02,color:#FFFFFF
classDef ibrColor fill:#e7298a,color:#FFFFFF
class D,E,F,G geoColor
class M polyColor
class J,K,O,P,S,T,Q,R,U2 envColor
class A,B dataColor
class N decisionColor
class L rareColor
class H,V,W ibrColor
```

### Main functions

The functions which start each workflow, and the related functions
needed to complete it, in the order they are run. Colours match the flow
chart above.

| Function | Usage                                       | Related functions | Vignette |
|----|----|----|----|
| <img src="man/figures/swatch-geo.svg" alt="" /> [`PointBasedSample`](https://sagesteppe.github.io/safeHavens/reference/PointBasedSample.html) | Lays a regular grid of points over the species range and grows a polygon around each one. A fast option which needs only a range map, and suits ranges with simple, continuous shapes. | *Optional:* [`PrioritizeSample`](https://sagesteppe.github.io/safeHavens/reference/PrioritizeSample.html) | [Getting Started](https://sagesteppe.github.io/safeHavens/articles/GettingStarted.html) |
| <img src="man/figures/swatch-geo.svg" alt="" /> [`EqualAreaSample`](https://sagesteppe.github.io/safeHavens/reference/EqualAreaSample.html) | Splits the species range into n polygons of similar size using k-means clustering. Use it when each collection should represent about the same amount of land; needs only a range map. | *Optional:* [`PrioritizeSample`](https://sagesteppe.github.io/safeHavens/reference/PrioritizeSample.html) | [Getting Started](https://sagesteppe.github.io/safeHavens/articles/GettingStarted.html) |
| <img src="man/figures/swatch-geo.svg" alt="" /> [`OpportunisticSample`](https://sagesteppe.github.io/safeHavens/reference/OpportunisticSample.html) | Designs new collection areas around the collections you already hold. Use it to fill the geographic gaps in an existing set of accessions, without starting the sampling scheme over. | *Optional:* [`PrioritizeSample`](https://sagesteppe.github.io/safeHavens/reference/PrioritizeSample.html) | [Getting Started](https://sagesteppe.github.io/safeHavens/articles/GettingStarted.html) |
| <img src="man/figures/swatch-geo.svg" alt="" /> [`IBDBasedSample`](https://sagesteppe.github.io/safeHavens/reference/IBDBasedSample.html) | Clusters the species range by great circle distance, reflecting isolation by distance. Suits patchy or disjunct ranges, where gaps between populations should separate collection areas. | *Optional:* [`PrioritizeSample`](https://sagesteppe.github.io/safeHavens/reference/PrioritizeSample.html) | [Getting Started](https://sagesteppe.github.io/safeHavens/articles/GettingStarted.html) |
| <img src="man/figures/swatch-rare.svg" alt="" /> [`KMedoidsBasedSample`](https://sagesteppe.github.io/safeHavens/reference/KMedoidsBasedSample.html) | Selects and ranks individual populations of a rare species, allowing for uncertain coordinates and missing sites. Accepts a geographic or an environmental distance matrix between sites. | [`greatCircleDistance`](https://sagesteppe.github.io/safeHavens/reference/greatCircleDistance.html) | [Rare Species Sampling Schema](https://sagesteppe.github.io/safeHavens/articles/RareSpecies.html) |
| <img src="man/figures/swatch-ibr.svg" alt="" /> [`IBRSurface`](https://sagesteppe.github.io/safeHavens/reference/IBRSurface.html) | Clusters the species range by the cost of moving across the landscape, e.g. over water or rough terrain. Use it when barriers, rather than distance alone, are likely to limit gene flow. | [`populationResistance`](https://sagesteppe.github.io/safeHavens/reference/populationResistance.html)<br>*Optional:* [`PolygonBasedSample`](https://sagesteppe.github.io/safeHavens/reference/PolygonBasedSample.html), [`PrioritizeSample`](https://sagesteppe.github.io/safeHavens/reference/PrioritizeSample.html) | [Isolation By Resistance](https://sagesteppe.github.io/safeHavens/articles/IsolationByResistance.html) |
| <img src="man/figures/swatch-env.svg" alt="" /> [`elasticSDM`](https://sagesteppe.github.io/safeHavens/reference/elasticSDM.html) | Fits a species distribution model by elastic net regression. Its coefficients weight the environmental variables which are then used to cluster the range into areas of similar habitat. | [`PostProcessSDM`](https://sagesteppe.github.io/safeHavens/reference/PostProcessSDM.html), [`RescaleRasters`](https://sagesteppe.github.io/safeHavens/reference/RescaleRasters.html), [`EnvironmentalBasedSample`](https://sagesteppe.github.io/safeHavens/reference/EnvironmentalBasedSample.html)<br>*Optional:* [`PolygonBasedSample`](https://sagesteppe.github.io/safeHavens/reference/PolygonBasedSample.html), [`PrioritizeSample`](https://sagesteppe.github.io/safeHavens/reference/PrioritizeSample.html) | [Species Distribution Models](https://sagesteppe.github.io/safeHavens/articles/SpeciesDistributionModels.html) |
| <img src="man/figures/swatch-env.svg" alt="" /> [`bayesianSDM`](https://sagesteppe.github.io/safeHavens/reference/bayesianSDM.html) | Fits a Bayesian species distribution model with a spatial effect. Clustering over posterior draws then shows where the environmental clusters are stable, and where they are uncertain. | [`PostProcessSDM`](https://sagesteppe.github.io/safeHavens/reference/PostProcessSDM.html), [`RescaleRasters_bayes`](https://sagesteppe.github.io/safeHavens/reference/RescaleRasters_bayes.html), [`PosteriorCluster`](https://sagesteppe.github.io/safeHavens/reference/PosteriorCluster.html)<br>*Optional:* [`PolygonBasedSample`](https://sagesteppe.github.io/safeHavens/reference/PolygonBasedSample.html), [`PrioritizeSample`](https://sagesteppe.github.io/safeHavens/reference/PrioritizeSample.html) | [Bayesian Approaches](https://sagesteppe.github.io/safeHavens/articles/BayesianApproaches.html) |
| <img src="man/figures/swatch-env.svg" alt="" /> [`projectClusters`](https://sagesteppe.github.io/safeHavens/reference/projectClusters.html) | Predictive provenance: maps the current environmental clusters from the elastic net workflow onto a future climate, flags novel climates, and reports how each cluster shifts in space. | [`elasticSDM`](https://sagesteppe.github.io/safeHavens/reference/elasticSDM.html), [`PostProcessSDM`](https://sagesteppe.github.io/safeHavens/reference/PostProcessSDM.html), [`RescaleRasters`](https://sagesteppe.github.io/safeHavens/reference/RescaleRasters.html), [`EnvironmentalBasedSample`](https://sagesteppe.github.io/safeHavens/reference/EnvironmentalBasedSample.html)<br>*Optional:* [`PolygonBasedSample`](https://sagesteppe.github.io/safeHavens/reference/PolygonBasedSample.html), [`PrioritizeSample`](https://sagesteppe.github.io/safeHavens/reference/PrioritizeSample.html) | [Predictive Provenance](https://sagesteppe.github.io/safeHavens/articles/PredictiveProvenance.html) |
| <img src="man/figures/swatch-env.svg" alt="" /> [`projectClustersBayes`](https://sagesteppe.github.io/safeHavens/reference/projectClustersBayes.html) | Predictive provenance for the Bayesian workflow: maps posterior clusters onto a future climate, flags novel climates, and shows how stable each cluster assignment is across the draws. | [`bayesianSDM`](https://sagesteppe.github.io/safeHavens/reference/bayesianSDM.html), [`PostProcessSDM`](https://sagesteppe.github.io/safeHavens/reference/PostProcessSDM.html), [`RescaleRasters_bayes`](https://sagesteppe.github.io/safeHavens/reference/RescaleRasters_bayes.html), [`PosteriorCluster`](https://sagesteppe.github.io/safeHavens/reference/PosteriorCluster.html)<br>*Optional:* [`PolygonBasedSample`](https://sagesteppe.github.io/safeHavens/reference/PolygonBasedSample.html), [`PrioritizeSample`](https://sagesteppe.github.io/safeHavens/reference/PrioritizeSample.html) | [Bayesian Approaches](https://sagesteppe.github.io/safeHavens/articles/BayesianApproaches.html) |

## Acknowledgements

Edzer Pebesma, and Krzysztof Dyba for help with seamless installations
on Ubuntu, and getting the pkgdown website running.
