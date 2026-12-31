# Function overview

The diagram below shows how the functions in `safeHavens` connect, from
input data to a final set of prioritized collection sites. **Click any
function to open its documentation.**

``` mermaid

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
classDef geoColor fill:#d95f02,color:#FFFFFF,stroke:#333
classDef polyColor fill:#66a61e,color:#FFFFFF,stroke:#333
classDef envColor fill:#1b9e77,color:#FFFFFF,stroke:#333
classDef dataColor fill:#a6761d,color:#FFFFFF,stroke:#333
classDef decisionColor fill:#7570b3,color:#FFFFFF,stroke:#333
classDef rareColor fill:#e6ab02,color:#FFFFFF,stroke:#333
classDef ibrColor fill:#e7298a,color:#FFFFFF,stroke:#333
class D,E,F,G geoColor
class M polyColor
class J,K,O,P,S,T,Q,R,U2 envColor
class A,B dataColor
class N decisionColor
class L rareColor
class H,V,W ibrColor
click D "../reference/PointBasedSample.html" "PointBasedSample"
click E "../reference/EqualAreaSample.html" "EqualAreaSample"
click F "../reference/OpportunisticSample.html" "OpportunisticSample"
click G "../reference/IBDBasedSample.html" "IBDBasedSample"
click J "../reference/elasticSDM.html" "elasticSDM"
click K "../reference/bayesianSDM.html" "bayesianSDM"
click L "../reference/KMedoidsBasedSample.html" "KMedoidsBasedSample"
click N "../reference/PrioritizeSample.html" "PrioritizeSample"
click H "../reference/buildResistanceSurface.html" "buildResistanceSurface"
click V "../reference/populationResistance.html" "populationResistance"
click W "../reference/IBRSurface.html" "IBRSurface"
click M "../reference/PolygonBasedSample.html" "PolygonBasedSample"
click O "../reference/PostProcessSDM.html" "PostProcessSDM"
click P "../reference/RescaleRasters.html" "RescaleRasters"
click S "../reference/RescaleRasters_bayes.html" "RescaleRasters_bayes"
click Q "../reference/EnvironmentalBasedSample.html" "EnvironmentalBasedSample"
click R "PredictiveProvenance.html" "Predictive provenance article"
click T "../reference/PosteriorCluster.html" "PosteriorCluster"
click U2 "../reference/projectClustersBayes.html" "projectClustersBayes"
```

## Main functions

The functions which start each workflow, and the others needed to
complete it. Function names link to their documentation.

[TABLE]

## Reading the diagram

**Colours** group functions by sampling approach:

| Colour | Group | Functions |
|----|----|----|
|  | Input data | Species occurrences, environmental covariates |
|  | Geographic sampling | `PointBasedSample`, `EqualAreaSample`, `OpportunisticSample`, `IBDBasedSample` |
|  | Isolation by resistance | `buildResistanceSurface`, `populationResistance`, `IBRSurface` |
|  | Environmental / SDM based | `elasticSDM`, `bayesianSDM`, `PostProcessSDM`, `RescaleRasters`, `RescaleRasters_bayes`, `EnvironmentalBasedSample`, `PosteriorCluster`, `projectClustersBayes`, predictive provenance |
|  | Polygon based | `PolygonBasedSample` |
|  | Rare species | `KMedoidsBasedSample` |
|  | Prioritization | `PrioritizeSample` |

**Shapes** show what kind of step each node is:

- *Slanted boxes* are input data.
- *Rounded boxes* are sampling functions that return a sampling design
  directly.
- *Rectangles* are preparation, modelling or prioritization steps.
- *Diamonds* are post-processing steps applied to model output.

**Arrows**: a solid arrow means the output feeds directly into the next
step. A dashed arrow means the connection is optional. For example,
clusters from `IBRSurface` or `PosteriorCluster` *can* be used as the
polygons for `PolygonBasedSample`, but they don’t have to be.

## Where to go next

- [Getting
  started](https://sagesteppe.github.io/safeHavens/articles/GettingStarted.md)
  walks through the basic sampling schemes.
- [Species distribution
  models](https://sagesteppe.github.io/safeHavens/articles/SpeciesDistributionModels.md)
  covers the green SDM branch.
- [Isolation by
  resistance](https://sagesteppe.github.io/safeHavens/articles/IsolationByResistance.md)
  covers the pink branch.
- [Rare
  species](https://sagesteppe.github.io/safeHavens/articles/RareSpecies.md)
  covers `KMedoidsBasedSample` for species with few known populations.
