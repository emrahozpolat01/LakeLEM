# LakeLEM

Constraining landscape evolution model parameters with lake sediment.

**Emrah Özpolat and Eitan Shelef**<br>
Department of Geology and Environmental Science, University of Pittsburgh

MATLAB code for Özpolat et al. (2026), Enhanced erosion across a transition
from continuous to discontinuous permafrost in Alaska, *Earth's Future*, 14,
e2025EF007889. https://doi.org/10.1029/2025EF007889

> LakeLEM was formerly named `alaska-diffusion-advection-erosion-code`, the
> name cited in the paper. The version archived with the paper is v1.0.0:
> https://doi.org/10.5281/zenodo.21120670

## Introduction

As the Arctic warms, areas of continuous permafrost are expected to become
discontinuous. How this change affects erosion is not well known, because the
rates of hillslope (diffusive) and channel (advective) processes remain largely
unquantified in permafrost landscapes.

LakeLEM estimates these rates from lakes. The sediment in a small lake records
how fast its catchment eroded over the last several thousand years. A landscape
evolution model (LEM) gives the erosion or deposition at each pixel of the
catchment from its drainage area, slope and curvature. We sum all pixels to get
the net erosion of the whole catchment, which can be compared directly with the
sediment in the lake. Fitting several neighboring catchments together gives the
soil diffusivity *D* and the channel erodibility *K*. To our knowledge, this is
the first use of lake sediment from multiple adjacent catchments to calibrate a
diffusion-advection model over thousands of years.

We used it to compare 12 lake catchments in two parts of Alaska:

| Folder | Lake cluster | Permafrost | Lakes |
|--------|---------|------------|-------|
| `TC/`  | Toolik, northern Alaska | Continuous | First Day, E5, Cold Day, Chimera, Meli |
| `DJC/` | Delta Junction, interior Alaska | Discontinuous | Brodie, Backdown, Coalmine, Last, Pauls, Rangeview, Little Harding |

*D* is about two to three times higher in the discontinuous permafrost
cluster. *K* is not statistically different from zero in either cluster.

<img src="figures/study_sites.jpg" width="600" alt="Map of the study sites in Alaska">

*Study sites. (a) Permafrost in Alaska (Jorgenson et al., 2008). (b, c) Lakes
and catchments of the Delta Junction cluster. (d) Measuring sediment thickness
in Backdown Lake. (e) Terrain at Coalmine Lake. (f) Lakes and catchments of the
Toolik cluster. (g, h) Lake coring and sediment cores. (i) Terrain at E5 Lake.
Figure 1 of Özpolat et al. (2026),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).*

## Method

The code computes two erosion rates for each lake catchment, one from the lake
sediment and one from the topography, and finds the parameters that make them
agree. Equation numbers are those of the paper.

### 1. Erosion rate from lake sediment

The mass of mineral sediment in the lake, divided by the time it took to
accumulate and by the catchment area (Eqs. 5 and 6):

```math
E_s = \frac{V \rho_s}{\Delta t \cdot A_c}
```

The shape of the sediment body is not known, so *V* is the mean of a box, a cone
and a spherical cap (Eqs. 1 to 3):

```math
V = \frac{1}{3}\left( A_l h + \frac{1}{3} A_l h + \frac{1}{3} \pi h^2 (3R - h) \right)
```

The uncertainty of *E*<sub>s</sub> combines the spread of the three volumes, the
radiocarbon age and the sediment density (Eq. 7).

### 2. Erosion rate from topography

The sum of channel (advective) and hillslope (diffusive) erosion over all
*B* pixels of the catchment (Eq. 8):

```math
E_m = \frac{\rho_c \Delta x^2}{A_c}\left(K \sum_{i=1}^{B} A_i^m \, S_i^n - D \sum_{i=1}^{B} \nabla^2 Z_i\right) + C
```

The exponents are fixed at *m* = 0.45 and *n* = 1. The DEM is smoothed with disk
filters of 5 to 50 m, and each filter is combined with two flow routing methods
(D8, D-infinity) and three slope methods (`gradient8`, `arcslope`, central
difference).

### 3. Fit

*K*, *D* and *C* are found by linear regression of *E*<sub>s</sub> on the two sums, using
all lakes of a cluster and weights of 1/σ², where σ is the uncertainty of *E*<sub>s</sub>.
A second model fits *D* only. The topography is the present one; the code does
not simulate how it changes with time.

### Symbols

| Symbol | Meaning | Unit |
|--------|---------|------|
| *E*<sub>s</sub>, *E*<sub>m</sub> | erosion rate from sediment and from the model | g/m²/yr |
| *V*, *ρ*<sub>s</sub> | volume and mineral density of the lake sediment | m³, g/m³ |
| *h*, *Δt* | thickness and age of the dated sediment | m, yr |
| *A*<sub>l</sub>, *A*<sub>c</sub> | lake area, catchment area without the lake | m² |
| *R* | radius of the sphere of the spherical cap | m |
| *ρ*<sub>c</sub>, *Δx* | soil density, pixel size | g/m³, m |
| *A*, *S*, *∇²Z* | drainage area, slope and curvature of a pixel | m², m/m, 1/m |
| *K* | channel erodibility | m^(1-2m)/yr |
| *D* | soil diffusivity | m²/yr |
| *C* | sources and sinks not in the model | g/m²/yr |

## Requirements

- MATLAB R2022a or later (tested with R2024b on macOS)
- [TopoToolbox v2](https://github.com/wschwanghart/topotoolbox) on the MATLAB path
- Image Processing Toolbox
- Statistics and Machine Learning Toolbox

## Usage

From the repository folder, in MATLAB:

```matlab
compare_clusters                  % both clusters and a figure of K, C and D
run('TC/Toolik_main.m')           % Toolik Cluster only
run('DJC/DeltaJunction_main.m')   % Delta Junction Cluster only
```

Each script takes less than a minute. The data are included and no paths need
editing. Figures open in MATLAB windows and are not saved.

The figures use the 10 m filter radius that the paper applies to both
clusters; the local erosion maps use the best-fit radius (25 m in DJC). In the
plots of modeled against sediment-based rates, vertical bars are the
uncertainty of the sediment-based rate. Horizontal bars are the standard
deviation of the modeled rate over all method combinations and filter radii.

To use another site, copy one of the folders and edit its
`buildSiteParams_*.m` and the lake names in its main script.

## Tests

`runtests('tests')` checks the calculations and compares the results with
Tables 1 and 2 of the paper.

## Reproducing the paper

Full model, geometric sediment volumes, best of the six combinations:

| Cluster | Filter radius | R² (paper / code) | D, m²/yr (paper / code) |
|---------|---------------|-------------------|-------------------------|
| TC  | 5 m  | 0.93 / 0.93 | 0.0072 / 0.0072 |
| TC  | 10 m | 0.91 / 0.91 | 0.0073 / 0.0073 |
| DJC | 10 m | 0.75 / 0.75 | 0.0202 / 0.0202 |
| DJC | 20 m | 0.77 / 0.77 | 0.0235 / 0.0236 |

## Repository contents

| Path | Description |
|------|-------------|
| `compare_clusters.m` | Runs both clusters and compares the parameters |
| `TC/Toolik_main.m`, `DJC/DeltaJunction_main.m` | Main scripts |
| `TC/buildSiteParams_Toolik.m`, `DJC/buildSiteParams_DeltaJunction.m` | Core depths, ages, densities |
| `*_frame.mat`, `*_binary.mat` | DEMs and lake/catchment masks |
| `*_lake_sediment.csv` | Loss-on-ignition data from the cores |
| `src/loadDEMsAndBinaries.m` | Loads DEMs and masks |
| `src/computeTopographicFields.m` | Drainage area, slope, curvature |
| `src/computeModeledSums.m`, `src/getModeledSumAmsnC.m` | Catchment sums of the model terms |
| `src/computeErosionRates.m` | Erosion rates from sediment cores |
| `src/fitErosionModel.m`, `src/fitErosionModel_Donly.m` | Weighted regressions |
| `src/plotResults.m`, `src/plotResults_Donly.m`, `src/plotModelVsObserved.m` | Figures of one cluster |
| `src/plotClusterComparison.m` | Figure that compares the clusters |
| `src/newFigure.m` | Common figure style |
| `src/computeLocalErosionMaps.m` | Pixel-scale erosion maps |
| `tests/` | Automated tests |

## Data

- Radiocarbon ages and sediment data: Arctic Data Center,
  https://doi.org/10.18739/A2V11VN6D
- DEMs: derived from ArcticDEM v4.1 (Porter et al., 2023),
  https://doi.org/10.7910/DVN/3VDC4W

## Citation

Özpolat, E., Shelef, E., Abbott, M., Mark, S., Mishra, U., Wondolowski, N., &
Finney, B. P. (2026). Enhanced erosion across a transition from continuous to
discontinuous permafrost in Alaska. *Earth's Future*, 14, e2025EF007889.
https://doi.org/10.1029/2025EF007889

Özpolat, E., & Shelef, E. (2026). LakeLEM (formerly
alaska-diffusion-advection-erosion-code) [Software]. Zenodo.
https://doi.org/10.5281/zenodo.21120669

## License

The code is released under the [MIT License](LICENSE). The study site figure is
from the paper (CC BY 4.0). Please cite the paper and the data sources above
when you use the data files.

## Funding

NSF Grant No. 1841400 to E. Shelef and M. Abbott. Additional support for
E. Özpolat came from a GSA Graduate Student Research Grant.

## Contact

Emrah Özpolat, emrahozpolat@pitt.edu
Department of Geology and Environmental Science, University of Pittsburgh
