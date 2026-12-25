# LakeLEM

Constraining landscape evolution model parameters with lake sediment.

MATLAB code for Özpolat et al. (2026), Enhanced erosion across a transition
from continuous to discontinuous permafrost in Alaska, *Earth's Future*, 14,
e2025EF007889. https://doi.org/10.1029/2025EF007889

> LakeLEM was formerly named `alaska-diffusion-advection-erosion-code`, the
> name cited in the paper. The version archived with the paper is v1.0.0:
> https://doi.org/10.5281/zenodo.21120670

The code constrains the parameters of a landscape evolution model (LEM) with
erosion rates measured from lake sediment. It covers two lake clusters:

| Folder | Cluster | Permafrost | Lakes |
|--------|---------|------------|-------|
| `TC/`  | Toolik, northern Alaska | Continuous | Firstday, E5, Coldday, Chimera, Meli |
| `DJC/` | Delta Junction, interior Alaska | Discontinuous | Brodie, Backdown, Coalmine, Last, Pauls, Rangeview, Little Harding |

**Main result:** the soil diffusivity *D* is about 2.1 to 3.0 times higher in
the discontinuous permafrost cluster. *K* and *C* are not statistically
different from zero in either cluster.

![K, C, and D in the two lake clusters](figures/cluster_comparison.png)

*Model parameters for the Delta Junction (DJC, discontinuous permafrost) and
Toolik (TC, continuous permafrost) clusters at a 10 m filter radius. Error bars
are 90 % confidence intervals. Run `compare_clusters.m` to draw this figure.*

## Model

For each lake catchment, the modeled erosion rate (Eq. 8 of the paper) is

$$E_m = \frac{\rho_c\,dx^2}{A_b}\left(K \sum A^m S^n - D \sum \nabla^2 z\right) + C$$

| Symbol | Meaning | Unit |
|--------|---------|------|
| *A*, *S* | drainage area and slope of each pixel | m², m/m |
| ∇²*z* | curvature of each pixel | 1/m |
| *A_b*, *dx* | catchment area (without the lake), pixel size | m², m |
| ρ_c | soil density | g/m³ |
| *K* | channel erodibility | m^(1-2m)/yr |
| *D* | soil diffusivity | m²/yr |
| *C* | intercept | g/m²/yr |

The exponents are fixed at *m* = 0.45 and *n* = 1.

1. The DEM is smoothed with disk filters of 1 to 10 pixels (5 to 50 m).
2. Six combinations of flow routing (D8, D-infinity) and slope (`gradient8`,
   `arcslope`, central difference) are computed for each filter radius.
3. Observed erosion rates come from sediment thickness, mineral density, and
   radiocarbon ages of the lake cores.
4. *K*, *D*, and *C* are fitted for each combination by linear regression
   weighted by the inverse variance of the observed rates. A second model fits
   *D* only.

The code fits parameters to present-day topography. It does not simulate how
the topography changes with time.

## Requirements

- MATLAB R2022a or later (tested with R2024b on macOS)
- [TopoToolbox v2](https://github.com/wschwanghart/topotoolbox) on the MATLAB path
- Image Processing Toolbox
- Statistics and Machine Learning Toolbox

## Usage

From the repository folder, in MATLAB:

```matlab
compare_clusters                  % both clusters and the figure above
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

```matlab
results = runtests('tests')
```

- `test_units.m` checks the calculations on synthetic data with known answers.
- `test_published_results.m` runs both main scripts and compares the fits with
  Tables 1 and 2 of the paper. It is skipped if TopoToolbox is not installed.

## Reproducing the paper

Full model, geometric sediment volumes, best of the six combinations:

| Cluster | Filter radius | R² (paper / code) | D, m²/yr (paper / code) |
|---------|---------------|-------------------|-------------------------|
| TC  | 5 m  | 0.93 / 0.93 | 0.0072 / 0.0072 |
| TC  | 10 m | 0.91 / 0.91 | 0.0073 / 0.0073 |
| DJC | 10 m | 0.75 / 0.75 | 0.0202 / 0.0202 |
| DJC | 20 m | 0.77 / 0.77 | 0.0235 / 0.0236 |

### Notes on the data

- **Backdown Lake.** The code reads `Backdown_lake_sediment_published.csv`,
  the mineral weights used in the paper. They cover 88 to 245 cm and were
  measured after ignition at 1000 °C. `Backdown_lake_sediment.csv` holds the
  full record from 2 cm, with weights after 550 °C, as in the other DJC files that
  list raw weights. To use it, change the file name in `DJC/buildSiteParams_DeltaJunction.m`. The erosion
  rate of the lake then drops from 40.2 to 36.7 g/m²/yr and *D* in DJC by
  about 2 %, well within its uncertainty.
- **Probing-based volumes.** The paper also reports results with sediment
  volumes from lake probing. This repository contains only the geometric
  volumes.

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
alaska-diffusion-advection-erosion-code) [Software]. Zenodo. https://doi.org/10.5281/zenodo.21120669

## License

The code is released under the [MIT License](LICENSE). Please cite the paper
and the data sources above when you use the data files.

## Funding

NSF Grant No. 1841400 to E. Shelef and M. Abbott. Additional support for
E. Özpolat came from a GSA Graduate Student Research Grant.

## Contact

Emrah Özpolat, emrahozpolat@pitt.edu
Department of Geology and Environmental Science, University of Pittsburgh
