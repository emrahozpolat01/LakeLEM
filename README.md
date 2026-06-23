# Enhanced Erosion Across a Transition from Continuous to Discontinuous Permafrost in Alaska

**Özpolat et al. (in review), Earth's Future**

Emrah Özpolat, Eitan Shelef, Mark Abbott, Sam Mark, Umakant Mishra, Nick Wondolowski, Bruce P. Finney

---

## Overview

This repository contains the MATLAB code used to constrain landscape evolution model (LEM) parameters from lake sediment-based erosion rates for the Toolik Lake Cluster (TC), located in continuous permafrost in northern Alaska.

The code fits diffusive (D) and advective (K) erosion parameters by regressing modeled catchment-scale erosion rates against sediment-based erosion rates derived from radiocarbon-dated lake sediment cores.

A companion repository for the Delta Junction Cluster (DJC) is maintained separately.

---

## Study Area

The Toolik Lake Cluster (TC) consists of five lakes (Firstday, Oilpig, Coldday, Chimera, Meli) located north of the Brooks Range (~68.6°N), underlain by continuous permafrost with a mean annual temperature of -8.5°C and tundra vegetation cover.

---

## Repository Contents

| File | Description |
|------|-------------|
| `Toolik_main.m` | Main script — runs full workflow |
| `buildSiteParams_Toolik.m` | Site-specific parameters (depths, ages, file paths) |
| `computeErosionRates.m` | Sediment-based erosion rate calculation |
| `computeTopographicFields.m` | DEM-based topographic metrics |
| `computeModeledSums.m` | Modeled advective and diffusive sum terms |
| `fitErosionModel.m` | Weighted regression to constrain K, D, C |
| `plotResults.m` | Modeled vs. observed erosion rate figures |
| `computeLocalErosionMaps.m` | Pixel-scale local erosion maps |
| `loadDEMsAndBinaries.m` | Loads DEMs and lake/catchment binary masks |
| `*.mat` | DEM and binary mask data for each lake |
| `*_lake_sediment.csv` | LOI sediment core data for each lake |

---

## Requirements

- MATLAB R2021a or later
- [TopoToolbox v2](https://github.com/wschwanghart/topotoolbox)
- Image Processing Toolbox

---

## Usage

1. Set the correct path in `buildSiteParams_Toolik.m`:
```matlab
site_params.csv_dir = '/your/path/to/Toolik/';
```

2. Run `Toolik_main.m` from the Toolik directory.

---

## Data

Lake sediment LOI data are provided as CSV files. Radiocarbon ages are listed in `buildSiteParams_Toolik.m` and in the supplementary materials of the manuscript.

DEM data are derived from ArcticDEM v4.1 (Porter et al., 2023): https://doi.org/10.7910/DVN/3VDC4W

---

## Citation

Özpolat, E., Shelef, E., Abbott, M., Mark, S., Mishra, U., Wondolowski, N., & Finney, B. P. (in review). Enhanced Erosion Across a Transition from Continuous to Discontinuous Permafrost in Alaska. *Earth's Future*.

---

## Funding

This research was supported by NSF Grant No. 1841400 to E. Shelef and M. Abbott. Additional support for E. Özpolat was provided by a GSA Graduate Student Research Grant and the Andrew Slater Memorial Award from the U.S. Permafrost Association.

---

## Contact

Emrah Özpolat — emrahozpolat@pitt.edu, emrhozpolat@gmail.com 
Department of Geology and Environmental Science, University of Pittsburgh
