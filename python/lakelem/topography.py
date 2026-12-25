import numpy as np
import topotoolbox as ttb
from astropy.convolution import Tophat2DKernel
from landlab import RasterModelGrid
from landlab.components import FlowAccumulator
from scipy import ndimage


def load_dems(lake_names, data_dir):
    # mask: 1 = lake, 2 = catchment
    dems = []
    masks = []
    for name in lake_names:
        dems.append(ttb.read_tif(f"{data_dir}/{name}_dem.tif"))
        masks.append(ttb.read_tif(f"{data_dir}/{name}_mask.tif").z)
    return dems, masks


def arcslope(z, dx):
    # 3 x 3 window, same as ArcGIS
    gx = ndimage.sobel(z, axis=1) / (8 * dx)
    gy = ndimage.sobel(z, axis=0) / (8 * dx)
    return np.sqrt(gx**2 + gy**2)


def topographic_fields(dem, mask, radius):
    # area (2 methods), slope (3 methods) and curvature of one catchment
    dx = dem.cellsize
    basin = mask == 2

    # smooth the DEM with a disk filter, radius in pixels
    h = Tophat2DKernel(radius, mode="oversample").array
    z = ndimage.correlate(dem.z.astype(float), h / h.sum(), mode="constant")
    dem_f = dem.duplicate_with_new_data(z.astype("float32"))

    # slope
    g8 = dem_f.gradient8().z
    ga = arcslope(z, dx)
    gy, gx = np.gradient(z, dx)
    G = [g8, ga, np.sqrt(gx**2 + gy**2)]

    C = ndimage.laplace(z) / dx**2

    # area by D8
    dem_b = dem_f.duplicate_with_new_data(np.where(basin, dem_f.z, np.nan))
    A8 = ttb.FlowObject(dem_b).flow_accumulation().z * dx**2

    # area by D-infinity, outside of the catchment is 0 m
    grid = RasterModelGrid(z.shape, xy_spacing=dx)
    grid.add_field("topographic__elevation", np.where(basin, z, 0).flatten(), at="node")
    grid.status_at_node[~basin.flatten()] = grid.BC_NODE_IS_FIXED_VALUE
    FlowAccumulator(grid, flow_director="FlowDirectorDINF").run_one_step()
    Adinf = grid.at_node["drainage_area"].reshape(z.shape)

    A = [A8, Adinf]

    # remove outside of the catchment
    for field in A + G + [C]:
        field[~basin] = np.nan
    return A, G, C


def modeled_sums(A, G, C, m, n):
    # A^m*S^n for the 6 combinations of area and slope
    sumAmsn = []
    for area in A:
        for slope in G:
            sumAmsn.append(np.nansum(area**m * slope**n))
    return sumAmsn, np.nansum(C)
