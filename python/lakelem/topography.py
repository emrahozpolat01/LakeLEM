import numpy as np
import rasterio
from scipy import ndimage

from .flow import area_d8, area_dinf


def load_dems(lake_names, data_dir):
    # mask: 1 = lake, 2 = catchment
    dems = []
    masks = []
    for name in lake_names:
        with rasterio.open(f"{data_dir}/{name}_dem.tif") as f:
            dems.append(f.read(1))
            dx = f.transform.a      # pixel size (m)
        with rasterio.open(f"{data_dir}/{name}_mask.tif") as f:
            masks.append(f.read(1))
    return dems, masks, dx


def disk_filter(z, radius):
    # mean filter with a circular window, radius in pixels
    # split each pixel in 101 x 101 to find how much of it is in the circle
    n = 101
    size = 2 * radius + 1
    x = (np.arange(size * n) + 0.5) / n - size / 2
    circle = x[:, None]**2 + x**2 <= radius**2
    h = circle.reshape(size, n, size, n).mean(axis=(1, 3))
    h = h / h.sum()

    zf = ndimage.correlate(z.astype(float), h, mode="constant")
    # single precision like the DEM, otherwise flat areas are not flat
    return zf.astype("float32").astype(float)


def gradient8(z, dx):
    # slope to the lowest neighbor
    straight = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]])
    diagonal = np.array([[1, 0, 1], [0, 1, 0], [1, 0, 1]])
    g1 = (z - ndimage.minimum_filter(z, footprint=straight)) / dx
    g2 = (z - ndimage.minimum_filter(z, footprint=diagonal)) / (dx * np.sqrt(2))
    return np.maximum(g1, g2)


def arcslope(z, dx):
    # 3 x 3 window, same as ArcGIS
    gx = ndimage.sobel(z, axis=1) / (8 * dx)
    gy = ndimage.sobel(z, axis=0) / (8 * dx)
    return np.sqrt(gx**2 + gy**2)


def gradient(z, dx):
    # central differences
    gy, gx = np.gradient(z, dx)
    return np.sqrt(gx**2 + gy**2)


def curvature(z, dx):
    return ndimage.laplace(z) / dx**2


def topographic_fields(dem, mask, dx, radius):
    # area (2 methods), slope (3 methods) and curvature of one catchment
    z = disk_filter(dem, radius)
    basin = mask == 2

    A = [area_d8(z, basin) * dx**2, area_dinf(z, basin) * dx**2]
    G = [gradient8(z, dx), arcslope(z, dx), gradient(z, dx)]
    C = curvature(z, dx)

    # remove outside of the catchment
    for grid in A + G + [C]:
        grid[~basin] = np.nan
    return A, G, C


def modeled_sums(A, G, C, m, n):
    # A^m*S^n for the 6 combinations of area and slope
    sumAmsn = []
    for area in A:
        for slope in G:
            sumAmsn.append(np.nansum(area**m * slope**n))
    return sumAmsn, np.nansum(C)
