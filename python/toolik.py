"""LakeLEM: Toolik lake cluster (TC), continuous permafrost
Emrah Özpolat and Eitan Shelef

Constrains K and D of the erosion model (Eq. 8 of Özpolat et al., 2026, Earth's
Future) with erosion rates from lake sediment.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from lakelem.erosion import (erosion_rates, fit_D, fit_K_D, mineral_density, r_squared,
                             sediment_volume)
from lakelem.plots import plot_erosion_maps, plot_model_vs_sediment
from lakelem.topography import load_dems, modeled_sums, topographic_fields

data_dir = Path(__file__).parents[1] / "TC"

lake_names = ["Firstday", "E5", "Coldday", "Chimera", "Meli"]           # file names
lake_labels = ["First Day", "E5", "Cold Day", "Chimera", "Meli"]        # for figures
csv_names = [name + "_lake_sediment" for name in lake_names]

radius_m = np.arange(1, 11)     # filter radii in pixels (1 pixel = 5 m)
m, n = 0.45, 1

#%% Core data

d_b = np.array([70, 31, 111, 47, 126])                  # dated depth (cm)
a_b = np.array([7839, 6966, 6345, 5917, 7540])          # calibrated C14 age at d_b (yr BP)
uncr_ages = np.array([20, 25, 40, 20, 50])              # age uncertainty (yr)
rho_soil = 1.76                                         # soil density (g/cm3)

#%% Lake and catchment area

dems, masks = load_dems(lake_names, data_dir)
dx = dems[0].cellsize       # 5 m
lake_a = np.array([np.sum(mask == 1) for mask in masks]) * dx**2
basin_a = np.array([np.sum(mask == 2) for mask in masks]) * dx**2

#%% Erosion rates from the sediment

rho = np.zeros(len(lake_names))
rho_sd = np.zeros(len(lake_names))
for i, name in enumerate(csv_names):
    rho[i], rho_sd[i] = mineral_density(data_dir / f"{name}.csv", d_b[i])

vol, vol_sd = sediment_volume(lake_a, d_b)
Es, Es_err = erosion_rates(rho, rho_sd, vol, vol_sd, a_b, uncr_ages, basin_a)

print("Toolik")
for i, name in enumerate(lake_labels):
    print(f"  {name:15s} {Es[i]:6.2f} +- {Es_err[i]:.2f} g/m2/yr")

#%% Sums of A^m*S^n and curvature for each lake and filter radius

sumAmsn = np.zeros((len(lake_names), len(radius_m), 6))
sumC = np.zeros((len(lake_names), len(radius_m)))
for i in range(len(lake_names)):
    for j, radius in enumerate(radius_m):
        A, G, C = topographic_fields(dems[i], masks[i], radius)
        sumAmsn[i, j], sumC[i, j] = modeled_sums(A, G, C, m, n)

#%% Fit K, D and C for the 6 methods (k) and all filter radii (j)

Xcoeff = rho_soil * 1e6 * dx**2 / basin_a       # sums to g/m2/yr

fits = {}
R2 = np.zeros((6, len(radius_m)))
Em = np.zeros((6, len(radius_m), len(lake_names)))      # modeled erosion rates
for k in range(6):
    for j in range(len(radius_m)):
        fits[k, j] = fit_K_D(sumAmsn[:, j, k], sumC[:, j], Es, Es_err, Xcoeff)
        R2[k, j] = r_squared(fits[k, j])[0]
        Em[k, j] = fits[k, j].fittedvalues

# diffusion only
fits_D = {}
Em_D = np.zeros((len(radius_m), len(lake_names)))
for j in range(len(radius_m)):
    fits_D[j] = fit_D(sumC[:, j], Es, Es_err, Xcoeff)
    Em_D[j] = fits_D[j].fittedvalues

# std of the modeled rates over all methods and radii
Em_sd = Em.std(axis=(0, 1), ddof=1)
Em_D_sd = Em_D.std(axis=0, ddof=1)

k_best, j_best = np.unravel_index(R2.argmax(), R2.shape)
print(f"  best fit: method {k_best + 1}, {radius_m[j_best] * dx:g} m filter, R2 = {R2.max():.2f}")

#%% Figures

# 10 m filter radius, used in the paper to compare the two clusters
j_plot = 1
k_plot = R2[:, j_plot].argmax()
mdl = fits[k_plot, j_plot]
mdl_D = fits_D[j_plot]

plot_model_vs_sediment(mdl, Em_sd, Es, Es_err, lake_labels,
                       "Toolik, full model, 10 m filter radius")
plot_model_vs_sediment(mdl_D, Em_D_sd, Es, Es_err, lake_labels,
                       "Toolik, diffusion only, 10 m filter radius")

# local erosion with the best fit
C0, D, K = fits[k_best, j_best].params
E_maps = []
for i in range(len(lake_names)):
    A, G, C = topographic_fields(dems[i], masks[i], radius_m[j_best])
    area = A[k_best // 3]
    slope = G[k_best % 3]
    E = K * area**m * slope**n - D * C      # m/yr
    E_maps.append(E * 1000)                 # mm/yr
plot_erosion_maps(E_maps, masks, dx, lake_labels,
                  f"Toolik, {radius_m[j_best] * dx:g} m filter radius")

if __name__ == "__main__":
    plt.show()
