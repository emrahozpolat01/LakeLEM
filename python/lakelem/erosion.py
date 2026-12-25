import numpy as np
import pandas as pd
import statsmodels.api as sm


def mineral_density(csv_file, d_b):
    # mineral density (g/cm3) above the dated depth, samples are 1 cm3
    T = pd.read_csv(csv_file, encoding="utf-8-sig")
    # column names are not the same in all files
    depth = pd.to_numeric(T.filter(like="TotalDepth").iloc[:, 0], errors="coerce")
    rho_m = pd.to_numeric(T.filter(like="NewSampleWt").iloc[:, 0], errors="coerce")

    base = (depth - d_b).abs().idxmin()
    rho_m = rho_m[:base + 1]
    return rho_m.mean(), rho_m.std()


def sediment_volume(lake_a, d_b):
    # mean of a box, a cone and a spherical cap (m3)
    h = d_b / 100       # m
    r = np.sqrt(lake_a / np.pi)
    R = (r**2 + h**2) / (2 * h)

    box = lake_a * h
    cone = lake_a * h / 3
    cap = np.pi / 3 * h**2 * (3 * R - h)
    vol = np.array([box, cone, cap])
    return vol.mean(axis=0), vol.std(axis=0, ddof=1)


def erosion_rates(rho, rho_sd, vol, vol_sd, a_b, uncr_ages, basin_a):
    # Eqs. 5-7, g/m2/yr
    Es = rho * 1e6 * vol / a_b / basin_a
    Es_err = Es * np.sqrt((vol_sd / vol)**2 + (uncr_ages / a_b)**2 + (rho_sd / rho)**2)
    return Es, Es_err


def fit_K_D(sumAmsn, sumC, Es, Es_err, Xcoeff):
    # weighted regression of Eq. 8, parameters are in the order C, D, K
    X = np.column_stack([-sumC * Xcoeff, sumAmsn * Xcoeff])
    X = sm.add_constant(X)
    w = 1 / Es_err**2
    return sm.WLS(Es, X, weights=w).fit()


def fit_D(sumC, Es, Es_err, Xcoeff):
    # diffusion only, no intercept
    w = 1 / Es_err**2
    return sm.WLS(Es, -sumC * Xcoeff, weights=w).fit()


def r_squared(mdl):
    # R2 and adjusted R2 as in MATLAB. statsmodels calculates it differently
    # when there is no intercept.
    y = mdl.model.endog
    w = mdl.model.weights
    sst = np.sum(w * (y - np.average(y, weights=w))**2)
    r2 = 1 - mdl.ssr / sst
    adj_r2 = 1 - (1 - r2) * (len(y) - 1) / mdl.df_resid
    return r2, adj_r2
