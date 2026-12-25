import matplotlib.pyplot as plt
import numpy as np
import statsmodels.api as sm

from .erosion import r_squared

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]
plt.rcParams["font.size"] = 8
plt.rcParams["axes.titlesize"] = 8
plt.rcParams["axes.linewidth"] = 0.6
plt.rcParams["axes.spines.top"] = False
plt.rcParams["axes.spines.right"] = False
plt.rcParams["figure.dpi"] = 130
plt.rcParams["figure.constrained_layout.use"] = True

COLORS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9", "#F0E442"]
MARKERS = ["o", "s", "^", "D", "v", "<", "*"]
CM = 1 / 2.54


def plot_model_vs_sediment(mdl, Em_sd, Es, Es_err, lake_labels, title):
    Em = mdl.fittedvalues
    xmax = 1.05 * max(Em + Em_sd)
    ymax = 1.05 * max(Es + Es_err)

    # regression line and 90% confidence band
    line = sm.WLS(Es, sm.add_constant(Em), weights=1 / Es_err**2).fit()
    x = np.linspace(0, xmax, 200)
    pred = line.get_prediction(sm.add_constant(x))
    low, high = pred.conf_int(alpha=0.1).T

    fig, ax = plt.subplots(figsize=(12 * CM, 8 * CM))
    for i, name in enumerate(lake_labels):
        ax.scatter(Em[i], Es[i], 34, color=COLORS[i], marker=MARKERS[i],
                   edgecolor="k", linewidth=0.6, zorder=3, label=name)
    ax.errorbar(Em, Es, Es_err, Em_sd, fmt="none", ecolor="0.35", elinewidth=0.7)
    ax.plot(x, pred.predicted_mean, "k", lw=1, label="Regression")
    ax.fill_between(x, low, high, color="0.91", lw=0, label="90% CI")
    ax.plot([0, xmax], [0, xmax], "--", color="0.6", lw=1, label="1:1")

    _, adj_r2 = r_squared(mdl)
    ax.text(0.04, 0.88, f"Adj. $R^2$ = {adj_r2:.2f}\n$P$ = {mdl.f_pvalue:.3f}",
            transform=ax.transAxes)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)
    ax.set_box_aspect(1)
    ax.set_xlabel("Modeled erosion rate, $E_m$ (g m$^{-2}$ yr$^{-1}$)")
    ax.set_ylabel("Sediment-based erosion rate, $E_s$ (g m$^{-2}$ yr$^{-1}$)")
    ax.set_title(title)
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)


def plot_erosion_maps(E_maps, masks, dx, lake_labels, title):
    # same color scale for all lakes
    lim = 0
    for E in E_maps:
        lim = max(lim, np.nanpercentile(abs(E), 98))

    nrow = int(np.ceil(len(E_maps) / 4))
    fig, axes = plt.subplots(nrow, 4, figsize=(18 * CM, (5.2 * nrow + 1) * CM))
    for ax in axes.flat:
        ax.axis("off")

    for i, (E, mask) in enumerate(zip(E_maps, masks)):
        ax = axes.flat[i]
        lake = np.where(mask == 1, 1, np.nan)
        ax.imshow(lake, cmap="Greys", vmin=0, vmax=3.5)
        im = ax.imshow(E, cmap="RdBu_r", vmin=-lim, vmax=lim)

        # zoom to the catchment and add a scale bar
        rows, cols = np.nonzero(mask)
        left, right, top, bottom = cols.min(), cols.max(), rows.min(), rows.max()
        height = bottom - top
        ax.set_xlim(left - 1, right + 1)
        ax.set_ylim(bottom + 0.2 * height, top - 1)
        bar = 100
        while 2 * bar < 0.45 * (right - left) * dx:
            bar = 2 * bar
        y = bottom + 0.06 * height
        ax.plot([left, left + bar / dx], [y, y], "k", lw=1.5)
        ax.text(left + bar / dx / 2, y + 0.03 * height, f"{bar} m", ha="center", va="top")
        ax.set_title(f"{'abcdefgh'[i]}   {lake_labels[i]}")

    fig.colorbar(im, ax=axes, location="bottom", shrink=0.8, aspect=40, extend="both",
                 label="Local erosion rate (mm yr$^{-1}$), negative = deposition. Lakes in gray.")
    fig.suptitle(title, fontsize=8)


def plot_comparison(fits, fits_D, labels):
    # K, C and D with 90% confidence intervals, like Fig. 3a of the paper
    colors = ["#D55E00", "#0072B2"]
    fig, axes = plt.subplots(1, 4, figsize=(18 * CM, 6 * CM))
    for s in range(len(labels)):
        C, D, K = fits[s].params
        C_ci, D_ci, K_ci = fits[s].conf_int(alpha=0.1)
        D_only = fits_D[s].params[0]
        D_only_ci = fits_D[s].conf_int(alpha=0.1)[0]

        values = [K * 1e6, C, D, D_only]
        ranges = [K_ci * 1e6, C_ci, D_ci, D_only_ci]
        for ax, value, ci in zip(axes, values, ranges):
            ax.plot([s, s], ci, color=colors[s], lw=1.2)
            ax.plot(s, value, "o", color=colors[s])

    ylabels = ["$K$ (10$^{-6}$ m$^{1-2m}$ yr$^{-1}$)", "$C$ (g m$^{-2}$ yr$^{-1}$)",
               "$D$ (m$^2$ yr$^{-1}$)", "$D$ (m$^2$ yr$^{-1}$)"]
    titles = ["a   Full model", "b   Full model", "c   Full model", "d   Diffusion only"]
    for ax, ylabel, title in zip(axes, ylabels, titles):
        ax.axhline(0, color="0.6", lw=0.6)
        ax.set_xticks(range(len(labels)), labels)
        ax.set_xlim(-0.5, len(labels) - 0.5)
        ax.set_ylabel(ylabel)
        ax.set_title(title)
    axes[3].set_ylim(axes[2].get_ylim())     # same scale for both D
