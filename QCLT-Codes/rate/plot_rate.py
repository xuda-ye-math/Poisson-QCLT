"""Contour plots of the rate lambda(K, gamma) and of its lower bound for m = 1, in two panels with the
same levels and colors, each with the curve of the gamma that maximizes the plotted quantity.

Reads lambda_grid.csv, axes.csv and optimal_gamma.csv written by rate.jl, and lambda_lower_grid.csv and
optimal_gamma_lower.csv written by rate_lower.jl (same folder), and writes rate.pdf and rate.png.
Run:  python plot_rate.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DPI = 400

plt.rcParams.update({
    "font.size": 14, "axes.labelsize": 12, "axes.titlesize": 13,
    "legend.fontsize": 11, "xtick.labelsize": 10, "ytick.labelsize": 10,
    "mathtext.fontset": "cm", "font.family": "serif",
})

lam = np.loadtxt(HERE / "lambda_grid.csv", delimiter=",")       # rows: gamma, columns: K
axes = np.loadtxt(HERE / "axes.csv", delimiter=",")
Ks, gammas = axes[0], axes[1]
optimal = np.loadtxt(HERE / "optimal_gamma.csv", delimiter=",")  # K, optimal gamma, lambda
lower = np.loadtxt(HERE / "lambda_lower_grid.csv", delimiter=",")              # rows: gamma, columns: K
optimal_lower = np.loadtxt(HERE / "optimal_gamma_lower.csv", delimiter=",")    # K, optimal gamma, lower bound

LEVELS = np.arange(0.0, 0.2801, 0.02)                           # contour levels of lambda
# from dark blue (small lambda) to light yellow (large lambda); the darkest part of the
# map is left out so that the contour lines and their labels stay readable
CMAP = matplotlib.colors.LinearSegmentedColormap.from_list(
    "dark_to_light_yellow", plt.get_cmap("YlGnBu_r")(np.linspace(0.2, 1.0, 256)))

# one label per second line, placed by hand on the lower branch, away from the frame; level: (K, gamma)
LABELS = {0.04: (2.0, 0.2), 0.08: (2.0, 0.4), 0.12: (2.0, 0.62), 0.16: (2.0, 0.95),
          0.20: (1.5, 1.45), 0.24: (0.4, 1.45)}
LABELS_LOWER = {0.04: (2.0, 0.2), 0.08: (2.0, 0.42), 0.12: (2.0, 0.77), 0.16: (1.0, 0.98)}
# panel: (values on the grid, curve of the optimal gamma, color of the curve, labels, title)
PANELS = [
    (lam, optimal, "#C44E52", LABELS, r"exact rate $\lambda$"),
    (lower, optimal_lower, "#8172B3", LABELS_LOWER, r"lower bound of $\lambda$"),
]

fig, axs = plt.subplots(1, 2, figsize=(8.0, 3.4), sharey=True, constrained_layout=True)
for ax, (values, curve, color, labels, title) in zip(axs, PANELS):
    mesh = ax.contourf(Ks, gammas, values, levels=LEVELS, cmap=CMAP)
    lines = ax.contour(Ks, gammas, values, levels=LEVELS[1:-1], colors="0.15", linewidths=0.6)
    for level, position in labels.items():
        ax.clabel(lines, levels=[level], manual=[position], fmt="%.2f", fontsize=8)
    ax.plot(curve[:, 0], curve[:, 1], color=color, linewidth=1.8, label=r"optimal $\gamma$")
    ax.set_title(title)
    ax.set_xlabel(r"$K$")
    ax.set_xlim(Ks[0], Ks[-1])
    ax.set_ylim(gammas[0], gammas[-1])
    ax.legend(loc="upper right", framealpha=0.85)
axs[0].set_ylabel(r"$\gamma$")
bar = fig.colorbar(mesh, ax=axs)                                # one bar: both panels use LEVELS and CMAP
bar.set_label(r"$\lambda$")
fig.savefig(HERE / "rate.pdf", dpi=DPI)
fig.savefig(HERE / "rate.png", dpi=DPI)
print("written:", HERE / "rate.pdf", "and", HERE / "rate.png")
