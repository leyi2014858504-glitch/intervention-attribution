#!/usr/bin/env python3
"""EKMA ozone isopleth figure (3 panels, exact KPP/CB05 hourly MDA8).

Reads _kppwork/ekma_grids.npz (produced by _gen_ekma_grids.py) and exact
anchor/corner values from n16_vh_*_m8.csv.

Panels:
  (a) Synthetic meteorological/dilution setting with r_sat and r_lim1 baselines
      and finite all-NOx-off / all-VOC-off transition vectors.
  (b) Dallas 2016 winter setting (RH = 70.8%) with the anchored baseline and
      finite all-NOx-off jump crossing the ozone ridgeline.
  (c) Deer Park 2017 summer setting (2.0% H2O) with the anchored baseline deep
      on the NOx-limited side.

Writes figs/fig_ekma.{pdf,png} and ems_submission/fig_ekma.{pdf,png}.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

W = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get("ATMOS_DIR", os.path.dirname(W))
OUT_DIRS = [os.path.join(ROOT, "figs")]
if os.path.isdir(os.path.join(ROOT, "ems_submission")):
    OUT_DIRS.append(os.path.join(ROOT, "ems_submission"))

plt.rcParams.update({
    "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelsize": 8, "axes.titlesize": 8.4, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 6.8,
    "legend.frameon": False, "pdf.fonttype": 42, "savefig.dpi": 400,
})


def ridge_curve(voc, nox, Z):
    """For each VOC column (VOC > 0), locate the photochemical ridgeline: the
    first interior local maximum in NOx as NOx increases from zero."""
    rv, rn = [], []
    for j in range(1, len(voc)):
        col = Z[:, j]
        # Find first interior local maximum (or fall back to global interior argmax)
        i = None
        for k in range(1, len(nox) - 1):
            if col[k] >= col[k - 1] and col[k] > col[k + 1]:
                i = k
                break
        if i is None:
            k = int(np.argmax(col))
            if 0 < k < len(nox) - 1:
                i = k
        if i is not None:
            x0, x1, x2 = nox[i - 1], nox[i], nox[i + 1]
            y0, y1, y2 = col[i - 1], col[i], col[i + 1]
            denom = (x0 - x1) * (x0 - x2) * (x1 - x2)
            A = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / denom
            B = (x2**2 * (y0 - y1) + x1**2 * (y2 - y0) + x0**2 * (y1 - y2)) / denom
            xpk = np.clip(-B / (2 * A), x0, x2) if A < 0 else x1
            rv.append(voc[j])
            rn.append(xpk)
    return np.array(rv), np.array(rn)


z = np.load(os.path.join(W, "ekma_grids.npz"))
syn_voc, syn_nox, Z_syn = z["syn_voc"], z["syn_nox"], z["Z_syn"]
dal_voc, dal_nox, Z_dal = z["dal_voc"], z["dal_nox"], z["Z_dal"]
dp_voc, dp_nox, Z_dp = z["dp_voc"], z["dp_nox"], z["Z_dp"]

fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.25))

panels = [
    (
        axes[0], syn_voc, syn_nox, Z_syn,
        "(a) Synthetic scenarios",
        np.arange(15, 115, 10),
        [
            (12.0, 16.0, "r_sat", "#c0392b", (1.2, 1.0)),
            (18.0, 8.0, "r_lim1", "#1f77b4", (0.8, 1.3)),
        ],
    ),
    (
        axes[1], dal_voc, dal_nox, Z_dal,
        "(b) Dallas (winter 2016, RH = 70.8%)",
        np.arange(18, 56, 3),
        [
            (0.50, 2.7312, "Dallas", "#c0392b", (0.7, 0.35)),
        ],
    ),
    (
        axes[2], dp_voc, dp_nox, Z_dp,
        "(c) Deer Park (summer 2017)",
        np.arange(20, 62, 4),
        [
            (4.2406, 0.50, "Deer Park", "#1f77b4", (0.8, 0.45)),
        ],
    ),
]

for pi, (ax, voc, nox, Z, title, levels, pts) in enumerate(panels):
    VV, NN = np.meshgrid(voc, nox)
    cf = ax.contourf(VV, NN, Z, levels=levels, cmap="YlGnBu", extend="both", alpha=0.88)
    cs = ax.contour(VV, NN, Z, levels=levels[::2], colors="#2c3e50", linewidths=0.55, alpha=0.75)
    ax.clabel(cs, inline=True, fontsize=6.2, fmt="%.0f", inline_spacing=2)

    rv, rn = ridge_curve(voc, nox, Z)
    if len(rv) >= 2:
        ax.plot(rv, rn, "--", color="#111111", lw=1.25,
                label="Ridgeline" if pi == 0 else None, zorder=4)

    for (vx, ny, name, col, (dx, dy)) in pts:
        ax.plot(vx, ny, marker="o", ms=6.2, mfc=col, mec="white", mew=1.1, zorder=6)
        ax.annotate(
            name, xy=(vx, ny), xytext=(vx + dx, ny + dy),
            fontsize=7.3, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.78),
            zorder=7,
        )
        # Finite all-NOx-off transition vector (to NOx=0)
        ax.annotate(
            "", xy=(vx, 0.0), xytext=(vx, ny),
            arrowprops=dict(arrowstyle="-|>", color=col, lw=1.2, ls="-", shrinkA=4, shrinkB=2),
            zorder=5,
        )
        # Finite all-VOC-off transition vector (to VOC=0) if VOC > 0.4
        if vx > 0.35:
            ax.annotate(
                "", xy=(0.0, ny), xytext=(vx, ny),
                arrowprops=dict(arrowstyle="-|>", color=col, lw=0.95, ls=":", shrinkA=4, shrinkB=2),
                zorder=5,
            )

    ax.set_title(title, loc="left")
    ax.set_xlabel(r"Anthropogenic VOC emission ($\mathrm{ppb\,h^{-1}}$)")
    if pi == 0:
        ax.set_ylabel(r"Anthropogenic $\mathrm{NO}_x$ emission ($\mathrm{ppb\,h^{-1}}$)")
    ax.set_xlim(voc[0], voc[-1])
    ax.set_ylim(nox[0], nox[-1])
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    cbar = fig.colorbar(cf, ax=ax, fraction=0.046, pad=0.03)
    cbar.ax.tick_params(labelsize=6.4)
    if pi == 2:
        cbar.set_label("Hourly MDA8 $\\mathrm{O}_3$ (ppb)", fontsize=7.2)

from matplotlib.lines import Line2D
handles = [
    Line2D([], [], color="#111111", ls="--", lw=1.25, label="Ozone ridgeline"),
    Line2D([], [], color="#555555", ls="-", lw=1.2, marker="v", ms=4, label=r"All-$\mathrm{NO}_x$-off jump"),
    Line2D([], [], color="#555555", ls=":", lw=1.0, marker="<", ms=4, label="All-VOC-off jump"),
]
fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=7.3,
           frameon=False, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.055, 1, 1))

for d in OUT_DIRS:
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(d, f"fig_ekma.{ext}"), dpi=400, bbox_inches="tight")
plt.close(fig)
print("wrote fig_ekma.png/.pdf")
