#!/usr/bin/env python3
"""Model vs. AQS observation diurnal composite validation figure (2 x 4 panels).

Rows: Dallas (winter 2016, RH = 70.8%) and Deer Park (summer 2017, 2.0% H2O).
Cols: O3, NOx, CO, and lumped PAR (ppb).
Observations show the 14-day hourly mean and interquartile range (25th-75th
percentiles) from obs_<label>_cb05.csv; model curves come from
results_fit_<label>.txt.

Writes figs/fig_obs_fit.{pdf,png} and ems_submission/fig_obs_fit.{pdf,png}.
"""
import csv
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.environ.get("ATMOS_DIR", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_DIRS = [os.path.join(ROOT, "figs")]
if os.path.isdir(os.path.join(ROOT, "ems_submission")):
    OUT_DIRS.append(os.path.join(ROOT, "ems_submission"))

plt.rcParams.update({
    "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelsize": 8, "axes.titlesize": 8.5, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 7.2,
    "legend.frameon": False, "pdf.fonttype": 42, "savefig.dpi": 400,
})

SPECIES = [
    ("o3", "O3", r"$\mathrm{O}_3$ (ppb)"),
    ("nox", "NOx", r"$\mathrm{NO}_x$ (ppb)"),
    ("co", "CO", "CO (ppb)"),
    ("par", "PAR", "PAR (ppb)"),
]
SLICES = [
    ("dallas_2016w", "Dallas (Dec 2016, winter)"),
    ("deerpark_2017s", "Deer Park (Jun 2017, summer)"),
]


def read_obs_iqr(label):
    path = os.path.join(ROOT, f"obs_{label}_cb05.csv")
    byhr = {k: {h: [] for h in range(24)} for _, k, _ in SPECIES}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            h = int(r["datetime"][11:13])
            for _, k, _ in SPECIES:
                v = r.get(k)
                if v not in (None, ""):
                    byhr[k][h].append(float(v))
    out = {}
    for col, k, _ in SPECIES:
        mean = np.array([np.mean(byhr[k][h]) if byhr[k][h] else np.nan for h in range(24)])
        q25 = np.array([np.percentile(byhr[k][h], 25) if byhr[k][h] else np.nan for h in range(24)])
        q75 = np.array([np.percentile(byhr[k][h], 75) if byhr[k][h] else np.nan for h in range(24)])
        out[col] = (mean, q25, q75)
    return out


def read_fit_model(label):
    path = os.path.join(ROOT, f"results_fit_{label}.txt")
    mod = {}
    cost = None
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("cost "):
                cost = float(ln.split()[1])
            for col, _, _ in SPECIES:
                if ln.startswith(f"{col}  model "):
                    mod[col] = np.array([float(x) for x in ln.split()[2:]])
    return mod, cost


fig, axes = plt.subplots(2, 4, figsize=(8.8, 4.3), sharex=True)
hours = np.arange(24)
panel_idx = 0

for ri, (label, row_title) in enumerate(SLICES):
    obs = read_obs_iqr(label)
    mod, cost = read_fit_model(label)
    for ci, (col, _, ylab) in enumerate(SPECIES):
        ax = axes[ri, ci]
        omean, q25, q75 = obs[col]
        mval = mod[col]
        ax.fill_between(hours, q25, q75, color="#aec7e8", alpha=0.45,
                        label="Observed IQR (25–75 %)" if (ri == 0 and ci == 0) else None)
        ax.plot(hours, omean, "o-", color="#1f77b4", ms=2.4, lw=1.1,
                label="Observed 14-day mean" if (ri == 0 and ci == 0) else None)
        ax.plot(hours, mval, "-", color="#c0392b", lw=1.6,
                label="Calibrated box model" if (ri == 0 and ci == 0) else None)
        # Correlation & NMB annotation
        ok = ~np.isnan(omean)
        r_corr = np.corrcoef(omean[ok], mval[ok])[0, 1]
        rmse = np.sqrt(np.mean((mval[ok] - omean[ok]) ** 2))
        ax.text(0.97, 0.94, f"r = {r_corr:.2f}\nRMSE = {rmse:.1f}",
                transform=ax.transAxes, ha="right", va="top", fontsize=6.4,
                color="#333333",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.75))
        plab = chr(ord("a") + panel_idx)
        panel_idx += 1
        if ri == 0:
            ax.set_title(f"({plab}) {ylab.split(' ')[0]}", loc="left", fontsize=8.3)
        else:
            ax.set_title(f"({plab})", loc="left", fontsize=8.3)
        ax.set_ylabel(ylab if ci == 0 else "", fontsize=7.6)
        if ci == 0:
            ax.set_ylabel(f"{row_title}\n{ylab}", fontsize=7.6)
        else:
            ax.set_ylabel(ylab, fontsize=7.4)
        ax.set_xticks([0, 6, 12, 18, 23])
        ax.set_xlim(-0.5, 23.5)
        ymin, ymax = ax.get_ylim()
        ax.set_ylim(ymin, ymax + 0.16 * (ymax - ymin))
        ax.grid(alpha=0.3, lw=0.4)
        if ri == 1:
            ax.set_xlabel("Local hour", fontsize=7.6)

handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=7.6,
           frameon=False, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.05, 1, 1))
for d in OUT_DIRS:
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(d, f"fig_obs_fit.{ext}"), dpi=400, bbox_inches="tight")
plt.close(fig)
print("wrote fig_obs_fit.png/.pdf")
