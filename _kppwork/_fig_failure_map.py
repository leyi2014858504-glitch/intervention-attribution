#!/usr/bin/env python3
"""Dallas local-error failure map (Section 3.3 main figure, upgrading SI Table S1).

3 panels for Dallas 2016 winter under hourly MDA8 (all 65,535 coalitions):
  (a) Sign-error rate (%) stratified by membership of dominant (NOx 12-15 h)
      and morning (NOx 06-09 h) windows, comparing T1 and T2.
  (b) T1 median relative error (% of max|v|) across the (n_NOx, n_VOC)
      composition grid (0..8 x 0..8).
  (c) T2 median relative error (% of max|v|) across the same composition grid.

Writes figs/fig_failure_map.{pdf,png} and ems_submission/fig_failure_map.{pdf,png}.
"""
import csv
import glob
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
DELTA = 0.05

plt.rcParams.update({
    "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelsize": 9.5, "axes.titlesize": 10.0, "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5, "legend.fontsize": 8.2,
    "legend.frameon": False, "pdf.fonttype": 42, "savefig.dpi": 400,
})


def load_dallas():
    exact = np.zeros(1 << 16)
    with open(os.path.join(W, "n16_vh_dallas_2016w_m8.csv")) as fh:
        for r in csv.DictReader(fh):
            exact[int(r["name"][1:])] = float(r["v_mda8"])
    base = exact[0]
    truth = exact - base

    hd = {}
    for p in sorted(glob.glob(os.path.join(W, "hddm_h_v_dallas_2016w_*.csv"))):
        with open(p) as fh:
            for r in csv.DictReader(fh):
                hd[r["name"]] = float(r["v_mda8"])

    D1 = np.zeros(16)
    D2 = np.zeros((16, 16))
    for i in range(16):
        fp, fm = hd[f"p{i:02d}"], hd[f"m{i:02d}"]
        D1[i] = (fp - fm) / (2 * DELTA)
        D2[i, i] = (fp - 2 * base + fm) / (DELTA * DELTA)
    for i in range(16):
        for j in range(i + 1, 16):
            fpp = hd[f"c{i:02d}_{j:02d}_pp"]
            fpm = hd[f"c{i:02d}_{j:02d}_pm"]
            fmp = hd[f"c{i:02d}_{j:02d}_mp"]
            fmm = hd[f"c{i:02d}_{j:02d}_mm"]
            D2[i, j] = D2[j, i] = (fpp - fpm - fmp + fmm) / (4 * DELTA * DELTA)

    N = 1 << 16
    idx = np.arange(N)
    X = ((idx[:, None] >> np.arange(16)[None, :]) & 1).astype(float)
    t1 = -X @ D1
    t2 = t1 + 0.5 * np.einsum("mi,ij,mj->m", X, D2, X)
    return truth, t1, t2, X


truth, t1, t2, X = load_dallas()
scale = np.max(np.abs(truth))
floor = 0.01 * scale
fl1 = (np.abs(truth) > floor) & (np.abs(t1) > floor) & (np.sign(truth) != np.sign(t1))
fl2 = (np.abs(truth) > floor) & (np.abs(t2) > floor) & (np.sign(truth) != np.sign(t2))

dom = X[:, 4] == 1
morn = X[:, 2] == 1
nonempty = np.arange(1 << 16) > 0

classes = [
    ("Contains\nNO$_x$ 12–15 h\n(n=32,768)", dom & nonempty),
    ("Omits 12–15 h,\ncontains 06–09 h\n(n=16,384)", (~dom) & morn),
    ("Omits both\nwindows\n(n=16,383)", (~dom) & (~morn) & nonempty),
]
r1 = [fl1[s].mean() * 100.0 for _, s in classes]
r2 = [fl2[s].mean() * 100.0 for _, s in classes]
all1 = fl1[nonempty].mean() * 100.0
all2 = fl2[nonempty].mean() * 100.0

nnox = X[:, :8].sum(axis=1).astype(int)
nvoc = X[:, 8:].sum(axis=1).astype(int)
err1_pct = np.abs(t1 - truth) / scale * 100.0
err2_pct = np.abs(t2 - truth) / scale * 100.0

G1 = np.full((9, 9), np.nan)
G2 = np.full((9, 9), np.nan)
for nx in range(9):
    for nv in range(9):
        if nx == 0 and nv == 0:
            continue
        sel = (nnox == nx) & (nvoc == nv)
        G1[nx, nv] = np.median(err1_pct[sel])
        G2[nx, nv] = np.median(err2_pct[sel])

vmax = max(np.nanmax(G1), np.nanmax(G2))

fig, axes = plt.subplots(1, 3, figsize=(8.8, 3.5),
                         gridspec_kw={"width_ratios": [1.22, 1.0, 1.08]})

# (a) Sign-error stratification
ax = axes[0]
x = np.arange(len(classes))
bw = 0.35
b1 = ax.bar(x - bw / 2, r1, width=bw, color="#2471a3", label=r"$T_1$ (all: %.2f %%)" % all1)
b2 = ax.bar(x + bw / 2, r2, width=bw, color="#e67e22", label=r"$T_2$ (all: %.2f %%)" % all2)
ax.axhline(all1, color="#2471a3", ls="--", lw=0.9, alpha=0.8)
ax.axhline(all2, color="#e67e22", ls=":", lw=1.0, alpha=0.9)
for bi, bars in enumerate((b1, b2)):
    dx = -0.04 if bi == 0 else 0.04
    for bar in bars:
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width() / 2 + dx, h + 0.9, f"{h:.1f} %",
                ha="center", va="bottom", fontsize=7.2)
ax.set_xticks(x)
ax.set_xticklabels([c[0] for c in classes], fontsize=7.5)
ax.set_ylim(0, 54)
ax.set_ylabel("Sign-error rate (%)")
ax.set_title("(a) Sign-error stratification", loc="left")
ax.legend(loc="upper right", fontsize=8.0)
ax.grid(axis="y", alpha=0.3, lw=0.4)

# (b) & (c) Composition heatmaps
cmap = plt.cm.cividis.copy()
cmap.set_bad("#f0f0f0")
for pi, (grid, title) in enumerate([(G1, "(b) $T_1$ median error"), (G2, "(c) $T_2$ median error")]):
    ax = axes[1 + pi]
    im = ax.imshow(grid, origin="lower", aspect="auto", cmap=cmap, vmin=0, vmax=vmax)
    ax.set_xticks(range(9))
    ax.set_yticks(range(9))
    ax.set_xlabel("VOC windows switched off")
    ax.set_ylabel(r"$\mathrm{NO}_x$ windows switched off" if pi == 0 else "")
    ax.set_title(title, loc="left")
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    for nx in range(9):
        for nv in range(9):
            val = grid[nx, nv]
            if np.isnan(val):
                continue
            if nx in (0, 2, 4, 6, 8) and nv in (0, 2, 4, 6, 8):
                col = "black" if val > 0.58 * vmax else "white"
                ax.text(nv, nx, f"{val:.0f}", ha="center", va="center",
                        fontsize=7.8, color=col)
    if pi == 1:
        cbar = fig.colorbar(im, ax=ax, fraction=0.048, pad=0.04)
        cbar.set_label(r"Median $|\hat{v}-v|/\max|v|$ (%)", fontsize=8.8)
        cbar.ax.tick_params(labelsize=8.2)

fig.tight_layout()
for d in OUT_DIRS:
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(d, f"fig_failure_map.{ext}"), dpi=400, bbox_inches="tight")
plt.close(fig)
print(f"wrote fig_failure_map.png/.pdf (T1 all={all1:.2f}%, T2 all={all2:.2f}%, vmax={vmax:.1f}%)")
