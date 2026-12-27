#!/usr/bin/env python3
"""JEM consolidation: merge the four old figure files into two 2-panel figures.

fig_spectrum.png  (old fig3_spectrum + fig3b_cities)
    (a) r_sat n=8/12/16 + Dallas n=16      saturated pair
    (b) r_lim1 n=8/12/16 + Deer Park n=16  limited pair

fig_windows.png   (old fig_signflip_finite + fig_cities_24win)
    rows = NOx / VOC windows, cols = synthetic / anchored
    two bars per window: saturated regime, limited regime.
    CO is dropped: its largest single-window effect is 0.30 ppb.
"""
import csv
import os
import platform

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

W = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get("ATMOS_DIR", os.path.dirname(W))
OUT_DIRS = [os.path.join(ROOT, "figs")]
if os.path.isdir(os.path.join(ROOT, "ems_submission")):
    OUT_DIRS.append(os.path.join(ROOT, "ems_submission"))

N = 16
WLAB = ["0–3", "3–6", "6–9", "9–12", "12–15", "15–18", "18–21", "21–24"]

plt.rcParams.update({
    "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelsize": 8, "axes.titlesize": 8.5, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 6.8,
    "legend.frameon": False, "pdf.fonttype": 42, "savefig.dpi": 400,
})


def save(fig, name):
    for out_dir in OUT_DIRS:
        os.makedirs(out_dir, exist_ok=True)
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(out_dir, "%s.%s" % (name, ext)),
                        bbox_inches="tight", dpi=400)
    plt.close(fig)
    print("wrote", name)


def mobius(vals, n):
    f = np.array(vals, dtype=float)
    idx = np.arange(1 << n)
    for i in range(n):
        bit = 1 << i
        sel = (idx & bit) > 0
        f[sel] -= f[idx[sel] ^ bit]
    return f


def mass_curve(m, n):
    idx = np.arange(1, 1 << n)
    k = np.array([bin(x).count("1") for x in idx], dtype=float)
    mass = np.zeros(n + 1)
    for ki in range(1, n + 1):
        mass[ki] = np.abs(m[idx][k == ki]).sum()
    return mass / mass[1]


def read_n16(label, col="v_mda8"):
    v = np.zeros(1 << N)
    merged = os.path.join(W, "n16_vh_%s_m8.csv" % label)
    if os.path.exists(merged):
        with open(merged) as fh:
            for row in csv.DictReader(fh):
                val = row.get(col, "")
                if val not in ("", "NaN"):
                    v[int(row["name"][1:])] = float(val)
        return v
    seen = set()
    for K in range(1, 13):
        p = os.path.join(W, "n16_vh_%s_m8_%d.csv" % (label, K))
        if not os.path.exists(p):
            continue
        with open(p) as fh:
            for row in csv.DictReader(fh):
                val = row.get(col, "")
                if val in ("", "NaN"):
                    continue
                m = int(row["name"][1:])
                v[m] = float(val)
                seen.add(m)
    if not seen:
        with open(os.path.join(W, "n16_vh_%s_m8.csv" % label)) as fh:
            for row in csv.DictReader(fh):
                val = row.get(col, "")
                if val in ("", "NaN"):
                    continue
                v[int(row["name"][1:])] = float(val)
    return v


def read_n12(scen):
    v = np.zeros(1 << 12)
    for fn in sorted(os.listdir(W)):
        if not (fn.startswith("co_vh_m8_") and fn.endswith(".csv")):
            continue
        with open(os.path.join(W, fn)) as fh:
            for row in csv.DictReader(fh):
                name = row.get("name", "")
                if "_m" not in name or row.get("v_mda8", "") in ("", "NaN"):
                    continue
                s, ms = name.rsplit("_m", 1)
                if s == scen:
                    v[int(ms)] = float(row["v_mda8"])
    return v


def embed8(m8):
    m16 = 0
    for j in range(4):
        if (m8 >> j) & 1:
            m16 |= 1 << (2 * j) | 1 << (2 * j + 1)
        if (m8 >> (4 + j)) & 1:
            m16 |= 1 << (8 + 2 * j) | 1 << (8 + 2 * j + 1)
    return m16


# ------------------------------------------------------------------ fig 1
def fig_spectrum():
    curves = {}
    for scen in ("r_sat", "r_lim1"):
        v16 = read_n16(scen)
        v12 = read_n12(scen)
        v8 = np.array([v16[embed8(m)] for m in range(256)])
        curves[scen] = {
            8: mass_curve(mobius(v8, 8), 8),
            12: mass_curve(mobius(v12, 12), 12),
            16: mass_curve(mobius(v16, 16), 16),
        }
    curves["dallas_2016w"] = mass_curve(mobius(read_n16("dallas_2016w"), N), N)
    curves["deerpark_2017s"] = mass_curve(
        mobius(read_n16("deerpark_2017s"), N), N)

    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.2), sharey=True)
    panels = (
        ("r_sat", "dallas_2016w", "Dallas 2016 winter",
         "(a) Low-VOC/$\\mathrm{NO}_x$ pair"),
        ("r_lim1", "deerpark_2017s", "Deer Park 2017 summer",
         "(b) High-VOC/$\\mathrm{NO}_x$ pair"),
    )
    grad = {8: "#b8c4cc", 12: "#7f8c8d", 16: "#3d4a52"}
    cityc = {"r_sat": "#c0392b", "r_lim1": "#2471a3"}
    handles = []
    for ax, (syn, city, citylab, title) in zip(axes, panels):
        for n, c in grad.items():
            y = np.asarray(curves[syn][n][1:], dtype=float)
            h, = ax.plot(range(1, n + 1), np.where(y > 0, y, np.nan), "-o",
                         color=c, ms=2.4, lw=1.0)
            if syn == "r_sat":
                h.set_label("synthetic $n=%d$" % n)
                handles.append(h)
        y = np.asarray(curves[city][1:], dtype=float)
        h, = ax.plot(range(1, N + 1), np.where(y > 0, y, np.nan), "-o",
                     color=cityc[syn], ms=3.0, lw=1.6, label=citylab)
        handles.append(h)
        ax.set_yscale("log")
        ax.set_ylim(0.03, 800)
        ax.set_xlabel("interaction order $k$")
        ax.set_xticks(range(1, 17))
        ax.tick_params(axis="x", labelsize=6.2)
        ax.set_title(title, loc="left")
        pk = int(np.nanargmax(y)) + 1
        ax.annotate("x%.1f at k=%d" % (y[pk - 1], pk),
                    (pk, y[pk - 1]), textcoords="offset points",
                    xytext=(-22, 26), fontsize=6.5, color=cityc[syn])
    axes[0].set_ylabel("$M(k)\\,/\\,M(1)$  (MDA8)")
    fig.tight_layout(rect=[0, 0.23, 1, 1])
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=6.8,
               frameon=False, bbox_to_anchor=(0.5, 0.01), handlelength=1.4,
               columnspacing=1.2, labelspacing=0.35)
    save(fig, "fig_spectrum")
    for lab in ("r_sat", "r_lim1"):
        print(lab, "n16 peak k =", int(np.nanargmax(curves[lab][16][1:])) + 1)
    print("Dallas peak k =", int(np.nanargmax(curves["dallas_2016w"][1:])) + 1,
          " x%.1f" % np.nanmax(curves["dallas_2016w"]))
    print("DeerPark peak k =", int(np.nanargmax(curves["deerpark_2017s"][1:])) + 1,
          " x%.1f" % np.nanmax(curves["deerpark_2017s"]))


# ------------------------------------------------------------------ fig 2
def fig_windows():
    eff = {}
    for lab in ("r_sat", "r_lim1", "dallas_2016w", "deerpark_2017s"):
        v = read_n16(lab)
        v0 = v[0]
        eff[lab] = {
            "NOx": [v[1 << j] - v0 for j in range(8)],
            "VOC": [v[1 << (8 + j)] - v0 for j in range(8)],
        }
        print(lab, "v0=%.4f" % v0)
        for sec in ("NOx", "VOC"):
            print("   %-3s %s" % (sec, " ".join("%+.3f" % x for x in eff[lab][sec])))

    fig, axes = plt.subplots(2, 2, figsize=(6.6, 4.5), sharex=True)
    x = np.arange(8)
    w = 0.38
    for col, (sat, lim, hdr) in enumerate((
            ("r_sat", "r_lim1", "Synthetic games"),
            ("dallas_2016w", "deerpark_2017s", "Observation-anchored slices"))):
        for row, sec in enumerate(("NOx", "VOC")):
            ax = axes[row][col]
            ax.bar(x - w / 2, eff[sat][sec], width=w, color="#c0392b",
                   label="r_sat / Dallas (low VOC/$\\mathrm{NO}_x$)")
            ax.bar(x + w / 2, eff[lim][sec], width=w, color="#2471a3",
                   label="r_lim1 / Deer Park (high VOC/$\\mathrm{NO}_x$)")
            ax.axhline(0, color="#555", lw=0.8)
            ax.grid(axis="y", lw=0.4, alpha=0.4)
            ax.set_xticks(x)
            ax.set_xticklabels(WLAB, fontsize=6.2, rotation=45)
            plab = chr(ord("a") + row * 2 + col)
            if row == 0:
                ax.set_title("(%s) %s" % (plab, hdr), loc="left", fontsize=8.0)
            else:
                ax.set_title("(%s)" % plab, loc="left", fontsize=8.0)
            if col == 0:
                ax.set_ylabel("%s windows\n$\\Delta$MDA8 (ppb)" % (
                    "$\\mathrm{NO}_x$" if sec == "NOx" else "VOC"), fontsize=7.5)
    hh, ll = axes[0][0].get_legend_handles_labels()
    fig.tight_layout(rect=[0, 0.055, 1, 1])
    fig.legend(hh, ll, loc="lower center", ncol=2, fontsize=7, frameon=False,
               bbox_to_anchor=(0.5, 0.0))
    save(fig, "fig_windows")


if __name__ == "__main__":
    fig_spectrum()
    fig_windows()
