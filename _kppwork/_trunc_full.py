#!/usr/bin/env python3
"""Full-range truncation curves for the four n=16 games (q = 1..16, both metrics).

WHY THIS FILE EXISTS
  The earlier synthetic scan (spectrum_orders_m8.txt) stopped at q<=8, so the
  PEAK of the synthetic curves had no released artifact.  This file supplies
  it, and scores the two anchored slices on the identical rule, so a single
  release backs every truncation number quoted in the manuscript.  All four
  games are read from the hourly oracles (n16_vh_*), the same tables that
  define err_v(q) and the manuscript figure.

trunc(q) = max_i |phi_i - phi_i^{<=q}| / max_i |phi_i|   (percent)
Zero chemistry runs: released oracle tables only.
Writes results_trunc_full.txt
"""
import csv
import os
import platform

import numpy as np

if platform.system() == "Windows":
    W = r"D:\atmos\_kppwork"
    ROOT = r"D:\atmos"
else:
    W = "/mnt/d/atmos/_kppwork"
    ROOT = "/mnt/d/atmos"

N = 16
GAMES = ("r_sat", "r_lim1", "dallas_2016w", "deerpark_2017s")
METRICS = (("v_mda8", "MDA8"), ("v_ppb", "d3_mean"))


def mobius(vals, n):
    f = np.array(vals, float)
    idx = np.arange(1 << n)
    for i in range(n):
        bit = 1 << i
        sel = (idx & bit) > 0
        f[sel] -= f[idx[sel] ^ bit]
    return f


def trunc_curve(m, n):
    idx = np.arange(1, 1 << n)
    k = np.array([bin(x).count("1") for x in idx], float)
    w = m[idx] / k
    phi = np.zeros(n)
    for i in range(n):
        phi[i] = w[((idx >> i) & 1) > 0].sum()
    scale = np.abs(phi).max() or 1.0
    out = []
    for q in range(1, n + 1):
        sel = k <= q
        pq = np.zeros(n)
        for i in range(n):
            pq[i] = w[sel & (((idx >> i) & 1) > 0)].sum()
        out.append(100 * np.abs(phi - pq).max() / scale)
    return out


def read_vals(game, col):
    v = np.full(1 << N, np.nan)
    if game in ("r_sat", "r_lim1"):
        with open(os.path.join(W, "n16_vh_%s_m8.csv" % game)) as fh:
            for row in csv.DictReader(fh):
                val = row.get(col, "")
                if val not in ("", "NaN"):
                    v[int(row["name"][1:])] = float(val)
    else:
        for K in range(1, 13):
            p = os.path.join(W, "n16_vh_%s_m8_%d.csv" % (game, K))
            if not os.path.exists(p):
                raise SystemExit("missing shard: %s" % p)
            with open(p) as fh:
                for row in csv.DictReader(fh):
                    val = row.get(col, "")
                    if val not in ("", "NaN"):
                        v[int(row["name"][1:])] = float(val)
    if np.isnan(v).any():
        raise SystemExit("%s %s: %d rows missing" % (game, col, int(np.isnan(v).sum())))
    return v


L = []
add = L.append
add("Truncation error of the order-q Shapley attribution, full range q = 1..16")
add("trunc(q) = max_i |phi_i - phi_i^{<=q}| / max_i |phi_i|   (percent)")
add("exact n=16 spectra, both metrics, four games; zero chemistry runs")
add("")
for game in GAMES:
    for col, tag in METRICS:
        e = trunc_curve(mobius(read_vals(game, col), N), N)
        pk = max(e)
        pq = e.index(pk) + 1
        add("=== %-16s %-8s   peak %8.2f%% at q=%d ===" % (game, tag, pk, pq))
        add("  " + " ".join("q%02d:%9.2f" % (q, x) for q, x in enumerate(e, 1)))
        add("")

txt = "\n".join(L)
print(txt)
with open(os.path.join(ROOT, "results_trunc_full.txt"), "w") as fh:
    fh.write(txt + "\n")
print("wrote results_trunc_full.txt")
