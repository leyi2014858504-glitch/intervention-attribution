#!/usr/bin/env python3
"""Cumulative order mass R_q for the n=8 / n=12 / n=16 ladder (Table 1).

R_q = sum_{k<=q} M(k) / sum_k M(k), M(k) = sum_{|A|=k} |m(A)| (unweighted
order mass, as defined in the manuscript).  Games:
  n=16  n16_vh_<scen>_m8.csv
  n=12  co_vh_m8_*.csv
  n=8   6-h sub-lattice of the n=16 table (paired 3-h windows)
Writes results_ladder_cum.txt
"""
import csv
import glob
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SCEN = ("r_sat", "r_lim1")


def mobius(vals, n):
    f = np.array(vals, dtype=float)
    idx = np.arange(1 << n)
    for i in range(n):
        bit = 1 << i
        sel = (idx & bit) > 0
        f[sel] -= f[idx[sel] ^ bit]
    return f


def embed8(m8):
    m16 = 0
    for j in range(4):
        if (m8 >> j) & 1:
            m16 |= 1 << (2 * j) | 1 << (2 * j + 1)
        if (m8 >> (4 + j)) & 1:
            m16 |= 1 << (8 + 2 * j) | 1 << (8 + 2 * j + 1)
    return m16


def read_n16(scen, col):
    v = np.zeros(1 << 16)
    with open(os.path.join(HERE, "n16_vh_%s_m8.csv" % scen)) as fh:
        for row in csv.DictReader(fh):
            v[int(row["name"][1:])] = float(row[col])
    return v


def read_co12(col):
    out = {s: np.zeros(1 << 12) for s in SCEN}
    for p in sorted(glob.glob(os.path.join(HERE, "co_vh_m8_*.csv"))):
        with open(p) as fh:
            for row in csv.DictReader(fh):
                s, _, ms = row["name"].rpartition("_m")
                out[s][int(ms)] = float(row[col])
    return out


def rq(vals, n):
    f = mobius(vals - vals[0], n)
    a = np.abs(f[1:])
    pop = np.array([bin(i).count("1") for i in range(1, 1 << n)])
    Mk = np.array([a[pop == k].sum() for k in range(1, n + 1)])
    R = np.cumsum(Mk) / Mk.sum()
    return R, int(np.argmax(Mk) + 1)


L = []
L.append("Cumulative order mass R_q for the n=8 / n=12 / n=16 ladder")
L.append("R_q = sum_{k<=q} M(k) / sum_k M(k),  M(k) = sum_{|A|=k} |m(A)|")
L.append("n=16: n16_vh_<scen>_m8.csv; n=12: co_vh_m8_*.csv; n=8: 6-h sub-lattice of n=16")
for metric, col in (("MDA8", "v_mda8"), ("d3_mean", "v_ppb")):
    L.append("")
    L.append("metric = %s" % metric)
    L.append("%-8s %3s %8s %8s %8s %8s %6s" % ("scenario", "n", "R1", "R2", "R3", "R5", "peak"))
    for s in SCEN:
        v16 = read_n16(s, col)
        v12 = read_co12(col)[s]
        v8 = np.array([v16[embed8(m)] for m in range(256)])
        for n, v in ((8, v8), (12, v12), (16, v16)):
            R, peak = rq(v, n)
            L.append("%-8s %3d %8.3f %8.3f %8.3f %8.3f %6d"
                     % (s, n, R[0], R[1], R[2], R[4], peak))
txt = "\n".join(L)
print(txt)
with open(os.path.join(ROOT, "results_ladder_cum.txt"), "w") as fh:
    fh.write(txt + "\n")
print("wrote results_ladder_cum.txt")
