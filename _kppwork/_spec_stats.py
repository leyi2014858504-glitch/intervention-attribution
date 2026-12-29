"""Spectral / compressibility statistics for all four n=16 games, both metrics."""
import csv
import glob
import os

import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
PAIRS = (
    ("r_sat", "results_r_sat_n16*"),
    ("r_lim1", "results_r_lim1_n16*"),
    ("dallas_2016w", "results_dallas_2016w_n16*"),
    ("deerpark_2017s", "results_deerpark_2017s_n16*"),
)


def load(tag, col):
    v = {}
    merged = os.path.join(H, "n16_vh_%s_m8.csv" % tag)
    files = [merged] if os.path.exists(merged) else sorted(
        glob.glob(os.path.join(H, "n16_vh_%s_m8_*.csv" % tag))
    )
    for f in files:
        with open(f) as fh:
            for row in csv.DictReader(fh):
                val = row.get(col, "")
                if val not in ("", "NaN"):
                    v[int(row["name"][1:])] = float(val)
    return v


def mobius(f, n):
    for i in range(n):
        bit = 1 << i
        for mask in range(1 << n):
            if mask & bit:
                f[mask] -= f[mask ^ bit]
    return f


def stats(tag, col):
    v = load(tag, col)
    if len(v) != 65536:
        return "%s %s incomplete %d" % (tag, col, len(v))
    base = v[0]
    f = mobius([v[i] - base for i in range(65536)], 16)
    a = np.abs(np.array(f[1:], dtype=float))
    tot = a.sum()
    sortv = np.sort(a)[::-1]
    cum = np.cumsum(sortv)
    pr = tot ** 2 / (a ** 2).sum()
    n50 = int(np.searchsorted(cum, 0.5 * tot) + 1)
    n90 = int(np.searchsorted(cum, 0.9 * tot) + 1)
    top100 = cum[99] / tot
    n5 = int((a >= 0.05 * sortv[0]).sum())
    # Rank as defined in the SI: numerical rank of the response table
    # v - v(empty) reshaped into a 256 x 256 matrix (rows: NOx subsets,
    # columns: VOC subsets), at the 1e-6 * sigma_max threshold.  The rank of
    # the Mobius (dividend) table is reported separately as rankM.
    res = np.zeros((256, 256))
    for mask in range(65536):
        res[mask & 0xFF, mask >> 8] = v[mask] - base
    s = np.linalg.svd(res, compute_uv=False)
    rank = int((s > 1e-6 * s[0]).sum())
    mres = np.zeros((256, 256))
    for mask in range(65536):
        mres[mask & 0xFF, mask >> 8] = f[mask]
    sm = np.linalg.svd(mres, compute_uv=False)
    rank_m = int((sm > 1e-6 * sm[0]).sum())
    M = {}
    for mask in range(1, 65536):
        k = bin(mask).count("1")
        M[k] = M.get(k, 0.0) + abs(f[mask])
    from math import comb
    mean_k = max(range(1, 17), key=lambda k: M.get(k, 0.0) / comb(16, k))
    peak = max(range(1, 17), key=lambda k: M.get(k, 0.0))
    R = {}
    for q in (1, 2, 3, 5):
        R[q] = sum(M.get(k, 0.0) for k in range(1, q + 1)) / tot
    return ("%s %s  PR=%9.1f N50=%6d N90=%6d top100=%5.1f%% N5=%6d rank=%d/256 "
            "rankM=%d/256 peakM=%d meanpeakk=%d R1=%.3f R2=%.3f R3=%.3f R5=%.3f M1=%.4f"
            % (tag, col, pr, n50, n90, 100 * top100, n5, rank, rank_m, peak, mean_k,
               R[1], R[2], R[3], R[5], sum(abs(f[1 << i]) for i in range(16))))


for tag, _ in PAIRS:
    for col in ("v_mda8", "v_ppb"):
        print(stats(tag, col))
