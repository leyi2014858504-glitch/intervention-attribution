"""Build regulatory hourly MDA8 tables from the hm_v_<tag>_K.csv shards.

hm_v stores hourly mean O3 for hours 40..71.  The 24 MDA8 windows are 8-hour
means of hourly values ending at h = 48..71:
    A_h = mean(hm[h-7 .. h])
    hourly MDA8 = max_h A_h
"""
import csv
import glob
import os
import sys

import numpy as np

W = os.environ.get("KPPWORK") or (
    "/mnt/d/atmos/_kppwork" if os.path.isdir("/mnt/d/atmos/_kppwork")
    else r"D:\atmos\_kppwork")
FULL = 1 << 16
H0, H1 = 40, 71


def load_hm(tag):
    """Read the shards and carry the solver status through, coalition by coalition.

    The nfail / rc / nrow columns are summed from the shards rather than written
    as constants: the "no failed solves, every trajectory 864 steps" claim has to
    come from the run log, not from the table builder.
    """
    hm = np.full((H1 - H0 + 1, FULL), np.nan)
    nfail = np.zeros(FULL, dtype=int)
    rc = np.zeros(FULL, dtype=int)
    nrow = np.zeros(FULL, dtype=int)
    paths = sorted(glob.glob(os.path.join(W, "hm_v_%s_*.csv" % tag)))
    assert paths, "no hm_v shards for %s" % tag
    seen = np.zeros(FULL, dtype=int)
    for p in paths:
        with open(p) as fh:
            for row in csv.DictReader(fh):
                mask = int(row["name"][1:])
                seen[mask] += 1
                nfail[mask] += int(row["nfail"])
                rc[mask] += abs(int(row["rc"]))
                nrow[mask] += int(row["nrow"])
                for j, h in enumerate(range(H0, H1 + 1)):
                    hm[j, mask] = float(row["h%02d" % h])
    assert not np.isnan(hm).any(), "missing hourly means for %s" % tag
    assert (seen == 1).all(), "%s: %d coalitions seen twice" % (tag, int((seen > 1).sum()))
    return hm, nfail, rc, nrow


def aw_from_hm(hm):
    A = np.full((24, FULL), np.nan)
    for j, h in enumerate(range(48, 72)):
        A[j] = hm[h - H0 - 7:h - H0 + 1].mean(axis=0)
    assert not np.isnan(A).any()
    return A


TAGS = sys.argv[1:] or ("dallas_2016w", "r_sat", "r_lim1", "deerpark_2017s")
for tag in TAGS:
    hm, nfail, rc, nrow = load_hm(tag)
    assert nfail.max() == 0 and rc.max() == 0, "%s: failed solves present" % tag
    assert (nrow == 864).all(), "%s: trajectory length differs from 864" % tag
    A = aw_from_hm(hm)
    h = A.max(axis=0)
    # d3_mean is the 24-h mean of the third day (hours 48..71); on the frozen
    # 5e18 tables this reduction reproduces the old v_ppb column to 0.03-0.12 ppb.
    vd = hm[8:].mean(axis=0)
    np.savez_compressed(os.path.join(W, "aw_h_%s.npz" % tag), hm=hm, A=A, mda8_h=h)

    with open(os.path.join(W, "n16_h_%s.csv" % tag), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "v_mda8_h", "v_ppb", "nfail", "rc", "nrow"])
        for mask in range(FULL):
            w.writerow(["m%05d" % mask, "%.6f" % h[mask],
                        "%.6f" % vd[mask], int(nfail[mask]), int(rc[mask]),
                        int(nrow[mask])])

    # same header as the 5-min tables, so existing loaders only need a path swap
    shards = [[] for _ in range(12)]
    with open(os.path.join(W, "n16_vh_%s_m8.csv" % tag), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "v_ppb", "v_mda8", "nfail", "rc", "nrow"])
        for mask in range(FULL):
            w.writerow(["m%05d" % mask, "%.6f" % vd[mask],
                        "%.6f" % h[mask], int(nfail[mask]), int(rc[mask]),
                        int(nrow[mask])])
            shards[mask % 12].append(mask)
    for k, masks in enumerate(shards, 1):
        with open(os.path.join(W, "n16_vh_%s_m8_%d.csv" % (tag, k)), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["name", "v_ppb", "v_mda8", "nfail", "rc", "nrow"])
            for mask in masks:
                w.writerow(["m%05d" % mask, "%.6f" % vd[mask],
                            "%.6f" % h[mask], int(nfail[mask]), int(rc[mask]),
                            int(nrow[mask])])

    # per-window rolling 8-h means, one row per coalition, same layout as the
    # aw_v shards the SI table scripts read
    for k, masks in enumerate(shards, 1):
        with open(os.path.join(W, "aw_v_%s_%d.csv" % (tag, k)), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["name"] + ["a%02d" % i for i in range(24)])
            for mask in masks:
                w.writerow(["m%05d" % mask] + ["%.6f" % A[i, mask] for i in range(24)])

    print("%-18s all-on MDA8 %.4f  d3_mean %.4f  MDA8 range %.3f-%.3f"
          % (tag, h[0], vd[0], h.min(), h.max()))
