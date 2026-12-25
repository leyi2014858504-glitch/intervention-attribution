#!/usr/bin/env python3
"""Production-metric baseline for the city HDDM audit.

The first pass of `sweep_hddm_city_h.sh` stored `v_ppb` as the plain mean of all
5-min trajectory rows with t >= 48 h.  The oracle tables (and the manuscript's
d3_mean) use the mean of the 24 hourly means for hours 48-71.  The two
definitions differ by a nearly constant offset (0.015 ppb at Deer Park,
0.020 ppb at Dallas) that enters the diagonal second difference as
-2*eps/delta^2, i.e. about 6-8 ppb of spurious curvature per window.

`hddm_h_base_<label>.csv` (one all-on run) and `hddm_h_single_<label>.csv`
(the 32 single-window cases) hold re-runs with the production definition;
`rerun_hddm_baseline_h.sh` regenerates them.  The cross terms are unaffected,
because a constant offset cancels exactly in the four-point difference.
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load_base(label):
    """(d3_mean, MDA8) of the all-on state, production definition."""
    path = os.path.join(HERE, "hddm_h_base_%s.csv" % label)
    with open(path) as fh:
        row = next(csv.DictReader(fh))
    return float(row["v_ppb"]), float(row["v_mda8"])


def apply_singles(frac, label):
    """Overwrite the single-window entries with the production-metric re-runs."""
    path = os.path.join(HERE, "hddm_h_single_%s.csv" % label)
    with open(path) as fh:
        for row in csv.DictReader(fh):
            frac[row["name"]] = (float(row["v_ppb"]), float(row["v_mda8"]))
    return frac
