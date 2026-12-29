#!/usr/bin/env python3
"""Cheap hedge for the omitted nocturnal dry deposition.

Deposition is negligible by day (<=8% of the sink) but comparable to the 24 h
dilution at night (43-56% for O3).  Halving KDIL_NIGHT doubles the nocturnal
first-order sink, which brackets what O3 deposition would add.  This script
re-runs the all-on state and the eight NOx single-window finite effects at that
perturbed sink and compares them with the published anchored values.

No refit: the other knobs stay at their fitted values, so the shift measured
here is an UPPER bound (re-optimisation would absorb part of it).

Usage: python3 _night_sink_proxy.py
Writes results_night_sink_proxy.txt
"""
import csv
import os
import sys

W = os.path.dirname(os.path.abspath(__file__))
D = os.environ.get("ATMOS_DIR", os.path.dirname(W))
if W not in sys.path:
    sys.path.insert(0, W)
import kpp_box  # noqa: E402
from _gen16_city import build_base  # noqa: E402

LABELS = ("dallas_2016w", "deerpark_2017s")
NW = 8
FIT_SUF = os.environ.get("FIT_SUF", "")     # e.g. "_night2" (pinned-sink refit)
KDIL_OVERRIDE = os.environ.get("KDIL_OVERRIDE", "")
KNOBS = ("EMIS_NOX", "EMIS_VOC", "EMIS_ISO", "EMIS_CO",
         "KDIL_DAY", "KDIL_NIGHT", "BG_O3", "BG_CO")


def read_fit(label):
    knobs = {}
    with open(os.path.join(D, "results_fit_%s%s.txt" % (label, FIT_SUF))) as fh:
        for line in fh:
            if "=" not in line:
                continue
            k, _, v = line.partition("=")
            if k.strip() in KNOBS:
                knobs[k.strip()] = float(v)
    return knobs


def tminmax(label):
    T = []
    with open(os.path.join(D, "met_%s.csv" % label)) as fh:
        for r in fh:
            p = r.strip().split(",")
            if p[0] == "time":
                continue
            try:
                T.append(float(p[1]))
            except (ValueError, IndexError):
                pass
    return min(T) + 273.15, max(T) + 273.15


def run(cfg, tag):
    m = kpp_box.run_scenario(cfg, "nightsink_" + tag, "scale")
    return metrics(m["traj"])


def metrics(traj):
    """Hourly MDA8 (h40..71 hourly means -> 24 rolling 8-h windows ending h48..71)
    and day-3 hourly mean (h48..71), matching the production n16_vh_* tables."""
    hm = {}
    for row in traj:
        h = int(row[0])
        if 40 <= h <= 71:
            hm.setdefault(h, []).append(row[1])
    hm = {h: sum(v) / len(v) for h, v in hm.items()}
    mda8 = max(sum(hm[e - 7 + j] for j in range(8)) / 8.0 for e in range(48, 72))
    d3 = sum(hm[h] for h in range(48, 72)) / 24.0
    return mda8, d3


def published(label):
    """Baseline hourly MDA8 and 8 NOx single-window effects from the production table."""
    merged = os.path.join(W, "n16_vh_%s_m8.csv" % label)
    vals = {}
    want = {0} | {1 << i for i in range(NW)}
    with open(merged) as fh:
        for row in csv.DictReader(fh):
            m = int(row["name"][1:])
            if m in want:
                vals[m] = float(row["v_mda8"])
    base = vals[0]
    wins = ("0-3", "3-6", "6-9", "9-12", "12-15", "15-18", "18-21", "21-24")
    rows = {wins[i]: vals[1 << i] - base for i in range(NW)}
    return base, rows


L = []
add = L.append
add("Nocturnal-sink test: comparison = published anchor")
if FIT_SUF:
    add("anchor = results_fit_<label>%s.txt (re-optimised with the pinned sink)" % FIT_SUF)
else:
    add("anchor = production fit; KDIL_NIGHT -> %s (no refit, upper bound)"
        % (KDIL_OVERRIDE or "fitted"))
add("")
for label in LABELS:
    if FIT_SUF:
        anchor = read_fit(label)
        base, _ = build_base(label)
        base.update(anchor)
    else:
        base, anchor = build_base(label)
    cfg = dict(base)
    if KDIL_OVERRIDE:
        cfg["KDIL_NIGHT"] = float(KDIL_OVERRIDE)
    m0 = kpp_box.run_scenario(cfg, "nightsink_base_" + label, "scale")
    mda8, v48 = metrics(m0["traj"])
    ref80, refrows = published(label)
    add("=" * 72)
    add("%s   all-on MDA8 %.4f -> %.4f  (%+.4f ppb)" %
        (label, ref80, mda8, mda8 - ref80))
    add("  window     published   proxy     delta")
    pos = 0
    maxd = 0.0
    for i, wl in enumerate(("0-3", "3-6", "6-9", "9-12", "12-15", "15-18",
                            "18-21", "21-24")):
        nox = [1.0] * NW
        nox[i] = 0.0
        mi = kpp_box.run_scenario(dict(cfg, NOXW=nox), "nightsink_n%d_%s" % (i, label), "scale")
        mi8, _ = metrics(mi["traj"])
        d = mi8 - mda8
        ref = refrows[wl]
        pos += 1 if d > 0 else 0
        maxd = max(maxd, abs(d - ref))
        add("  %-6s %10.3f %9.3f %+9.3f" % (wl, ref, d, d - ref))
    add("  NOx windows raising MDA8: %d/8 (published 2/8 Dallas, 0/8 Deer Park)" % pos)
    add("  max |finite effect shift| = %.3f ppb" % maxd)
    add("")

txt = "\n".join(L)
print(txt)
with open(os.path.join(D, "results_night_sink_proxy.txt"), "w") as fh:
    fh.write(txt + "\n")
print("wrote results_night_sink_proxy.txt")
