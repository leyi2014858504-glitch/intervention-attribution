#!/usr/bin/env python3
"""Order-q truncation of the exact response table applied to budget optimization.

For each of the four n=16 games and both emission budgets of _optimal_plan.py,
the constrained minimisation is repeated with v replaced by its order-q Mobius
truncation  v_q(S) = sum_{A subset S, |A| <= q} m(A).  The package selected by
the truncated model is then evaluated on the exact table and compared with the
exact optimum: regret (ppb) and the fraction of the exact abatement achieved.

Order q needs only coalitions of size <= q (m(A) depends on v(T), T subset A):
q=1 needs 1+16 runs, q=2 needs 1+16+120 = 137 runs per game.  No new chemistry
runs are required here; the full table is already archived.

Writes results_optimal_trunc.txt and results_optimal_trunc.csv.
"""
import csv
import os

import numpy as np

D = os.environ.get("ATMOS_DIR", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
N = 16
IDX = np.arange(1 << N)
GAMES = ("r_sat", "r_lim1", "dallas_2016w", "deerpark_2017s")
TITLE = {"r_sat": "r_sat", "r_lim1": "r_lim1",
         "dallas_2016w": "Dallas", "deerpark_2017s": "Deer Park"}
WIN = ("0-3", "3-6", "6-9", "9-12", "12-15", "15-18", "18-21", "21-24")
BUDGETS = ((0.10, 0.35), (0.20, 0.50))
QSHOW = (1, 2, 3, 4, 8, 16)


def gp(mu, sd, h):
    import math
    return math.exp(-(((h - mu) / sd) ** 2))


def profile(h):
    return 0.45 + 1.30 * (gp(8.0, 1.6, h) + gp(18.5, 2.0, h))


SHARE = np.array([sum(profile(w * 3 + m / 60.0) for m in range(180)) / 60.0
                  for w in range(8)])
SHARE = SHARE / SHARE.sum()

RN = np.zeros(1 << N)
RV = np.zeros(1 << N)
for w in range(8):
    RN[IDX & (1 << w) > 0] += SHARE[w]
    RV[IDX & (1 << (8 + w)) > 0] += SHARE[w]


def load(tag):
    v = np.full(1 << N, np.nan)
    merged = os.path.join(D, "_kppwork", "n16_vh_%s_m8.csv" % tag)
    files = [merged] if os.path.exists(merged) else [
        os.path.join(D, "_kppwork", "n16_vh_%s_m8_%d.csv" % (tag, k)) for k in range(1, 13)]
    for p in files:
        with open(p) as fh:
            for row in csv.DictReader(fh):
                val = row.get("v_mda8", "")
                if val not in ("", "NaN"):
                    v[int(row["name"][1:])] = float(val)
    if np.isnan(v).any():
        raise SystemExit("%s missing rows" % tag)
    return v


def mobius(g):
    f = g.copy()
    for i in range(N):
        bit = 1 << i
        sel = (IDX & bit) > 0
        f[sel] -= f[IDX[sel] ^ bit]
    return f


def zeta(f):
    g = f.copy()
    for i in range(N):
        bit = 1 << i
        sel = (IDX & bit) > 0
        g[sel] += g[IDX[sel] ^ bit]
    return g


def popcount():
    return np.array([bin(m).count("1") for m in range(1 << N)])


def label_set(mask):
    off = [("NOx " + WIN[w]) for w in range(8) if mask >> w & 1]
    off += [("VOC " + WIN[w]) for w in range(8) if mask >> (8 + w) & 1]
    return ", ".join(off) if off else "none"


PC = popcount()
L = []
add = L.append
add("Order-q Mobius truncation applied to budget-constrained MDA8 minimisation (n=16)")
add("v_q(S) = sum_{A subset S, |A|<=q} m(A); selected package evaluated on exact table")
add("regret = true(selected) - exact_optimum (ppb); achieved = true(selected)/exact_optimum")
add("window emission shares (weekday profile): " +
    "  ".join("%s %.1f%%" % (WIN[w], 100 * SHARE[w]) for w in range(8)))
add("")
add("rows: game budget q mask approx true exact regret achieved tie_n off")
add("")

out_rows = []
summary = []
for g in GAMES:
    v = load(g)
    base = v[0]
    x = v - base
    m = mobius(x)
    for rn_max, rv_max in BUDGETS:
        feas = (RN <= rn_max + 1e-12) & (RV <= rv_max + 1e-12)
        cost_ex = np.where(feas, x, np.inf)
        best = int(np.argmin(cost_ex))
        exact = x[best]
        add("=" * 78)
        add("%s   budget NOx<=%.0f%%, VOC<=%.0f%%   exact optimum %+.3f ppb  [%s]"
            % (TITLE[g], 100 * rn_max, 100 * rv_max, exact, label_set(best)))
        add("  %-3s %-14s %10s %10s %10s %8s %9s %6s  %s"
            % ("q", "mask", "approx", "true", "regret", "achieved", "true/exact", "ties", "package"))
        for q in range(1, N + 1):
            mq = m.copy()
            mq[PC > q] = 0.0
            vq = zeta(mq)  # centered response of truncated model
            cost_q = np.where(feas, vq, np.inf)
            sel = int(np.argmin(cost_q))
            approx = vq[sel]
            tru = x[sel]
            nties = int(np.sum(np.abs(cost_q[feas] - approx) < 1e-12))
            regret = tru - exact
            ach = tru / exact if abs(exact) > 1e-12 else float("nan")
            out_rows.append((g, rn_max, rv_max, q, sel, approx, tru, exact,
                             regret, ach, nties, label_set(sel)))
            if q in QSHOW:
                add("  %-3d %-14d %+10.3f %+10.3f %+10.3f %8.4f %8.2f%% %6d  %s"
                    % (q, sel, approx, tru, regret, ach, 100 * ach, nties,
                       label_set(sel)))
            if q in (1, 2, 3):
                summary.append((g, rn_max, rv_max, q, sel, tru, exact, regret, ach,
                                sel == best, nties))
        add("")

add("=" * 78)
add("Summary for q=1,2,3 (mask picked, exact-optimum match, achieved fraction)")
for (g, rn, rv, q, sel, tru, exact, reg, ach, match, nt) in summary:
    add("  %-16s R_N<=%.0f%% R_V<=%.0f%% q=%d mask=%-8d true=%+9.3f exact=%+9.3f "
        "regret=%+7.3f achieved=%7.3f%% match=%s ties=%d"
        % (TITLE[g], 100 * rn, 100 * rv, q, sel, tru, exact, reg, 100 * ach,
           "YES" if match else "no", nt))

txt = "\n".join(L)
print(txt)
with open(os.path.join(D, "results_optimal_trunc.txt"), "w") as fh:
    fh.write(txt + "\n")
with open(os.path.join(D, "results_optimal_trunc.csv"), "w", newline="") as fh:
    wr = csv.writer(fh)
    wr.writerow(["game", "R_N", "R_V", "q", "mask", "approx", "true", "exact",
                 "regret", "achieved", "ties", "off"])
    for r in out_rows:
        wr.writerow(list(r))
