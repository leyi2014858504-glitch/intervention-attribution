#!/usr/bin/env python3
"""CO mass share by interaction order:  f_CO(k) = 1 - M_8(k)/M_12(k).

Premise (must hold to solver precision): the n=8 game is the sub-lattice of the
n=12 game obtained by leaving all four CO windows ON (and pairing the 3-h
windows of the n=16 table into 6-h blocks).  For a CO-free coalition A,
m_12(A) = m_8(A) exactly (Mobius inversion is local: every B subset of A is
also CO-free, and v_12(B) = v_8(B) there).  Hence

    M_12(k) = sum_{|A|=k} |m_12(A)|          (all 12 players)
    M_8(k)  = sum_{|A|=k, CO-free} |m_8(A)|
    M_12(k) - M_8(k) = mass at order k carried by CO-touching dividends

and f_CO(k) = 1 - M_8(k)/M_12(k) is the CO-touching share of order-k mass
(unweighted order mass M, the definition used in the manuscript).  The
Shapley-weighted variant W(k) = sum |m|/k is also reported for reference.

Context number: the COUNT share of CO-touching terms at order k is
1 - C(8,k)/C(12,k); if CO were a generic-strength sector, f_CO(k) should
track that count share.  How far below it f_CO(k) sits measures CO weakness.

Zero chemistry runs -- released oracle tables only.
Writes results_co_share.txt
"""
import csv
import glob
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SCEN = ("r_sat", "r_lim1")


def mobius_fast(vals, n):
    f = list(vals)
    for i in range(n):
        bit = 1 << i
        for mask in range(1 << n):
            if mask & bit:
                f[mask] -= f[mask ^ bit]
    return f


def mass_by_order(vals, n):
    """(M(k), W(k)) in ppb, k=1..n: unweighted and Shapley-weighted mass."""
    m = mobius_fast(vals, n)
    M = [0.0] * (n + 1)
    W = [0.0] * (n + 1)
    for mask in range(1, 1 << n):
        k = bin(mask).count("1")
        M[k] += abs(m[mask])
        W[k] += abs(m[mask]) / k
    return M, W


def read_simple(path, col, keep):
    """name '<scen>_m<mask>' -> {scen: {mask: v}}"""
    out = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            name = row.get("name", "")
            if "_m" not in name:
                continue
            s, _, ms = name.rpartition("_m")
            if s not in keep:
                continue
            v = row.get(col, "")
            if v in ("", "NaN"):
                continue
            try:
                out.setdefault(s, {})[int(ms)] = float(v)
            except ValueError:
                continue
    return out


def read_n16(scen, col):
    v = {}
    with open(os.path.join(HERE, "n16_vh_%s_m8.csv" % scen)) as fh:
        for row in csv.DictReader(fh):
            val = row.get(col, "")
            if val not in ("", "NaN"):
                v[int(row["name"][1:])] = float(val)
    return v


def read_co12(col):
    out = {}
    for p in sorted(glob.glob(os.path.join(HERE, "co_vh_m8_*.csv"))):
        part = read_simple(p, col, SCEN)
        for s, d in part.items():
            out.setdefault(s, {}).update(d)
    return out


def embed8(m8):
    m16 = 0
    for j in range(4):
        if (m8 >> j) & 1:
            m16 |= 1 << (2 * j) | 1 << (2 * j + 1)
        if (m8 >> (4 + j)) & 1:
            m16 |= 1 << (8 + 2 * j) | 1 << (8 + 2 * j + 1)
    return m16


def load_pair(col):
    """-> {scen: (v8, v12)} for the given metric column."""
    v12all = read_co12(col)
    out = {}
    for s in SCEN:
        v16 = read_n16(s, col)
        v8 = {m: v16[embed8(m)] for m in range(256)}
        out[s] = (v8, v12all[s])
    return out


def main():
    L = []
    add = L.append
    add("CO-touching share of spectral mass by order:  f_CO(k) = 1 - M_8(k)/M_12(k)")
    add("M = order mass sum_{|A|=k}|m(A)| in ppb (manuscript definition);")
    add("W = Shapley-weighted mass sum_{|A|=k}|m(A)|/|A| (reference).")
    add("n=8 = 6-h sub-lattice of n=16 (paired 3-h windows); n=12 = co_vh_m8_*.")
    add("Premise re-verified below on the CO-free coalitions.")
    for metric, col in (("MDA8", "v_mda8"), ("d3_mean", "v_ppb")):
        pairs = load_pair(col)
        add("")
        add("=" * 78)
        add("metric = %s" % metric)
        add("=" * 78)
        for s in SCEN:
            v8, v12 = pairs[s]
            dmax, n_cf = 0.0, 0
            for m12, val in v12.items():
                if (m12 >> 8) != 0:
                    continue
                n_cf += 1
                dmax = max(dmax, abs(val - v8[m12 & 0xFF]))
            add("")
            add("scenario %s  [%s]  CO-free coalitions checked: %d"
                % (s, metric, n_cf))
            add("  sub-lattice gate: max|v12(CO-on) - v8| = %.3e ppb  %s"
                % (dmax, "OK" if dmax < 1e-4 else "!! PREMISE FAILS"))
            vals8 = [v8[m] for m in range(256)]
            vals12 = [v12[m] for m in range(4096)]
            M8, W8 = mass_by_order(vals8, 8)
            M12, W12 = mass_by_order(vals12, 12)
            add("  %5s %11s %11s %9s | %11s %11s %9s | %11s" %
                ("k", "M_8(k)", "M_12(k)", "f_CO(k)", "W_8(k)", "W_12(k)",
                 "f_CO_W(k)", "count share"))
            totM = [0.0, 0.0]
            totW = [0.0, 0.0]
            for k in range(1, 13):
                cnt = 1.0 - math.comb(8, k) / math.comb(12, k) if k <= 8 else 1.0
                if k <= 8:
                    fM = 1.0 - M8[k] / M12[k] if M12[k] > 0 else float("nan")
                    fW = 1.0 - W8[k] / W12[k] if W12[k] > 0 else float("nan")
                    add("  %5d %11.4f %11.4f %8.2f%% | %11.4f %11.4f %8.2f%% | %10.2f%%"
                        % (k, M8[k], M12[k], 100 * fM, W8[k], W12[k], 100 * fW, 100 * cnt))
                    totM[0] += M12[k] - M8[k]
                    totW[0] += W12[k] - W8[k]
                else:
                    add("  %5d %11s %11.4f %8s | %11s %11.4f %8s | %10.2f%%"
                        % (k, "-", M12[k], "100%*", "-", W12[k], "100%*", 100 * cnt))
                    totM[0] += M12[k]
                    totW[0] += W12[k]
                totM[1] += M12[k]
                totW[1] += W12[k]
            add("  (* for k>8 every order-k coalition must touch CO: f_CO = 1 by counting)")
            add("  TOTAL mass share touching CO: %.2f%%  (M-based, manuscript formula)"
                % (100 * totM[0] / totM[1]))
            add("  TOTAL W-weighted share touching CO: %.2f%%  (reference)"
                % (100 * totW[0] / totW[1]))
    txt = "\n".join(L)
    print(txt)
    with open(os.path.join(ROOT, "results_co_share.txt"), "w") as fh:
        fh.write(txt + "\n")
    print("\nwrote results_co_share.txt")


if __name__ == "__main__":
    main()
