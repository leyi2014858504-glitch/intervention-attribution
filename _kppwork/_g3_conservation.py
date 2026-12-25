"""G3 elemental-conservation check on the closed-box cb05_Main.f90 run.

Reads the cb05_t0.dat / cb05_tend.dat dumps written by cb05_Main.f90
(TSTART=0, TEND=86400 s, DT=1800 s, fixed photolysis, 298 K, no emissions,
deposition or dilution) and computes the total carbon and total nitrogen
closure errors.

The carbon and nitrogen count tables are the standard lumped CB05/SORG
counts (PAR = 2.5 C; SOA tracers inherit the carbon count of their parent;
XO2N and all inorganic/radical species carry no N/C beyond the explicit
carriers below).  The script also verifies these vectors against the
stoichiometric matrix of the mechanism: N is an exact invariant, whereas
the lumped CB05/SORG carbon stoichiometry is not atom-balanced.

Usage:
    python _g3_conservation.py [--t0 PATH] [--tend PATH] [--eqn PATH]
                               [--out PATH]
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
DEFAULT_T0 = ROOT / "g3" / "cb05_t0.dat"
DEFAULT_TEND = ROOT / "g3" / "cb05_tend.dat"
DEFAULT_EQN = ROOT / "cb05_sorg_aq.eqn"
DEFAULT_OUT = ROOT.parent / "results_conservation.txt"

# Nitrogen carriers in CB05 (XO2N is an NO-to-NO2 converter and carries no N).
N_COUNTS = {
    "NO": 1, "NO2": 1, "NO3": 1, "N2O5": 2, "HNO3": 1, "HONO": 1,
    "PNA": 1, "PAN": 1, "PANX": 1, "OPAN": 1, "NTR": 1, "XO2N": 0,
}

# Carbon carriers: standard lumped-species carbon counts, including SOA
# tracers (each tracer inherits the parent carbon count).
C_COUNTS = {
    "CO": 1, "CH4": 1, "PAR": 2.5, "ETH": 2, "ETHA": 2, "ETOH": 2,
    "MEOH": 1, "FORM": 1, "ALD2": 2, "ALDX": 3, "MEO2": 1, "MEPX": 1,
    "HCO3": 1, "FACD": 1, "C2O3": 2, "PAN": 3, "PACD": 2, "AACD": 2,
    "CXO3": 3, "PANX": 2, "ROR": 2, "OLE": 2, "IOLE": 4, "TOL": 7,
    "CRES": 7, "TO2": 7, "OPEN": 4, "CRO": 3, "MGLY": 3, "XYL": 8,
    "ISOP": 5, "ISPD": 5, "TERP": 10, "HUM": 10, "LIM": 10, "OCI": 10,
    "APIN": 10, "BPIN": 10, "TER": 10, "ALKH": 10, "PAH": 10, "ROOH": 1,
    "NTR": 2, "OPAN": 3, "XO2": 1, "XO2N": 1,
    "TOLAER1": 7, "TOLAER2": 7, "CSLAER": 7, "XYLAER1": 8, "XYLAER2": 8,
    "ISOAER1": 5, "ISOAER2": 5, "TERPAER": 10, "HUMAER": 10,
    "LIMAER1": 10, "LIMAER2": 10, "OCIAER1": 10, "OCIAER2": 10,
    "APINAER1": 10, "APINAER2": 10, "APINAER3": 10, "APINAER4": 10,
    "BPINAER1": 10, "BPINAER2": 10, "BPINAER3": 10, "BPINAER4": 10,
    "BPINAER5": 10, "TERAER1": 10, "TERAER2": 10, "ALKHAER1": 10,
    "PAHAER1": 10, "PAHAER2": 10,
}

FORCING = {"FSRC", "FBCK", "FSNK"}


def load_dump(path: Path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    n = int(lines[0])
    names, vals = [], {}
    for ln in lines[1:1 + n]:
        p = ln.split()
        names.append(p[0])
        vals[p[0].upper()] = float(p[1])
    return names, vals


def _parse_side(side: str) -> dict[str, float]:
    terms: dict[str, float] = {}
    side = re.sub(r"\{[^}]*\}", " ", side)  # drop {+ O2} / {+ M} spectators
    for raw in side.split("+"):
        tok = raw.strip()
        if not tok:
            continue
        m = re.match(r"^(-?\d*\.?\d+(?:[dD][-+]?\d+)?)\s+(.+)$", tok)
        if m:
            coef = float(m.group(1).replace("d", "e").replace("D", "e"))
            name = m.group(2).strip()
        else:
            coef, name = 1.0, tok
        name = name.split()[0].strip()
        if name.lower() in ("hv", "m"):
            continue
        terms[name.upper()] = terms.get(name.upper(), 0.0) + coef
    return terms


def parse_mechanism(path: Path, species: list[str]):
    idx = {s.upper(): i for i, s in enumerate(species)}
    text = path.read_text(encoding="utf-8", errors="replace")
    text = re.sub(r"//.*", "", text)
    text = re.sub(r"#.*", "", text)
    cols, reactions = [], []
    for chunk in text.split(";"):
        if "=" not in chunk:
            continue
        body = chunk.split(":", 1)[0]
        if "=" not in body:
            continue
        lhs, rhs = body.split("=", 1)
        lhs = lhs.split(">", 1)[-1]
        col = np.zeros(len(species))
        for name, coef in _parse_side(lhs).items():
            if name in idx:
                col[idx[name]] -= coef
        for name, coef in _parse_side(rhs).items():
            if name in idx:
                col[idx[name]] += coef
        if np.any(col):
            cols.append(col)
            reactions.append(" ".join(body.split()))
    return np.column_stack(cols), reactions


def atom_vector(species: list[str], table: dict[str, float]) -> np.ndarray:
    return np.array([float(table.get(s.upper(), 0.0)) for s in species])


def reaction_residuals(S: np.ndarray, species: list[str], m: np.ndarray):
    act = []
    for j in range(S.shape[1]):
        nz = np.nonzero(S[:, j])[0]
        if not any(species[i].upper() in FORCING for i in nz):
            act.append(j)
    res = S[:, act].T @ m
    return act, res


def total(m: np.ndarray, vals: dict[str, float], species: list[str]) -> float:
    return float(sum(m[i] * vals[s.upper()] for i, s in enumerate(species)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--t0", type=Path, default=DEFAULT_T0)
    ap.add_argument("--tend", type=Path, default=DEFAULT_TEND)
    ap.add_argument("--eqn", type=Path, default=DEFAULT_EQN)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    names, t0 = load_dump(args.t0)
    names_end, tend = load_dump(args.tend)
    if names != names_end:
        raise SystemExit("species order differs between t0 and tend")
    species = names

    mN = atom_vector(species, N_COUNTS)
    mC = atom_vector(species, C_COUNTS)

    S, reactions = parse_mechanism(args.eqn, species)
    act, resN = reaction_residuals(S, species, mN)
    _, resC = reaction_residuals(S, species, mC)
    n_bad_N = int(np.sum(np.abs(resN) > 1e-9))
    n_bad_C = int(np.sum(np.abs(resC) > 1e-9))

    N0 = total(mN, t0, species)
    N1 = total(mN, tend, species)
    C0 = total(mC, t0, species)
    C1 = total(mC, tend, species)
    relN = (N1 - N0) / N0
    relC = (C1 - C0) / C0

    # Gas-phase carbon only, for diagnostics: omit SOA tracer species.
    aer = [s for s in species if "AER" in s.upper()]
    mCg = mC.copy()
    for i, s in enumerate(species):
        if s in aer:
            mCg[i] = 0.0
    Cg0 = total(mCg, t0, species)
    Cg1 = total(mCg, tend, species)
    relCg = (Cg1 - Cg0) / Cg0
    Caer1 = C1 - Cg1

    lines = []
    lines.append("G3 elemental conservation check (closed 24-h box, cb05_Main.f90)")
    lines.append(f"t0:   {args.t0}")
    lines.append(f"tend: {args.tend}")
    lines.append(f"eqn:  {args.eqn}")
    lines.append(f"species: {len(species)}; active chemical reactions: {len(act)} "
                 f"({S.shape[1]} total, {S.shape[1] - len(act)} forcing excluded)")
    lines.append("")
    lines.append("Stoichiometric check of the element vectors on active reactions")
    lines.append(f"  N: unbalanced reactions {n_bad_N}/{len(act)}, "
                 f"max |S^T m| = {np.abs(resN).max():.3e}, "
                 f"norm = {np.linalg.norm(resN):.3e}")
    lines.append(f"  C: unbalanced reactions {n_bad_C}/{len(act)}, "
                 f"max |S^T m| = {np.abs(resC).max():.3f}, "
                 f"norm = {np.linalg.norm(resC):.3f}")
    lines.append("")
    lines.append("Total nitrogen (molecules/cm3)")
    lines.append(f"  t0   = {N0:.12e}")
    lines.append(f"  tend = {N1:.12e}")
    lines.append(f"  dN   = {N1 - N0:+.6e}")
    lines.append(f"  relative closure error = {relN:+.6e}  ({relN * 100:+.6e} %)")
    lines.append("")
    lines.append("Total carbon, gas + SOA tracers (standard lumped-species C counts, molecules C/cm3)")
    lines.append(f"  t0   = {C0:.12e}")
    lines.append(f"  tend = {C1:.12e}")
    lines.append(f"  dC   = {C1 - C0:+.6e}")
    lines.append(f"  relative closure error = {relC:+.6e}  ({relC * 100:+.3f} %)")
    lines.append(f"  carbon in SOA tracers at tend = {Caer1:.6e} ({Caer1 / C1 * 100:.2f}% of tend C)")
    lines.append(f"  gas-phase-only (no SOA tracers): t0 = {Cg0:.12e}, tend = {Cg1:.12e}, "
                 f"relative = {relCg:+.6e} ({relCg * 100:+.3f} %)")
    text = "\n".join(lines) + "\n"
    args.out.write_text(text, encoding="utf-8")
    print(text, end="")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
