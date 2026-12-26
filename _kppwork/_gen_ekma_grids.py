#!/usr/bin/env python3
"""Generate exact KPP/CB05 hourly-MDA8 EKMA grids for the three meteorological/dilution
settings of the manuscript:
  1. Synthetic baseline (hosts r_sat at VOC=12, NOx=16 and r_lim1 at VOC=18, NOx=8)
  2. Dallas 2016 winter (RH_H2O = 70.845%, anchor at VOC=0.50, NOx=2.7312)
  3. Deer Park 2017 summer (fixed C_H2O = 5e17, anchor at VOC=4.2406, NOx=0.50)

Runs inside WSL using /root/kpp7 (exact production 8x3h driver, 300 s step,
hourly MDA8 over h40..71). Uses multiprocessing across 12 isolated worker dirs
/root/kpp7e<1..12> for ~20-30 s total runtime.

Writes /mnt/d/atmos/_kppwork/ekma_grids.npz
"""
import concurrent.futures
import os
import shutil
import subprocess
import sys
import numpy as np

W = "/mnt/d/atmos/_kppwork"
sys.path.insert(0, W)
os.environ["ATMOS_DIR"] = "/mnt/d/atmos"
import kpp_box  # noqa: E402
from _gen16_city import build_base  # noqa: E402

NW = 12


def hourly_mda8_from_file(traj_path):
    hm = {}
    with open(traj_path) as fh:
        next(fh)
        for ln in fh:
            p = ln.split()
            if len(p) < 2:
                continue
            t = float(p[0])
            h = int(t)
            if 40 <= h <= 71:
                hm.setdefault(h, []).append(float(p[1]))
    hm = {h: sum(v) / len(v) for h, v in hm.items()}
    return max(sum(hm[e - 7 + j] for j in range(8)) / 8.0 for e in range(48, 72))


def run_batch(worker_id, jobs):
    wdir = f"/root/kpp7e{worker_id}"
    if not os.path.isdir(wdir):
        shutil.copytree("/root/kpp7", wdir)
    out = []
    nml_path = os.path.join(wdir, "cb05.nml")
    traj_path = os.path.join(wdir, "traj.dat")
    for key, cfg in jobs:
        with open(nml_path, "w") as fh:
            fh.write(kpp_box.nml_text(cfg, "scale"))
        if os.path.exists(traj_path):
            os.remove(traj_path)
        r = subprocess.run(["./cb05.exe"], cwd=wdir, capture_output=True, text=True, timeout=120)
        if r.returncode != 0 or "DONE" not in r.stdout:
            raise RuntimeError(f"Failed {key}: rc={r.returncode} out={r.stdout[-200:]}")
        out.append((key, hourly_mda8_from_file(traj_path)))
    return out


def make_grid(base_cfg, voc_vals, nox_vals, tag):
    jobs = []
    for iv, v in enumerate(voc_vals):
        for inx, nx in enumerate(nox_vals):
            cfg = dict(base_cfg)
            cfg["EMIS_VOC"] = float(v)
            cfg["EMIS_NOX"] = float(nx)
            cfg["NOXW"] = [1.0] * 8
            cfg["VOCW"] = [1.0] * 8
            cfg["COW"] = [1.0] * 8
            jobs.append(((iv, inx), cfg))
    buckets = [[] for _ in range(NW)]
    for k, j in enumerate(jobs):
        buckets[k % NW].append(j)
    Z = np.zeros((len(nox_vals), len(voc_vals)), dtype=float)
    with concurrent.futures.ThreadPoolExecutor(max_workers=NW) as ex:
        futs = [ex.submit(run_batch, wid + 1, b) for wid, b in enumerate(buckets) if b]
        for f in concurrent.futures.as_completed(futs):
            for (iv, inx), val in f.result():
                Z[inx, iv] = val
    print(f"done {tag}: shape={Z.shape} min={Z.min():.3f} max={Z.max():.3f}", flush=True)
    return Z


def main():
    # 1. Synthetic baseline (r_sat: VOC=12, NOx=16; r_lim1: VOC=18, NOx=8)
    syn_base = dict(kpp_box.DEFAULTS)
    syn_voc = np.array([0.0, 1.5, 3.0, 5.0, 7.5, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0])
    syn_nox = np.array([0.0, 1.0, 2.0, 3.5, 5.0, 6.5, 8.0, 10.0, 12.0, 14.0, 16.0, 19.0, 22.0])

    # 2. Dallas 2016 winter (anchor: VOC=0.50, NOx=2.7312, RH_H2O=70.845%)
    dal_base, dal_anch = build_base("dallas_2016w")
    dal_voc = np.array([0.0, 0.25, 0.50, 1.0, 1.5, 2.0, 3.0, 4.0, 5.5, 7.0, 9.0, 12.0])
    dal_nox = np.array([0.0, 0.2, 0.4, 0.7, 1.0, 1.4, 1.8, 2.2, dal_anch["EMIS_NOX"], 3.3, 4.0, 4.8])

    # 3. Deer Park 2017 summer (anchor: VOC=4.2406, NOx=0.50, C_H2O=5e17)
    dp_base, dp_anch = build_base("deerpark_2017s")
    dp_voc = np.array([0.0, 0.5, 1.0, 1.8, 2.6, 3.4, dp_anch["EMIS_VOC"], 5.2, 6.4, 7.8, 9.5, 11.5])
    dp_nox = np.array([0.0, 0.15, 0.30, dp_anch["EMIS_NOX"], 0.80, 1.2, 1.7, 2.3, 3.0, 3.8, 4.8, 6.0])

    Z_syn = make_grid(syn_base, syn_voc, syn_nox, "synthetic")
    Z_dal = make_grid(dal_base, dal_voc, dal_nox, "dallas_2016w")
    Z_dp = make_grid(dp_base, dp_voc, dp_nox, "deerpark_2017s")

    # Sanity-check exact anchor points on grid
    print(f"CHECK r_sat (12,16)  = {Z_syn[10, 6]:.4f}  (oracle 41.8619)")
    print(f"CHECK r_lim1 (18,8)  = {Z_syn[6, 9]:.4f}  (oracle 84.0856)")
    print(f"CHECK dallas (0.5,2.73) = {Z_dal[8, 2]:.4f}  (oracle 26.7776)")
    print(f"CHECK dallas NOx=0      = {Z_dal[0, 2]:.4f}  (oracle m00255 18.5988)")
    print(f"CHECK deerpark (4.24,0.5) = {Z_dp[3, 6]:.4f}  (oracle 30.3736)")
    print(f"CHECK deerpark NOx=0      = {Z_dp[0, 6]:.4f}")

    out = os.path.join(W, "ekma_grids.npz")
    np.savez(
        out,
        syn_voc=syn_voc, syn_nox=syn_nox, Z_syn=Z_syn,
        dal_voc=dal_voc, dal_nox=dal_nox, Z_dal=Z_dal,
        dp_voc=dp_voc, dp_nox=dp_nox, Z_dp=Z_dp,
    )
    print("wrote", out)


if __name__ == "__main__":
    main()
