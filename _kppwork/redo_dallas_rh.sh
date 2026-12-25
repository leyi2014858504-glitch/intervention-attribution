#!/bin/bash
# Full Dallas re-anchor chain: new namelists -> 65,536-run hourly oracle ->
# HDDM 512 + production-metric baseline/singles.  Run AFTER _fit_anchor.py has
# written results_fit_dallas_2016w.txt with RH_H2O=70.845.
set -e
W=/mnt/d/atmos/_kppwork
echo "=== $(date) regenerate n16 namelists ==="
python3 $W/_gen16_city.py dallas_2016w

echo "=== $(date) clear stale shards ==="
rm -rf /root/kpp7n*
rm -f /root/hm_out/hm_v_dallas_2016w_*.csv /root/hm_done_dallas_2016w_* $W/hm_v_dallas_2016w_*.csv

echo "=== $(date) 65k hourly campaign ==="
NW=12 bash $W/sweep_hm.sh runall dallas_2016w

echo "=== $(date) build oracle tables ==="
python3 $W/_hourly_tables.py dallas_2016w

echo "=== $(date) HDDM namelists + 512 runs ==="
python3 $W/_gen_hddm_city.py dallas_2016w
rm -rf /root/kpp7f*
rm -f /root/hm_out/hddm_h_v_dallas_2016w_*.csv /root/hddmh_done_dallas_2016w_* $W/hddm_h_v_dallas_2016w_*.csv
LABELS=dallas_2016w bash $W/sweep_hddm_city_h.sh runall

echo "=== $(date) production-metric base + singles ==="
LABELS=dallas_2016w bash $W/rerun_hddm_baseline_h.sh
echo "=== $(date) REDO_DALLAS_DONE ==="
