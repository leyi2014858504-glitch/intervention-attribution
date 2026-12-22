#!/bin/bash
# Re-run the diagnostics that used to read the superseded 5e18 tables.
set -u
cd /mnt/d/atmos
for s in _kppwork/_ladder_cum.py _kppwork/_co_share.py _kppwork/_cum_share.py \
         _kppwork/_shapley_taylor.py _kppwork/_realism_check.py \
         _kppwork/_single_vs_joint.py _kppwork/_tail_impute.py; do
  echo "=== $s ==="
  python3 "$s" > /mnt/d/atmos/_kppwork/an_$(basename "$s").log 2>&1
  echo "rc=$? $(tail -1 /mnt/d/atmos/_kppwork/an_$(basename "$s").log)"
done
echo ALL_DONE
