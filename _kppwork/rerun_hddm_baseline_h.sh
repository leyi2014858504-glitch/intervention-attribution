#!/bin/bash
# Regenerate the production-metric baseline of the city HDDM audit.
#
# The 512-run campaign (sweep_hddm_city_h.sh) stored v_ppb as the plain mean of
# all 5-min trajectory rows with t >= 48 h, whereas the oracle tables and the
# manuscript use the mean of the 24 hourly means for hours 48-71.  The two
# differ by a nearly constant 0.015-0.020 ppb, which contaminates the diagonal
# second difference with -2*eps/delta^2 (about 6-8 ppb per window).
#
# This script re-runs the all-on state and the 32 single-window namelists with
# the production definition and writes
#     _kppwork/hddm_h_base_<label>.csv     (1 row)
#     _kppwork/hddm_h_single_<label>.csv   (32 rows)
# The cross terms need no re-run: a constant offset cancels in the four-point
# difference.  Requires /root/kpp7 and /root/nmlhddm/<label> from
# _gen_hddm_city.py + build_kpp7.sh.
#
# Usage: bash _kppwork/rerun_hddm_baseline_h.sh
set -u
W=/mnt/d/atmos/_kppwork
N=/root/nmlhddm
TMP=/root/hddmfix
NW=8
LABELS=${LABELS:-"dallas_2016w deerpark_2017s"}

AWRK='NR>1{n++;t[n]=$1;o[n]=$2}
END{
  for(h=40;h<=71;h++){s=0;c=0;for(i=1;i<=n;i++) if(t[i]>=h&&t[i]<h+1){s+=o[i];c++} hm[h]=(c>0?s/c:0)}
  s=0;for(h=48;h<=71;h++)s+=hm[h]; printf "%.6f ",s/24;
  best=-1;for(h=48;h<=71;h++){a=0;for(j=h-7;j<=h;j++)a+=hm[j];a/=8;if(a>best)best=a}
  printf "%.6f",best
}'

rm -rf $TMP/chunks $TMP/logs $TMP/base $TMP/*_fix_*.csv /root/kpp7f*
mkdir -p $TMP/chunks $TMP/logs

# all-on baseline
python3 - <<'EOF'
import os, sys
sys.path.insert(0, "/mnt/d/atmos/_kppwork")
from kpp_box import nml_text
from _gen16_city import build_base
for label in ("dallas_2016w", "deerpark_2017s"):
    base, _ = build_base(label)
    cfg = dict(base)
    cfg.update({"NOXW": [1.0] * 8, "VOCW": [1.0] * 8, "COW": [1.0] * 8})
    d = "/root/hddmfix/base"
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "%s.nml" % label), "w", newline="\n").write(nml_text(cfg, "co"))
EOF

for T in $LABELS; do
  cp $TMP/base/$T.nml /root/kpp7/cb05.nml
  ( cd /root/kpp7 && rm -f traj.dat && timeout 120 ./cb05.exe > run.log 2>&1 )
  v=$(awk "$AWRK" /root/kpp7/traj.dat)
  set -- $v
  printf "name,v_ppb,v_mda8\nbase,%s,%s\n" "$1" "$2" > $W/hddm_h_base_$T.csv
  echo "[$T] base d3=$1 mda8=$2"

  ls $N/$T/p*.nml $N/$T/m*.nml > $TMP/chunks/${T}_all.txt
  split -n r/$NW -d -a 2 $TMP/chunks/${T}_all.txt $TMP/chunks/${T}_
  for CF in $TMP/chunks/${T}_[0-9][0-9]; do
    K=${CF##*_}
    ( D=/root/kpp7f$K
      [ -d $D ] || cp -r /root/kpp7 $D
      O=$TMP/${T}_fix_$K.csv
      echo "name,v_ppb,v_mda8" > $O
      while read -r b; do
        nm=$(basename "$b" .nml)
        cp "$b" $D/cb05.nml
        ( cd $D && rm -f traj.dat && timeout 120 ./cb05.exe > run.log 2>&1 )
        v=$(awk "$AWRK" $D/traj.dat)
        set -- $v
        echo "$nm,$1,$2" >> $O
      done < $CF
    ) > $TMP/logs/${T}_$K.log 2>&1 &
  done
  wait
  { echo "name,v_ppb,v_mda8"; cat $TMP/${T}_fix_*.csv | grep "^[pm][0-9]" | sort; } > $W/hddm_h_single_$T.csv
  echo "[$T] single-window rows: $(($(wc -l < $W/hddm_h_single_$T.csv) - 1))"
done
