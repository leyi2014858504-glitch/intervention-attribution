#!/bin/bash
# Regulatory-style hourly campaign: for every coalition, store the 32 hourly
# mean O3 values for hours 40..71.  The 24 MDA8 windows are then formed in
# post-processing as 8-hour means of hourly values ending at h = 48..71.
set -u
W=/mnt/d/atmos/_kppwork
ROOT=/root/nml16
NW=${NW:-6}
# Campaign output goes to the WSL-native disk: appending one row per coalition
# straight onto the Windows mount stalls the worker loop under sustained load.
# The shards are copied back to _kppwork when the tag finishes.
OUT=${OUT_DIR:-/root/hm_out}
mkdir -p $OUT

if [ "${1:-}" = "runall" ]; then
  TAG=${2:-dallas_2016w}
  N=$ROOT/$TAG
  ls $N > /root/hm_files_$TAG.txt
  echo "[$TAG] tasks: $(wc -l < /root/hm_files_$TAG.txt)"
  for K in $(seq 1 $NW); do
    awk -v k=$K -v n=$NW 'NR % n == (k % n)' /root/hm_files_$TAG.txt > /root/hm_chunk_${TAG}_$K.txt
    [ -d /root/kpp7n$K ] || cp -r /root/kpp7 /root/kpp7n$K
  done
  for K in $(seq 1 $NW); do
    bash "$0" "$TAG" "$K" > $W/hm_worker_${TAG}_$K.out 2>&1 &
  done
  wait
  echo "[$TAG] ALL WORKERS EXITED $(date)"
  cp $OUT/hm_v_${TAG}_*.csv $W/ 2>/dev/null && echo "[$TAG] shards copied to $W"
  exit 0
fi

TAG=$1
K=$2
N=$ROOT/$TAG
D=/root/kpp7n$K
O=$OUT/hm_v_${TAG}_$K.csv
P=$OUT/hm_prog_${TAG}_$K.txt
HDR="name"
for h in $(seq 40 71); do HDR="$HDR,h$(printf '%02d' $h)"; done
HDR="$HDR,nfail,rc,nrow"
[ -f $O ] || echo "$HDR" > $O
DONE=/root/hm_done_${TAG}_$K.txt
grep -o '^m[0-9]*' $O | sort -u > $DONE 2>/dev/null || true
n=0
while read -r b; do
  nm=${b%.nml}
  grep -qx "$nm" $DONE && continue
  cp $N/$b $D/cb05.nml
  cd $D
  rm -f traj.dat run.log
  timeout 120 ./cb05.exe > run.log 2>&1
  rc=$?
  nf=$(grep -o 'NFAIL=[ ]*[0-9]*' run.log | tr -dc '0-9')
  nrow=$(awk 'END{print NR-1}' traj.dat 2>/dev/null)
  vals=$(awk 'NR>1{t[++n]=$1;o[n]=$2}
  END{
    if(n<2){print ""; exit}
    out="";
    for(h=40;h<=71;h++){
      s=0;c=0;
      for(i=1;i<=n;i++) if(t[i]>=h && t[i]<h+1){s+=o[i];c++}
      out=out (c>0 ? sprintf(",%.6f",s/c) : ",NaN");
    }
    print out
  }' traj.dat 2>/dev/null)
  if [ -z "$vals" ]; then
    vals=""
    for h in $(seq 40 71); do vals="$vals,NaN"; done
  fi
  # strict status gate: mark DONE only if rc=0, NFAIL=0, a full 864-step
  # trajectory and finite hourly means.  Failed solves are logged and left out
  # of the table and the DONE ledger so a re-run retries them.
  ok=1
  [ "$rc" = "0" ] || ok=0
  [ "${nf:-NA}" = "0" ] || ok=0
  [ "${nrow:-0}" = "864" ] || ok=0
  case "$vals" in ""|*NaN*) ok=0 ;; esac
  if [ "$ok" = "1" ]; then
    echo "$nm$vals,${nf},$rc,${nrow}" >> $O
    echo "$nm" >> $DONE
  else
    echo "$nm rc=$rc nfail=${nf:-NA} nrow=${nrow:-0} vals=${vals:-EMPTY} $(date)" >> $W/hm_fail_${TAG}_$K.log
  fi
  n=$((n+1))
  [ $((n % 512)) -eq 0 ] && echo "$K: +$n $(date +%H:%M:%S)" >> $P
done < /root/hm_chunk_${TAG}_$K.txt
echo "$K: DONE $(date)" >> $P
