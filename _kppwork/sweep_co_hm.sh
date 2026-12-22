#!/bin/bash
# n=12 (3 sectors x 4 windows) hourly-mean campaign: store h40..h71 for every
# coalition.  The 24 MDA8 windows are formed in post-processing.
set -u
W=/mnt/d/atmos/_kppwork
N=$W/nmldir_co
NW=${NW:-6}
# Row-at-a-time appends onto the Windows mount stall the loop under load; the
# shards stay on the WSL disk until the campaign finishes.
OUT=${OUT_DIR:-/root/hm_out}
mkdir -p $OUT

if [ "${1:-}" = "runall" ]; then
  ls $N > $W/co_hm_files.txt
  echo "[co-hm] tasks: $(wc -l < $W/co_hm_files.txt)"
  for K in $(seq 1 $NW); do
    awk -v k=$K -v n=$NW 'NR % n == (k % n)' $W/co_hm_files.txt > $W/co_hm_chunk_$K.txt
    [ -d /root/kpp6w$K ] || cp -r /root/kpp6 /root/kpp6w$K
  done
  for K in $(seq 1 $NW); do
    bash "$0" $K > $W/co_hm_worker_$K.out 2>&1 &
  done
  wait
  echo "[co-hm] ALL WORKERS EXITED $(date)"
  cp $OUT/co_hm_v_*.csv $W/ 2>/dev/null && echo "[co-hm] shards copied to $W"
  exit 0
fi

K=$1
D=/root/kpp6w$K
O=$OUT/co_hm_v_$K.csv
P=$OUT/co_hm_prog_$K.txt
HDR="name"
for h in $(seq 40 71); do HDR="$HDR,h$(printf '%02d' $h)"; done
HDR="$HDR,nfail,rc,nrow"
[ -f $O ] || echo "$HDR" > $O
DONE=/root/co_hm_done_$K.txt
grep -o '^[a-z0-9_]*' $O | sort -u > $DONE 2>/dev/null || true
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
  # trajectory and finite hourly means; failed solves are logged and retried.
  ok=1
  [ "$rc" = "0" ] || ok=0
  [ "${nf:-NA}" = "0" ] || ok=0
  [ "${nrow:-0}" = "864" ] || ok=0
  case "$vals" in ""|*NaN*) ok=0 ;; esac
  if [ "$ok" = "1" ]; then
    echo "$nm$vals,${nf},$rc,${nrow}" >> $O
    echo "$nm" >> $DONE
  else
    echo "$nm rc=$rc nfail=${nf:-NA} nrow=${nrow:-0} vals=${vals:-EMPTY} $(date)" >> $W/co_hm_fail_$K.log
  fi
  n=$((n+1))
  [ $((n % 256)) -eq 0 ] && echo "$K: +$n $(date +%H:%M:%S)" >> $P
done < $W/co_hm_chunk_$K.txt
echo "$K: DONE $(date)" >> $P
