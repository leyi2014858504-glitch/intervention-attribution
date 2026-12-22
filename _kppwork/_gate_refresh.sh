#!/bin/bash
# Recompute the build-gate v48 values for the 5e17 production drivers.
set -u
run8 () {  # $1 dir, $2 label, $3 NOXW(8), $4 VOCW(8), $5 COW(8)
  D=$1
  cd $D || return 1
  cat > cb05.nml <<NML
&RUNCFG
  TEND_S = 259200.0,
  DT_S = 300.0,
  STATE_IN = 'none',
  EMIS_NOX = 16.0, EMIS_VOC = 12.0, EMIS_ISO = 1.0, EMIS_CO = 40.0,
  NOX_FACTOR = 1.0, VOC_FACTOR = 1.0,
  NOXW = $3,
  VOCW = $4,
  COW  = $5,
  WKEND = .FALSE., DUMMYF = .TRUE., CONSTJ = .FALSE., C_H2O = 5.0e17,
  KDIL_DAY = 1500.0, KDIL_NIGHT = 86400.0,
  BG_O3 = 30.0, BG_NO2 = 5.0, BG_NO = 1.0, BG_CO = 120.0,
  BG_VOC = 20.0, BG_ISO = 0.2,
  TMIN_K = 288.0, TMAX_K = 301.0,
/
NML
  rm -f traj.dat run.log
  timeout 300 ./cb05.exe > run.log 2>&1
  v=$(awk 'NR>1 && $1>=48 {s+=$2; n++} END {if(n>0) printf "%.6f", s/n; else printf "NaN"}' traj.dat 2>/dev/null)
  echo "KPP7 $2  v48=$v"
}

D7=""
for d in /root/kpp7 /root/kpp7n1 /root/kpp7n2; do
  [ -x "$d/cb05.exe" ] && { D7=$d; break; }
done
echo "using 8-window dir: $D7"
if [ -n "$D7" ]; then
  A="1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0"
  run8 "$D7" "all_on (m000)" "$A" "$A" "$A"
  run8 "$D7" "NOx W2 off (m002)" "1.0,1.0,0.0,0.0,1.0,1.0,1.0,1.0" "$A" "$A"
  run8 "$D7" "NOx W4 off (m008)" "1.0,1.0,1.0,1.0,1.0,1.0,0.0,0.0" "$A" "$A"
  run8 "$D7" "NOx all off (m015)" "0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0" "$A" "$A"
  run8 "$D7" "VOC all off (m240)" "$A" "0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0" "$A"
  run8 "$D7" "NOx+VOC off (m255)" "0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0" "0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0" "$A"
fi

run4 () {  # $1 dir, $2 label, $3 NOXW(4), $4 VOCW(4)
  D=$1
  cd $D || return 1
  cat > cb05.nml <<NML
&RUNCFG
  TEND_S = 259200.0,
  DT_S = 300.0,
  STATE_IN = 'none',
  EMIS_NOX = 16.0, EMIS_VOC = 12.0, EMIS_ISO = 1.0, EMIS_CO = 40.0,
  NOX_FACTOR = 1.0, VOC_FACTOR = 1.0,
  NOXW = $3, VOCW = $4,
  WKEND = .FALSE., DUMMYF = .TRUE., CONSTJ = .FALSE., C_H2O = 5.0e17,
  KDIL_DAY = 1500.0, KDIL_NIGHT = 86400.0,
  BG_O3 = 30.0, BG_NO2 = 5.0, BG_NO = 1.0, BG_CO = 120.0,
  BG_VOC = 20.0, BG_ISO = 0.2,
  TMIN_K = 288.0, TMAX_K = 301.0,
/
NML
  rm -f traj.dat run.log
  timeout 300 ./cb05.exe > run.log 2>&1
  v=$(awk 'NR>1 && $1>=48 {s+=$2; n++} END {if(n>0) printf "%.6f", s/n; else printf "NaN"}' traj.dat 2>/dev/null)
  echo "KPP6 $2  v48=$v"
}

D6=""
for d in /root/kpp6 /root/kppa; do
  [ -x "$d/cb05.exe" ] && { D6=$d; break; }
done
echo "using 4-window dir: $D6"
if [ -n "$D6" ]; then
  run4 "$D6" "r_sat mask0" "1.0,1.0,1.0,1.0" "1.0,1.0,1.0,1.0"
  run4 "$D6" "r_sat mask3" "0.0,0.0,1.0,1.0" "1.0,1.0,1.0,1.0"
fi
echo GATE_REFRESH_DONE
