#!/bin/bash
# Build /root/kppa = the ANCHORING backend: the 4 x 6h driver with the eight
# physical knobs (PHOT_SCALE, PAR/TOL/XYL/ISOP_FACTOR and the PAR/TOL/XYL
# emission fractions incl. the background split) exposed on the namelist.  This
# is what _fit_anchor.py drives; the production 12-player backends have the
# same mechanism but hard-wired fractions.
#
# The knob defaults are the published VOC split: FRAC 55/25/20, no primary PNA
# emission, C_H2O = 5e17, background 50/25/25.
#
# EQUIVALENCE GATE: with every knob at its default the anchor and the shipped
# CO backend must agree to the last digit, because E_CO with COW all ON and
# PM emissions at 1.0 is the same arithmetic.  The script runs the same coalition
# on both trees and diffs v48.
set -e
W=/mnt/d/atmos/_kppwork
R=/root/kppa

rm -rf $R
cp -r /root/kpp6 $R          # mechanism identical, only the driver is swapped
cd $R
rm -f cb05.nml traj.dat state_out.dat run.log
rm -f cb05_Main.f90 cb05_Main.o

cp $W/cb05_Main_kppa.f90 cb05_Main.f90
dos2unix -q cb05_Main.f90
touch cb05_Main.f90

python3 - <<'PY'
s = open('cb05_Main.f90').read()
import re
for pat in (r"FRAC_PAR\s*=\s*0\.55d0", r"FRAC_TOL\s*=\s*0\.25d0", r"FRAC_XYL\s*=\s*0\.20d0",
            r"E_PNA\s*=\s*0\.00d0", r"C_H2O\s*=\s*5\.0d\+17", r"PHOT_SCALE\s*=\s*1\.0d0"):
    assert re.search(pat, s), pat
print("anchor driver checked: knobs at 55/25/20, no PNA, C_H2O = 5e17")
PY

make -f Makefile_cb05 > mka.log 2>&1 || true
grep -qi "error" mka.log && { echo MAKE_FAILED; grep -i -B2 -A4 error mka.log | head -40; exit 1; }
echo MAKE_OK

cat > cb05.nml <<NML
&RUNCFG
  TEND_S = 259200.0,
  DT_S = 300.0,
  EMIS_NOX = 16.0, EMIS_VOC = 12.0, EMIS_ISO = 1.0, EMIS_CO = 40.0,
  NOX_FACTOR = 1.0, VOC_FACTOR = 1.0,
  NOXW = 1.0,1.0,1.0,1.0, VOCW = 1.0,1.0,1.0,1.0,
  WKEND = .FALSE., DUMMYF = .TRUE., CONSTJ = .FALSE., C_H2O = 5.0e17,
  KDIL_DAY = 1500.0, KDIL_NIGHT = 86400.0,
  BG_O3 = 30.0, BG_NO2 = 5.0, BG_NO = 1.0, BG_CO = 120.0,
  BG_VOC = 20.0, BG_ISO = 0.2,
  TMIN_K = 288.0, TMAX_K = 301.0,
/
NML
rm -f traj.dat run.log
timeout 300 ./cb05.exe > run_a.log 2>&1
va=$(awk 'NR>1 && $1>=48 {s+=$2; n++} END {if(n>0) printf "%.6f", s/n}' traj.dat)

# same coalition on the shipped CO backend (COW omitted = all windows ON)
sed 's/NOXW = 1.0,1.0,1.0,1.0, VOCW = 1.0,1.0,1.0,1.0,/NOXW = 1.0,1.0,1.0,1.0, VOCW = 1.0,1.0,1.0,1.0, COW = 1.0,1.0,1.0,1.0,/' \
    cb05.nml > /root/kpp6/cb05.nml
rm -f /root/kpp6/traj.dat
( cd /root/kpp6 && timeout 300 ./cb05.exe > run_eq.log 2>&1 )
v6=$(awk 'NR>1 && $1>=48 {s+=$2; n++} END {if(n>0) printf "%.6f", s/n}' /root/kpp6/traj.dat)

echo "anchor all-on v48=$va   co-backend all-on v48=$v6"
awk -v a="$va" -v b="$v6" 'BEGIN{d=a-b; if(d<0)d=-d; printf "|diff| = %.6f\n", d}'
