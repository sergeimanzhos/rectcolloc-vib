#!/bin/bash
# Cl2CO on the NN PES: every run behind Table 1, Figures 2-4 and the PES column of Table 2 of the paper.
# usage: bash production_pes.sh [A|B|I|all]    A: N = 2000, 5000   B: N = 10000 (about 3.5 GB)   I: intensities (after A)   default all
# Finished runs are skipped, so the script can be restarted. Vmax = 5000 (N = 2000, 5000) / 5500 (N = 10000), V'max = 1150 cm-1, p = 3.
set -e; cd "$(dirname "$0")"; W=results/best_widths_pes_max.json; P=${1:-all}; PY=${PYTHON:-python3}
if [[ $P == A || $P == all ]]; then
$PY run_pes.py 2000  5000 1150 2000,4000,6000,8000,12000        -1 $W 2000 E_N2000
$PY run_pes.py 2000  5000 1150 1000,2000,3000,4000,6000          3 $W 2000 G_N2000
$PY run_pes.py 5000  5000 1150 2500,5000,7500,10000,12500,15000  3 $W 2000 G_N5000 save
$PY run_pes.py 5000  5000 1150 5000,10000,15000,20000,30000     -1 $W 2000 E_N5000
fi
if [[ $P == B || $P == all ]]; then
$PY run_pes.py 10000 5500 1150 2500,5000,7500,10000              3 $W 2000 G_N10000
$PY run_pes.py 10000 5500 1150 10000                             0 $W 2000 G_N10000_p0
$PY run_pes.py 10000 5500 1150 10000,20000,30000,40000          -1 $W 2000 E_N10000
fi
if [[ $P == I || $P == all ]]; then
V=results/pes_maxres/vec_G_N5000_M
for D in dipder dipder_atz dipder_cc_adz; do DIP=$D.npz $PY ir_pes.py ${V}15000.npz 5000 400000; done
for D in dipder dipder_atz;               do DIP=$D.npz $PY ir_pes.py ${V}5000.npz 5000 400000; done
fi
echo "part $P done $(date)"
