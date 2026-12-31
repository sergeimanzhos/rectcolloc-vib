#!/bin/bash
# Cl2CO directly from DFT points: collocation columns of Table 2 and Figure 5.
# usage: bash production_dft.sh points BASIS TAG NPROC   DFT energies, gradients, dipoles at 5000 collocation and 1000 validation points
#        bash production_dft.sh spectrum TAG             collocation (N = 5000, M = 2500 and 5000), dipole surface, intensities
# e.g.   bash production_dft.sh points aug-cc-pvtz atz 24   (24 processes x 2 threads);   bash production_dft.sh spectrum atz
# The DFT data of the paper are in the repository (dft_*_c.npz, dft_*_v.npz), so "spectrum" runs without any DFT.
# The DFT step is resumable: finished points are kept in dft_TAG_cache*.jsonl.
set -e; cd "$(dirname "$0")"; PY=${PYTHON:-python3}
case $1 in
points) BAS=$2; TAG=$3; NP=${4:-1}
  for k in $(seq 0 $((NP-1))); do NT=2 SHARD=$k/$NP MAXC=5000 MAXV=1000 $PY colloc_dft.py $BAS $TAG > log_${TAG}_$k.txt 2>&1 & done; wait
  $PY rebuild_npz.py $TAG $BAS;;
spectrum) TAG=$2; T=dftw_dft_${TAG}_M5000
  $PY run_dft.py $TAG 5000 5000 3 "2500,5000" $T          # widths: results/best_widths_dft_adz_max.json
  $PY fit_dip.py $TAG 4
  DIP=dipfit_${TAG}_d4.npz $PY ir6.py $T 5000 5000
  mv $T.json ir_${T}_dipfit_${TAG}_d4.json results/;;
*) sed -n 2,8p "$0";;
esac
