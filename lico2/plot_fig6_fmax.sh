#!/bin/bash
# Figure 6: LiCO2 spectra, collocation (N = 14000, first point set) up, GVPT2 down.  Output: ${OUTSTEM}.png and ${OUTSTEM}_log.png
set -e
cd "$(dirname "$0")"
export MPLCONFIGDIR=$(mktemp -d); echo "font.family: DejaVu Sans" > $MPLCONFIGDIR/matplotlibrc
COMPACT=1 XMIN=250 XMAX=2200 FIGW=9.75 FIGH=2.75 FONT=12 ${PYTHON:-python3} plot_summary.py ${OUTSTEM:-../figures/fig6} \
  "results/ir_colloc_fmax_adz_N14000.json:collocation, B3LYP-D3(BJ)/aug-cc-pVDZ, N = 14000, M = 12248:C0:-" \
  "results/ir_colloc_fmax_atz_N14000.json:collocation, B3LYP-D3(BJ)/aug-cc-pVTZ, N = 14000, M = 11690:C3:-." "|" \
  "vpt2_adz_hi.json:GVPT2, B3LYP-D3(BJ)/aug-cc-pVDZ:C0:-" "vpt2_atz_hi.json:GVPT2, B3LYP-D3(BJ)/aug-cc-pVTZ:C3:-."
