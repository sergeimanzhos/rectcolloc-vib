#!/bin/bash
# Figures 1-6 of the paper from the final data files.   usage: bash reproduce/make_figures.sh OUTDIR [1 2 3 4 5 6]
# Figure 1, bottom panels (SOMO/LUMO) needs PySCF with dftd3; everything else needs numpy and matplotlib only. Fonts may differ
# from the published panels; the data do not.
set -e; ROOT=$(cd "$(dirname "$0")/.." && pwd); mkdir -p "$1"; OUT=$(cd "$1" && pwd); shift; W=${*:-1 2 3 4 5 6}; PY=${PYTHON:-python3}
P=results/pes_maxres; R=results
export MPLCONFIGDIR=$(mktemp -d)                       # Figures 2-4 of the paper use Inter (if installed), the others DejaVu Sans
font() { echo "font.family: ${FONT_FAMILY:-$1}" > $MPLCONFIGDIR/matplotlibrc; }
for f in $W; do case $f in 2|3|4) font "Inter, DejaVu Sans";; *) font "DejaVu Sans";; esac; case $f in
1) (cd $ROOT/cl2co && $PY mol_cl2co.py $OUT/fig1_top_left.png)
   (cd $ROOT/lico2 && $PY mol_lico2.py atz $OUT/fig1_top_right.png
    $PY -c "import pyscf" 2>/dev/null && $PY orb_inplane.py $OUT/fig1_bottom.png || echo "PySCF not found: Figure 1 bottom panels skipped");;
2|3) (cd $ROOT/cl2co && $PY summary_figs.py $P $OUT $f);;
4) (cd $ROOT/cl2co && EXP=exp_digitized.csv $PY plot_ir_mirror.py $OUT/fig4 \
      "$P/ir_G_N5000_M15000_dipder.json:B3LYP/aug-cc-pVDZ, M = 15000:#1043bb:-" "$P/ir_G_N5000_M15000_dipder_atz.json:B3LYP/aug-cc-pVTZ, M = 15000:#e49800:--" \
      "$P/ir_G_N5000_M15000_dipder_cc_adz.json:CCSD(T)/aug-cc-pVDZ, M = 15000:#0f7938:-" "$P/ir_G_N5000_M5000_dipder.json:B3LYP/aug-cc-pVDZ, M = 5000:#c50073:--");;
5) (cd $ROOT/cl2co && $PY plot_vpt2.py $OUT/fig5 "vpt2_adz.json:GVPT2, B3LYP/aug-cc-pVDZ:C0:-" "vpt2_atz.json:GVPT2, B3LYP/aug-cc-pVTZ:C3:--" "|" \
      "$R/ir_dftw_dft_adz_M5000_dipfit_adz_d4.json:collocation, B3LYP/aug-cc-pVDZ points, N = 5000, M = 5000:C2:-" \
      "$R/ir_dftw_dft_atz_M5000_dipfit_atz_d4.json:collocation, B3LYP/aug-cc-pVTZ points, N = 5000, M = 5000:C1:--");;
6) OUTSTEM=$OUT/fig6 bash $ROOT/lico2/plot_fig6_fmax.sh;;
esac; done; ls -l $OUT
