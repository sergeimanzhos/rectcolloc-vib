# Reproducing the results of the paper

Paper: [arXiv:2611.28125](https://arxiv.org/abs/2611.28125).

Code revision: tag `v2.0-revision`.

## 1. Software

Python 3.13 with the packages in `environment/requirements.txt`. The DFT steps also need PySCF 2.14.0 and pyscf-dispersion 1.7.0
(`environment/requirements-dft.txt`; Linux, or WSL on Windows).

    python3 -m venv env && . env/bin/activate
    pip install -r environment/requirements.txt

## 2. Codes

**Fixed numerical routines** (run without Claude):

| Step | Cl2CO (`cl2co/`) | LiCO2 (`lico2/`) |
|---|---|---|
| R6 point sequence | `r2.py` | `r2.py` |
| Normal coordinates (Eckart frame) | `coords6.py` | `coords.py` |
| Basis, kinetic energy operator, derivative rows, matrices, eigensolver, residual | `collo6.py` | `collo.py` |
| Collocation runs | `run_pes.py`, `run_dft.py` | `run_rc.py` |
| DFT energies, gradients, dipoles | `colloc_dft.py` | `dft2.py` |
| Intensities | `ir_pes.py`, `ir6.py` | `intens.py` |
| GVPT2 | `vp_dft.py`, `vp_fit.py`, `vp2.py` | `vp_dft_li.py`, `vp_dft_modes.py`, `vp_fit.py`, `vp2_li_hi.py` |

**Parameter searches** (scripted; the selected values are stored, so the searches need not be repeated):

| Parameters | Script |
|---|---|
| Cl2CO on the PES: Gaussian widths | `cl2co/tune_pes_max.py` |
| Cl2CO from DFT points: Gaussian widths | `cl2co/tune_dft_max.py` |
| LiCO2: V'max | `lico2/scan_ec_N10000.py` |
| LiCO2: Vmax, p, Gaussian widths | `lico2/tune_li_max10k.py` (the paper uses the widths reached in the seventh 1% sweep) |

**Steps done with Claude.** Claude (Opus 5.5) wrote the scripts. The authors set the remaining parameters with Claude: N and M, and for Cl2CO
also Vmax, V'max and p (from scans on the PES compared with the reference levels). When the Skill is used for another molecule, Claude writes
the molecule-specific parts and runs the parameter searches.

## 3. Inputs

| Input | File |
|---|---|
| Cl2CO PES; reference levels (Castro et al., Mol. Phys. 115, 1775 (2017)) | `cl2co/fitNN100NNs4.dat`, `cl2co/pes.py`; `cl2co/reference.txt` |
| Cl2CO equilibrium geometry and Hessian; box | `cl2co/eq.npz`; `cl2co/box.npz` |
| Cl2CO DFT points (5000 collocation, 1000 validation per basis set) | `cl2co/dft_{adz,atz}_{c,v}.npz` |
| LiCO2 DFT points (two independent sets per basis set) | `lico2/data/cache_{adz,adz7,atz,atz7}/` |
| LiCO2 reference geometry and normal modes | `lico2/vpt_ff/ff_lico2.npz` |
| GVPT2 stencils | `cl2co/vp_{adz,atz}.npz`, `lico2/vp_{adz,atz}.npz` |
| Experimental data | `cl2co/exp_digitized.csv`, `lico2/experimental_peaks/LiCO2_matrix_IR_band_positions.csv` |

**Points** (R6 indices): collocation from 1, validation from 10,000,000, Gaussian centres from 20,000,000. The boxes are in `cl2co/box.npz` and
`lico2/data/cache_*/box.npz`. The Cl2CO DFT points were selected with the PES (V <= 5000 cm-1 on the PES).

**Quadrature points for the intensities.** Cl2CO on the PES: 400,000 from index 1. Cl2CO from DFT points: 400,000 from index 30,000,000.
LiCO2: 300,000 from index 40,000,000.

## 4. Commands

Finished steps are skipped; move or delete the stored result to recompute it.

| Result | Command |
|---|---|
| Table 1, Figures 2-4, PES column of Table 2 | `bash cl2co/production_pes.sh` (about 2 h on 2 cores, 7 GB of memory) |
| Table 2 and Figure 5, collocation from DFT points | `bash cl2co/production_dft.sh spectrum adz`; the same with `atz` (about 10 min each) |
| Table 2 and Figure 5, GVPT2 | `cd cl2co && python3 vp2.py adz`; the same with `atz` |
| Table 3 and Figure 6, collocation; convergence ranges | `cd lico2 && THREADS=24 WORKERS=10 python3 final_runs.py` (several hours, 7-8 GB per process); then `python3 mkrange.py results/ir_colloc_fmax_adz_N14000.json results/ir_colloc_fmax_adz_N14000_range.json fmax_adz_N14000 fmax_adz_N10000 fmax_adz7_N14000 fmax_adz7_N10000`; the same with `atz` |
| Table 3 and Figure 6, GVPT2 | `cd lico2 && python3 vp2_li_hi.py adz`; the same with `atz` |
| All figures | `bash reproduce/make_figures.sh figures` |
| Comparison of Tables 1-3 with the data files | `python3 reproduce/check_tables.py` |

DFT data (stored in the repository, needed only to regenerate them):

| Data | Command |
|---|---|
| Cl2CO points | `bash cl2co/production_dft.sh points aug-cc-pvdz adz 24`; the same with `aug-cc-pvtz atz` |
| Cl2CO linear dipoles (Figure 4) | `cd cl2co && python3 dipder.py aug-cc-pvdz dipder.npz`; `python3 dipder.py aug-cc-pvtz dipder_atz.npz`; `python3 dipder_cc.py aug-cc-pvdz dipder_cc_adz.npz` |
| Cl2CO GVPT2 stencil | `cd cl2co && python3 vp_dft.py aug-cc-pvdz adz`; the same with `aug-cc-pvtz atz` |
| LiCO2 reference geometry and modes | `cd lico2/vpt_ff && python3 ff.py lico2` |
| LiCO2 points | `lico2/dft2.py` (commands in the header of the script) |
| LiCO2 GVPT2 stencil | `cd lico2 && python3 vp_dft_li.py aug-cc-pvdz adz`; `python3 vp_dft_li.py aug-cc-pvtz atz && python3 vp_dft_modes.py aug-cc-pvtz atz` |

## 5. Final data file behind each table and figure

| Item | File |
|---|---|
| Table 1, Figures 2 and 3 | `cl2co/results/pes_maxres/E_N*.json` (energies only), `G_N*.json` (with derivatives) |
| Table 2, PES | `cl2co/results/pes_maxres/ir_G_N5000_M5000_dipder_atz.json` |
| Table 2 and Figure 5, collocation from DFT points | `cl2co/results/ir_dftw_dft_{adz,atz}_M5000_dipfit_{adz,atz}_d4.json` |
| Table 2 and Figure 5, GVPT2 | `cl2co/vpt2_{adz,atz}.json` |
| Table 3 and Figure 6, collocation | `lico2/results/ir_colloc_fmax_{adz,atz}_N14000.json` |
| Table 3 and Figure 6, GVPT2 | `lico2/vpt2_{adz,atz}_hi.json` |
| Figure 1 | `cl2co/eq.npz`, `cl2co/vp_{adz,atz}.npz`; `lico2/data/cache_{adz,atz}/qmin.npy`; orbitals: `lico2/orb_inplane.py` |
| Figure 4 | `cl2co/results/pes_maxres/ir_G_N5000_M*.json`, `cl2co/exp_digitized.csv` |
| Convergence of the LiCO2 levels | `lico2/results/fmax_*.json`, `ir_colloc_fmax_{adz,atz}_N14000_range.json` |
| All levels (Supporting Information) | `cl2co/results/*.xlsx`, `lico2/results/*.xlsx` |
