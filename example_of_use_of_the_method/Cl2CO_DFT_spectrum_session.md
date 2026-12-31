# Example session: the IR spectrum of Cl2CO from DFT points with the `rectangular-collocation-vib` skill

This file shows how a user works with the skill (`skill/rectangular-collocation-vib/SKILL.md`) to get a vibrational
spectrum: what the user asks, and what Claude answers and does at each step.

It is a condensed version of the Cl2CO calculation in this repository. The user requests are written as a new user would
phrase them, and Claude's replies are shortened; the settings, commands and numbers are those of the scripts and result
files in `cl2co/`.

---

### User

> I would like to compute the spectrum of Cl2CO using DFT.

### Claude

I'll compute the vibrational levels and the IR spectrum of Cl2CO by rectangular collocation directly on DFT points:
energy, gradient and dipole at every point, no fitted potential.

This machine has 2 cores, and one B3LYP/aug-cc-pVDZ energy + gradient + dipole of Cl2CO takes about 10 s here. A
production run needs about 6000 points (collocation + validation), so about 17 h here, or about 1 h on a 48-core
workstation. The points are independent, so they can be computed anywhere and in pieces; every point is cached as
soon as it is done.

**Please give me:**
1. Functional and basis set.
2. Isotopologue.
3. Number of levels (`nev`).
4. Basis size N and the energy limit of the point region, Vmax.

**Defaults I'll use unless you say otherwise:**
- Coordinates: Eckart-frame dimensionless normal coordinates. Basis: Gaussians. Kinetic energy: exact, by 5-point
  Cartesian finite differences, h = 10⁻³ bohr.
- Potential-gradient rows in addition to the energy rows (the DFT gradient costs little more than the energy).
- The dipole is saved at every point, so the intensities need no extra DFT.
- A fixed set of validation points, never used in the fit, for the residual check.
- PySCF: grid level 3, `conv_tol` = 10⁻¹⁰, gradients with grid response, no reorientation (`symmetry = False`).

This repository already has a neural-network PES for Cl2CO (`cl2co/pes.py`). I'd use it only to set up the
calculation: its normal coordinates, its basis centres, and a cheap pre-screening of the points, so that no DFT is
spent on points above Vmax. All energies, gradients and dipoles in the collocation come from DFT. (Without such a
PES, the skill uses the DFT Hessian for the coordinates and a polynomial surrogate for the pre-screening.)

---

### User

> B3LYP/aug-cc-pVDZ, ³⁵Cl₂¹²C¹⁶O, 100 levels, N = 5000, Vmax = 5000 cm⁻¹. Go ahead.

### Claude

Started. Setup:

| Item | Setting |
|---|---|
| DFT | B3LYP/aug-cc-pVDZ, PySCF, grid level 3, `conv_tol` 10⁻¹⁰, `conv_tol_grad` 10⁻⁶, gradients with grid response |
| Reference energy | B3LYP/aug-cc-pVDZ minimum, E₀ = −1033.7840144379 Eh |
| Coordinates | Eckart-frame dimensionless normal coordinates of the NN-PES minimum |
| Basis | N = 5000 Gaussians, centres from the R6 sequence with V ≤ Ec = 1150 cm⁻¹, widths tuned on the DFT points (below) |
| Collocation points | R6 sequence, V ≤ 5000 cm⁻¹; M = 2500 first, then 5000 |
| Rows | energy rows + gradient rows weighted by (1 − V/Vmax)³ |
| Validation | 1000 points from a separate stretch of the R6 sequence (from index 10,000,000) |
| Eigenpairs | 100, shift-invert around 2250 cm⁻¹ |

B3LYP/aug-cc-pVDZ harmonic wavenumbers: ν3 297.1, ν6 432.9, ν2 556.7, ν4 579.2, ν5 818.7, ν1 1862.3 cm⁻¹
(mode order by frequency: ν3, ν6, ν2, ν4, ν5, ν1).

Command (24 processes on a workstation; resumable):
```
bash cl2co/production_dft.sh points aug-cc-pvdz adz 24
```

*(after the points are done)*

**Widths.** I tuned the Gaussian widths with `cl2co/tune_dft_max.py`. Every trial is a full collocation run (N = M = 5000, gradient rows). The
objective J is the largest validation residual over the 100 levels, on the 1000 validation points.
1. A common width β₀ for all modes: J = 537.3 (0.80), 307.5 (0.85), 173.5 (0.90), **165.1 (0.95)**, 248.2 cm⁻¹ (1.00) → β₀ = 0.95.
2. Coordinate descent over the six modes, each width × 0.95 / × 1.05, accepted if J decreases, until a sweep changes
   nothing: J = 113.5 cm⁻¹.
3. The same with × 0.99 / × 1.01: J = 108.8 cm⁻¹.

Result: widths (ν3, ν6, ν2, ν4, ν5, ν1) = 0.8309, 0.9288, 0.9776, 0.9875, 1.0684, 0.9499.

**Levels** (cm⁻¹, above the ZPE):

| | M = 2500 | M = 5000 |
|---|---|---|
| ZPE | 2264.35 | 2264.45 |
| ν3 | 294.68 | 294.55 |
| ν6 | 429.36 | 429.25 |
| ν2 | 549.61 | 549.43 |
| ν4 | 573.77 | 573.82 |
| 2ν3 | 588.89 | 588.92 |
| ν3 + ν6 | 723.19 | 723.17 |
| ν5 | 803.49 | 803.68 |
| validation residual, median of 100 levels | 80.2 | 46.0 |
| validation residual, max of 100 levels | 218.7 | 108.8 |

Source: `cl2co/results/dftw_dft_adz_M5000.json`. From M = 2500 to 5000 these levels move by at most 0.2 cm⁻¹, and the residuals halve.
There are no reference levels for the DFT surface, so the validation residual and the change with M are the checks of accuracy.

---

### User

> Now compute the IR spectrum and compare it with GVPT2 at the same level of theory.

### Claude

**Dipole surface:** a degree-4 polynomial fitted to the B3LYP dipoles at the 5000 collocation points
(`fit_dip.py adz 4`). RMS error on the 1000 validation points: 1.3 × 10⁻⁵, 9.4 × 10⁻⁵ and 5.0 × 10⁻⁵ au for the
three components, the same as on the fit points.

**Intensities:** transition dipoles from the collocation wavefunctions, integrated on a dense grid with the Eckart
volume element (`ir6.py`).

**GVPT2:** numerical GVPT2 on a quartic force field and dipole surface from 135 B3LYP/aug-cc-pVDZ calculations at
the B3LYP minimum (`vp_dft.py`, `vp_fit.py`, `vp2.py`).

| Band | Collocation E | Collocation A | GVPT2 E | GVPT2 A |
|---|---|---|---|---|
| ν3 | 294.55 | 0.23 | 294.44 | 0.23 |
| ν6 | 429.25 | 1.78 | 429.17 | 1.80 |
| ν2 | 549.43 | 16.22 | 549.31 | 16.27 |
| ν4 | 573.82 | 4.57 | 573.73 | 4.58 |
| ν5 | 803.68 | 462.10 | 803.15 | 461.54 |
| 2ν5 | 1591.27 | 9.83 | 1588.35 | 14.60 |
| ν1 | 1847.71 | 305.17 | 1846.41 | 323.82 |
| ZPE | 2264.45 | | 2264.36 | |

E in cm⁻¹ above the ZPE, A in km/mol. Sources: `cl2co/results/ir_dftw_dft_adz_M5000_dipfit_adz_d4.json`,
`cl2co/vpt2_adz.json`.

---

### User

> Do the same with aug-cc-pVTZ on my workstation, and plot both spectra against GVPT2.

### Claude

On the workstation (48 cores), with 24 processes of 2 threads each:
```
bash cl2co/production_dft.sh points aug-cc-pvtz atz 24     # DFT points
bash cl2co/production_dft.sh spectrum atz                  # collocation, dipole surface, intensities
```
The aTZ run uses the widths tuned on the aDZ data.

*(after the run)*

| Band | Collocation E | Collocation A | GVPT2 E | GVPT2 A |
|---|---|---|---|---|
| ν3 | 293.72 | 0.29 | 293.68 | 0.29 |
| ν6 | 431.29 | 2.73 | 431.23 | 2.73 |
| ν2 | 547.40 | 16.86 | 547.24 | 16.93 |
| ν4 | 580.91 | 4.72 | 580.92 | 4.73 |
| ν5 | 795.18 | 462.07 | 794.86 | 461.57 |
| 2ν5 | 1574.81 | 8.78 | 1572.70 | 12.43 |
| ν1 | 1849.91 | 251.36 | 1849.76 | 332.14 |
| ZPE | 2265.18 | | 2265.07 | |

B3LYP/aug-cc-pVTZ; E in cm⁻¹ above the ZPE, A in km/mol. Sources:
`cl2co/results/ir_dftw_dft_atz_M5000_dipfit_atz_d4.json`, `cl2co/vpt2_atz.json`.

![Cl2CO IR spectra: collocation on B3LYP aug-cc-pVDZ and aug-cc-pVTZ points vs GVPT2](../figures/fig5.png)

Log-scale version: `figures/fig5_log.png`.

---

### User

> Put all levels and intensities into an Excel file.

### Claude

Done: `cl2co/results/Cl2CO_aDZ_aTZ_collocation_vs_VPT2.xlsx`. It has seven sheets:
- Levels (energy order)
- Matched by label
- Collocation aDZ, Collocation aTZ: the 99 levels above the ZPE, with assignment, harmonic-oscillator weight,
  symmetry, validation residual, and energy and intensity at M = 2500 and 5000
- GVPT2 aDZ, GVPT2 aTZ
- Notes: methods, settings, sources

---

## Files used in this example

| Step | Script | Output |
|---|---|---|
| DFT at the points | `cl2co/colloc_dft.py`, `cl2co/rebuild_npz.py` | `cl2co/dft_{adz,atz}_c.npz` (collocation points), `cl2co/dft_{adz,atz}_v.npz` (validation points) |
| Collocation | `cl2co/run_dft.py` (uses `collo6.py`, `coords6.py`) | `cl2co/results/dftw_dft_{adz,atz}_M5000.json` |
| Width tuning | `cl2co/tune_dft_max.py` | `cl2co/results/best_widths_dft_adz_max.json`, `cl2co/results/tune_dft_adz_max.log` |
| Dipole surface, intensities | `cl2co/fit_dip.py`, `cl2co/ir6.py` | `cl2co/dipfit_{adz,atz}_d4.npz`, `cl2co/results/ir_dftw_dft_*_dipfit_*_d4.json` |
| GVPT2 | `cl2co/vp_dft.py`, `cl2co/vp_fit.py`, `cl2co/vp2.py` | `cl2co/vpt2_{adz,atz}.json` |
| DFT points; collocation and spectrum | `cl2co/production_dft.sh` | |
