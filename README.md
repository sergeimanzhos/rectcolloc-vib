# Rectangular collocation for molecular vibrations with potential derivatives

Codes, data, results and the Claude Skill for: M. Bhateja, T. Carrington Jr., S. Manzhos, "Using potential derivatives to reduce the cost of
rectangular collocation: a general and versatile approach for computational vibrational spectroscopy without a potential energy surface",
[arXiv:2611.28125](https://arxiv.org/abs/2611.28125). The method is described in the paper.

## Contents

| Folder | Content |
|---|---|
| `skill/rectangular-collocation-vib/` | The Skill |
| `example_of_use_of_the_method/` | Example session: the IR spectrum of Cl2CO from DFT points |
| `cl2co/` | Cl2CO: codes, inputs and results, on a neural-network PES and directly from B3LYP points |
| `lico2/` | LiCO2: codes, inputs and results, directly from B3LYP-D3(BJ) points |
| `figures/` | Figures of the paper |
| `reproduce/`, `environment/` | Check of the tables, script for the figures; software versions |

**To reproduce the results of the paper, see [REPRODUCE.md](REPRODUCE.md).**

## Using the Skill for your molecule

1. Install it: copy the folder `skill/rectangular-collocation-vib` to `~/.claude/skills/` (Claude Code), or add it as a skill in the Claude app.
2. Ask in plain language, for example: *"Compute the lowest 100 vibrational levels and the IR spectrum of Cl2CO by rectangular collocation from
   B3LYP/aug-cc-pVDZ points."* Claude asks for what is missing. Needed are the molecule and isotopes, the source of the energies (a PES
   subroutine or an ab initio method and basis set), the number of levels, the basis size N, and the potential cutoff Vmax.
3. Check the result: the convergence with N and M, and the validation residuals that Claude reports.

`example_of_use_of_the_method/Cl2CO_DFT_spectrum_session.md` shows a complete session. A small test runs on a laptop; a production run from ab initio points needs
thousands of single-point calculations and is best done on a workstation or cluster.

## Using the codes without Claude

The scripts in `cl2co/` and `lico2/` are ordinary Python and do not need Claude. For another molecule, start from `lico2/`: change the reference
geometry, masses and normal modes (`vpt_ff/ff.py`, `coords.py`) and the DFT settings (`dft2.py`); the collocation code (`collo.py`, `run_rc.py`)
stays the same for a molecule with the same number of coordinates.

## Notation

Codes and data files write the R6 quasi-random sequence as `r2`, V'max as `ec`, aug-cc-pVDZ and aug-cc-pVTZ as `adz` and `atz`. Modes are
ordered by frequency: nu3, nu6, nu2, nu4, nu5, nu1 for Cl2CO; nu1 to nu6 for LiCO2.
