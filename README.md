# erx-sixphase-vsd-ftc1

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24851425.svg)](https://doi.org/10.5281/zenodo.24851425)

Simulation code and data for the manuscript

> P. T. Giang, V. H. Phuong, V. T. Ha, *Open-switch fault diagnosis and fault-tolerant control of a finite-element-modelled
> six-phase interior PMSM drive using the z-plane fault-voltage vector*
> (submitted to Engineering Research Express).

## Contents
| Folder | Content |
|---|---|
| `python/` | Vectorized simulator of the six-phase IPMSM drive (VSD model, extended inverter, PI-GA control, fault-tolerant operation), diagnosis functions and the scripts that produce every table and figure (`run_all.sh`; see `python/README.md`). `results360.json` and `results_review*.json` hold the results used in the paper. |
| `simulink/` | MATLAB/Simulink kit of the same models (diagnosis and fault-tolerant chain), with Python reference results for cross-checking (`HUONG_DAN.md`, Vietnamese). Verified in GNU Octave loop mode against the Python models. `run_paper_figures.m` redraws figure 6 and the fault-tolerant operation figure. |
| `figures_tikz/` | TikZ sources of the block diagrams (figures 3, 4 and 5 of the paper). |
| `data_jmag/` | JMAG-Designer dual-dq finite-element results (flux linkages, torque, differential inductances) of the 100 kW machine used for the calibration. |

## Requirements
Python 3.10+, NumPy, SciPy, Matplotlib. MATLAB R2024a + Simulink (no Simscape) for the kit.

## Status
All results are simulation-based. No hardware-in-the-loop or experimental data are included.

## License
Code: MIT License (see `LICENSE`). Data in `data_jmag/`: CC BY 4.0.

## Citation
See `CITATION.cff`. Archived at Zenodo: https://doi.org/10.5281/zenodo.24851425

| `hil/` | Real-time C implementation of the detector and locators (`vsd_diag.c/.h`), replay harness and HIL test plan. Regenerate `cases.bin` with `python/part27_hil_export.py`, then `gcc -O2 -std=gnu99 test_vsd_diag.c vsd_diag.c -lm`. |
