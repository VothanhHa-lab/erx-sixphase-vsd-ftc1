# Six-phase IPMSM open-switch locator — simulation code

Python (NumPy only) re-implementation of the closed-loop switching model and the
training-free locator described in the manuscript
"Training-free open-switch fault diagnosis and diagnosis-triggered fault-tolerant operation of an
asymmetrical six-phase IPMSM drive using the z-plane fault-voltage vector".
The machine parameters (psi_f = 0.1352 Wb, Ld = 0.512 mH, Lq = 0.652 mH) are calibrated from the JMAG
finite-element model; all paper results use the 360 V design voltage.

## Files
- `sim6.py` — drive model: VSD plant, switching-function inverter with dead time and open-switch
  faults, PI-GA / conventional PI cascade, sensor noise/gain/offset, sensor faults, harmonic back-EMF.
  Optional extended inverter model (`drops=dict(Vce0,rce,Vf0,rd)`, `dcm=True`: device drops and exact
  discontinuous conduction of the faulted leg), field weakening limited to -psi/Ld (`fw=True`, `Vdc=360`), a z-plane voltage reserve (`zres=0.1`),
  speed held during the pre-roll (`speed_fixed="pre"`), and `rec_fault_dv=True` to record the faulted-leg voltage deviation.
  `common.py` sets the configuration of the paper (360 V, extended inverter, FW, held pre-roll of 80 ms).
- `diag.py`, `common.py` — data sets, detector (J_z, threshold, persistence), current centroid,
  fault-voltage vector, decision rule, scoring.
- `part1.py` … `part10.py`, `part7_boundcases.py` — experiment campaigns (write `results360.json`).
- `part11.py` — ideal versus extended inverter model at 360 V (table `tab:ext`, section 4.8) and the step-wise sign check of Proposition 3.
- `part12.py` — Proposition 2: spectral/random-start bias, sharp bound, accuracy prediction (section 4.9).
- `part13.py` — Proposition 3: decomposition of the fault-voltage vector into exact fault term and remainder (writes `vvec_decomp.npz`).
- `sim_ftc.py` — closed loop with on-line detection/location and diagnosis-triggered fault-tolerant operation
  (leg isolation with diode/floating legs, ML/MT/SS post-fault z references, PI + resonant z control, derated limit).
- `ftc_metrics.py` — torque dip, torque error, speed dip, ripple, mean torque, peak current, over-current time, loss ratio.
- `part15.py` — fault-tolerant campaign at 360 V (scenarios A and B, wrong isolation, double faults); `part16_traces.py` — traces of figure fig_ftc.
- `../simulink/` contains the same models for MATLAB/Simulink R2024a, checked against `sim_ftc.py` in GNU Octave (MATLAB-loop mode); it has not yet been run in Simulink.
- `make_figs.py` — all result figures (written to `figures/`).
- `results360.json` — results used in the paper (`results.json`: superseded 700 V campaign, kept for reference).
- `gen_ftc_reference.py` — writes `python_ftc_reference.json` for the Simulink kit.

## Run
```
pip install numpy scipy matplotlib
mkdir -p figures
python part1.py && python part2.py && python part3.py && python part4.py \
 && python part5.py && python part6.py && python part7_boundcases.py && python part8.py && python part9.py && python part10.py \
 && python part11.py && python part12.py && python part13.py \
 && python part15.py && python part16_traces.py && python make_figs.py
```
Total run time is a few minutes on a laptop CPU. All random draws are seeded.
Note: `part5.py` writes the false-alarm traces and part of the margin study; the margin
trade-off table (k_gamma, persistence) is computed from the same runs.
- `data_jmag/` — JMAG dual-dq study (G3 pilot: torque, ripple, per-set flux linkages; 4x4 differential inductance matrix) used in table `tab:jmag` and the set-coupling paragraph; `fig_jmag_flux.pdf` is composed from the JMAG flux-density plots of cases G3P_017 and G3P_019.

`part32_fig_fault_demo.py` draws figure 6 of the paper (fault signature with PI-GA at 0.6 load, both controllers at 0.05 load). Run it after `make_figs.py`, whose first figure is the older two-column version.

Further scripts used in the paper:
- `part28b_fem_lz_tables.py` — accuracy table with the finite-element z-plane inductance (writes `results_fem_lz_tables.json`).
- `part34_m4m5_review.py` — Wilson 95 % intervals and exact McNemar tests on paired decisions; calibration of the centroid gate (writes `results_review_v52_m4m5.json`).
- `part35_m5_ftc_cgated.py` — fault-tolerant chain with the gated current-centroid trigger, scenarios A and B (writes `results_review_v52_m5_ftc.json`).
- `part36_m5_harm_gate.py` — gated centroid and gated fault-voltage vector with the JMAG harmonic back-EMF (writes `results_review_v52_m5_harm.json`).
- `part37_three_outcomes.py`, `part37b_fig_three_outcomes.py` — three outcomes of one open-switch fault (writes `three_outcomes.npz` and figure `fig_three_outcomes.pdf`).
- Intermediate data: `vvec_decomp.npz`, `fa_traces.json`, `ftc_traces.npz`, `bound_cases.npy`, `bound_cases2.npy`, `test_vectors.npz`, `demo.json`.
