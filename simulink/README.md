# MATLAB/Simulink kit (MATLAB R2024a)

Same models as the Python simulator in `python/`: asymmetrical six-phase IPMSM in VSD form with the JMAG-calibrated parameters
(psi_f = 0.1352 Wb, Ld = 0.512 mH, Lq = 0.652 mH), 360 V DC link, PI-GA control with a z-plane voltage reserve.
Only MATLAB and Simulink are needed (no Simscape).

- Diagnosis model: `run_erx_campaign` builds `erx_sixphase.slx` (`build_erx_model`), calibrates the threshold, runs the test set and calls `compare_with_python`.
- Fault-tolerant model: `run_ftc_campaign` builds the FTC model (`build_erx_ftc_model`) and calls `compare_ftc_with_python` against `python_ftc_reference.json`.
- `run_paper_figures` redraws figures 6 and 7 of the paper.

**Status.** The kit was checked against `python/sim6.py` and `python/sim_ftc.py` in GNU Octave in MATLAB-loop mode
(`use_simulink = false`): decided switch, decision sample and isolated leg identical in all compared cases, torque differences below 1e-11 N m (after a safe stop the torques are compared by mean and RMS).
It has not yet been run in Simulink. A Vietnamese guide with all options is in `HUONG_DAN.md`.
