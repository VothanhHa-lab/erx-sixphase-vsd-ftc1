# HIL test plan – VSD open-switch diagnosis and diagnosis-triggered FTO

Status: **plan only, not executed.** The C locator (`vsd_diag.c/.h`) reproduces the Python decisions exactly
on the exported test set (416 cases: same alarm sample, same C and V decisions, plausibility accepted for all
single faults); host time 9–13 ns per sample (x86, -O2). State size 400 bytes, no dynamic memory, O(1) per sample
(about 60 floating-point operations and one square root per sample).

## 1. Set-up (proposed)
| Item | Proposal |
|---|---|
| Real-time plant | Typhoon HIL 402 (or OPAL-RT): two 3-phase two-level inverters, isolated neutrals, VSD IPMSM model with JMAG ψf, Ld, Lq; Lz from FEM (0.05–0.10 mH) and, if possible, flux-linkage LUT and no-load harmonics |
| Controller | TI LAUNCHXL-F28379D, 20 kHz control ISR, 10 kHz PWM (12 PWM channels, dead time 2 µs) |
| Signals HIL→DSP | 6 phase currents (analog, ±1000 A full scale → 12-bit ADC), encoder (QEP) |
| Signals DSP→HIL | 12 gate signals; digital outputs: alarm, decided switch (4 bits), plausible, reconfigured |
| Fault injection | HIL gate override: force the selected switch OFF at a scripted time (open switch), keep diode |

## 2. Code on the DSP
1. Existing PI-GA d–q and z loops, voltage allocation with z reserve, inverse VSD, PWM.
2. `vd_step()` called every ISR after the current loop with the six ADC currents, the allocated z voltage command and ω_m.
3. On decision: if `plausible` → disable both gates of leg k̂, enable resonant term (kr scaled with Lz), set post-fault ML z reference and current limit D·Imax; else → disable all gates.
4. Log via DMA to RAM: i_z, u_z*, J, alarm, decision sample (for offline comparison with Python).

## 3. Test matrix
| Block | Conditions | Count |
|---|---|---|
| Threshold calibration | healthy, training speed/load points, measured noise | 64 runs |
| Single faults | 12 switches × {1500, 2500, 3000 rpm} × {0.4, 0.75 load} × 3 rotor angles | 216 |
| Light load | 12 switches × {1500, 3000 rpm} × 0.05 load × 3 | 72 |
| Transients (false alarms) | random speed/load profiles, 30 s each | 20 |
| Wrong isolation | forced wrong leg, same/other set | 24 |
| Double faults / sensor faults | 60 pairs; offset, gain, stuck sensor | 60 + 36 |

## 4. Pass criteria (from the simulation results)
* no false alarm in healthy and transient runs;
* every single fault detected; mean delay within 1.5× the simulated value (≈2 ms at 1500–3000 rpm);
* one-period decisions 100 % correct; gated 2.5 ms V decisions without residual error;
* reconfigured drive: ripple < 1 % of load (scenario A), peak current ≤ 1.05 pu after reconfiguration;
* ISR execution time (control + locator) < 40 µs at 20 kHz.

## 5. Comparison with simulation
Replay the logged HIL currents and commands through `test_vsd_diag.c` and the Python `v_vec/c_vec` to separate
plant-model differences from implementation differences.
