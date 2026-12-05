"""Stability of the PI loops with harmonic resonant terms (prewarped, phase lead lead*h*we*Ts), per axis:
z axes: R at we (k_r=1500) + 5we + 7we (k=500); d and q axes: R at 12we (k=500). Spectral radius vs speed."""
import json
import numpy as np
from sim6 import P, GAINS
Ts = 1 / P["fc"]; Rs = P["Rs"]; p = P["p"]; G = GAINS["GA"]; WC = 5.0; LEAD = 1.5


def rho(L, kp, ki, terms):
    """terms: list of (k, w_h, lead_phi, prewarped w). States: i, u_prev, xi, then 2 per resonant."""
    a = np.exp(-Rs * Ts / L); b = (1 - a) / Rs; n = 3 + 2 * len(terms)
    A = np.zeros((n, n)); A[0, 0] = a; A[0, 1] = b
    A[1, 0] = -kp; A[1, 2] = 1; A[2, 0] = -Ts * ki; A[2, 2] = 1
    for j, (k, wh, phi) in enumerate(terms):
        ia, ib = 3 + 2 * j, 4 + 2 * j
        A[1, ia] += np.cos(phi); A[1, ib] += -np.sin(phi) * wh          # output with phase lead
        A[ia, 0] = -Ts * k; A[ia, ia] = 1 - 2 * Ts * WC; A[ia, ib] = -Ts * wh ** 2
        A[ib, :] = Ts * A[ia, :]; A[ib, ib] += 1
    return float(np.abs(np.linalg.eigvals(A)).max())


OUT = {}
for rpm in [300, 750, 1500, 2000, 2500, 3000, 3500, 4000, 4500]:
    we = p * rpm * 2 * np.pi / 60
    pw = lambda h: (2 / Ts) * np.sin(h * we * Ts / 2)
    z = rho(P["Lz"], G["kpz"], G["kiz"], [(1500.0, we, 0.0), (500.0, pw(5), LEAD * 5 * we * Ts), (500.0, pw(7), LEAD * 7 * we * Ts)])
    z0 = rho(P["Lz"], G["kpz"], G["kiz"], [(1500.0, we, 0.0), (500.0, pw(5), 0.0), (500.0, pw(7), 0.0)])
    d = rho(P["Ld"], G["kpdq"], G["kidq"], [(500.0, pw(12), LEAD * 12 * we * Ts)])
    q = rho(P["Lq"], G["kpdq"], G["kidq"], [(500.0, pw(12), LEAD * 12 * we * Ts)])
    q0 = rho(P["Lq"], G["kpdq"], G["kidq"], [(500.0, pw(12), 0.0)])
    OUT[rpm] = dict(z=z, z_nolead=z0, d=d, q=q, q_nolead=q0)
    print(rpm, {k: round(v, 5) for k, v in OUT[rpm].items()})
json.dump(OUT, open("results_res_harm_stability.json", "w"), indent=1)
