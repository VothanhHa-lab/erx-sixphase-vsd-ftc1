"""Review M7: discrete-time stability of the post-fault z current loop (PI-GA + resonant term R(s)).
Per z axis, sampled at Ts = 1/fc, ZOH plant L di/dt = u - R i, one-period computation delay, PI with forward-Euler
integrator, resonant term discretized by the semi-implicit Euler rule exactly as in sim_ftc.py.
Outputs: closed-loop spectral radius, phase and gain margins and peak sensitivity versus speed for several L_z.
Writes results_review_m7.json and fig_zloop_stability.pdf"""
import json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sim6 import P, GAINS

Ts = 1 / P["fc"]; R = P["Rs"]; p = P["p"]
KR, WC = 1500.0, 5.0


def loop(L, kp, ki, we, kr=KR, wc=WC, res=True):
    a = np.exp(-R * Ts / L); b = (1 - a) / R
    # state x = [i, u_prev, xi, ra, rb]; input r
    # u_k = kp e + xi + ra,  e = r - i
    A = np.zeros((5, 5)); Bv = np.zeros(5)
    # i_{k+1} = a i + b u_prev
    A[0, 0] = a; A[0, 1] = b
    # u_prev_{k+1} = u_k = kp(r - i) + xi + ra
    A[1, 0] = -kp; A[1, 2] = 1; A[1, 3] = 1 if res else 0; Bv[1] = kp
    # xi_{k+1} = xi + Ts ki (r - i)
    A[2, 0] = -Ts * ki; A[2, 2] = 1; Bv[2] = Ts * ki
    if res:
        # ra_{k+1} = ra + Ts (kr e - 2 wc ra - we^2 rb) ; rb_{k+1} = rb + Ts ra_{k+1}
        A[3, 0] = -Ts * kr; A[3, 3] = 1 - 2 * Ts * wc; A[3, 4] = -Ts * we ** 2; Bv[3] = Ts * kr
        A[4, :] = Ts * A[3, :]; A[4, 4] += 1; Bv[4] = Ts * Bv[3]
    else:
        A[3, 3] = 1; A[4, 4] = 1     # unused states, decoupled (eigenvalue 1 removed below)
    return A, Bv, a, b


def open_loop(L, kp, ki, we, res=True, N=20000, kr=KR):
    """L(z) = C(z) z^-1 P(z) on the unit circle, returns (w, Lz)"""
    a = np.exp(-R * Ts / L); b = (1 - a) / R
    w = np.logspace(0, np.log10(np.pi / Ts * 0.999), N); z = np.exp(1j * w * Ts)
    Pz = b / (z - a)
    Cz = kp + Ts * ki / (z - 1)
    if res:
        # semi-implicit Euler: ra' = ra + Ts(kr e - 2wc ra - we^2 rb); rb' = rb + Ts ra'
        # transfer e -> ra (output used at the same step)
        A2 = np.array([[1 - 2 * Ts * WC, -Ts * we ** 2], [Ts * (1 - 2 * Ts * WC), 1 - Ts ** 2 * we ** 2]])
        B2 = np.array([Ts * kr, Ts ** 2 * kr]); C2 = np.array([1.0, 0.0])
        Rz = np.array([C2 @ np.linalg.solve(zz * np.eye(2) - A2, B2) for zz in z])
        Cz = Cz + Rz
    return w, Cz * Pz / z


def margins(w, Lw):
    mag = np.abs(Lw); ph = np.unwrap(np.angle(Lw))
    S = 1 / np.abs(1 + Lw)
    # phase margin at the highest gain crossover
    idx = np.where(np.diff(np.sign(mag - 1)) != 0)[0]
    pm = None; wc = None
    if len(idx):
        i = idx[-1]; pm = float(np.degrees(np.angle(Lw[i])) + 180.0); pm = (pm + 180) % 360 - 180; wc = float(w[i])
    # gain margin at phase -180 crossings above the resonance
    ang = np.degrees(np.angle(Lw)); j = np.where((np.abs(ang) > 179) & (w > 2 * 1257))[0]
    gm = float(-20 * np.log10(mag[j].max())) if len(j) else None
    return pm, wc, gm, float(20 * np.log10(S.max()))


rpms = np.r_[300, 500, 750, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500]
G = GAINS["GA"]; GC = GAINS["CONV"]
cases = {"GA, L_z=0.30 mH": (0.30e-3, G["kpz"], G["kiz"]),
         "GA, L_z=0.10 mH (gains unscaled)": (0.10e-3, G["kpz"], G["kiz"]),
         "GA, L_z=0.05 mH (gains unscaled)": (0.05e-3, G["kpz"], G["kiz"]),
         "GA, L_z=0.05 mH (gains scaled)": (0.05e-3, G["kpz"] * 0.05 / 0.30, G["kiz"] * 0.05 / 0.30),
         "GA, L_z=0.05 mH (gains and k_r scaled)": (0.05e-3, G["kpz"] * 0.05 / 0.30, G["kiz"] * 0.05 / 0.30, KR * 0.05 / 0.30),
         "CONV, L_z=0.30 mH": (0.30e-3, GC["kpz"], GC["kiz"])}
OUT = {}
for name, cs_ in cases.items():
    L, kp, ki = cs_[:3]; krr = cs_[3] if len(cs_) > 3 else KR
    rows = []
    for rpm in rpms:
        we = p * rpm * 2 * np.pi / 60
        A, Bv, a, b = loop(L, kp, ki, we, kr=krr)
        rho = float(np.abs(np.linalg.eigvals(A)).max())
        # tracking of the post-fault reference at +-we (steady-state gain of r -> i)
        z = np.exp(1j * we * Ts)
        Hr = np.linalg.solve(z * np.eye(5) - A, Bv)[0]
        w, Lw = open_loop(L, kp, ki, we, N=6000, kr=krr)
        pm, wcr, gm, Spk = margins(w, Lw)
        rows.append(dict(rpm=int(rpm), rho=rho, track_gain=float(abs(Hr)), track_phase_deg=float(np.degrees(np.angle(Hr))),
                         pm=pm, wc=wcr, gm=gm, Speak_dB=Spk))
    # without resonant term (healthy operation)
    A0, _, _, _ = loop(L, kp, ki, 0.0, res=False)
    ev0 = np.abs(np.linalg.eigvals(A0[:3, :3])).max()
    w0, L0 = open_loop(L, kp, ki, 0.0, res=False, N=6000); pm0, wc0, gm0, S0 = margins(w0, L0)
    OUT[name] = dict(rows=rows, rho_healthy=float(ev0), healthy=dict(pm=pm0, wc=wc0, gm=gm0, Speak_dB=S0))
    print(name, "healthy PM", pm0, "wc", wc0, "GM", gm0, "Speak", S0)
    print(name, "healthy rho %.4f" % ev0)
    for r in rows:
        print("  %5d rpm  rho %.4f  |T(we)| %.4f  ph %.2f  PM %s  wc %s  GM %s  Speak %.1f dB" % (
            r["rpm"], r["rho"], r["track_gain"], r["track_phase_deg"], None if r["pm"] is None else round(r["pm"], 1),
            None if r["wc"] is None else round(r["wc"]), None if r["gm"] is None else round(r["gm"], 1), r["Speak_dB"]))
# sensitivity of kr: largest stable kr at 1500 rpm, GA 0.30 mH
L, kp, ki = cases["GA, L_z=0.30 mH"][:3]; we = p * 1500 * 2 * np.pi / 60; krs = np.r_[500, 1000, 1500, 2000, 3000, 4000, 6000, 8000]
OUT["kr_scan_1500rpm"] = [dict(kr=float(k), rho=float(np.abs(np.linalg.eigvals(loop(L, kp, ki, we, kr=k)[0])).max())) for k in krs]
print(OUT["kr_scan_1500rpm"])
json.dump(OUT, open("results_review_m7.json", "w"), indent=1)

fig, ax = plt.subplots(1, 3, figsize=(7.2, 3.0))
for name, o in OUT.items():
    if not isinstance(o, dict) or "rows" not in o: continue
    r = o["rows"]; x = [q["rpm"] for q in r]
    ax[0].plot(x, [q["rho"] for q in r], marker="o", ms=3, label=name)
    ax[1].plot(x, [q["pm"] if q["pm"] is not None else np.nan for q in r], marker="o", ms=3)
    ax[2].plot(x, [q["Speak_dB"] for q in r], marker="o", ms=3)
ax[0].axhline(1, color="k", lw=0.6, ls="--"); ax[0].set_ylabel("spectral radius"); ax[0].set_ylim(0.98, 1.21)
ax[1].set_ylabel("phase margin (deg)"); ax[2].set_ylabel("peak sensitivity (dB)")
for a_ in ax: a_.set_xlabel("speed (rpm)"); a_.grid(alpha=0.3)
fig.legend(*ax[0].get_legend_handles_labels(), fontsize=6.5, loc="lower center", ncol=3, frameon=False)
for k, a_ in enumerate(ax): a_.set_title("(%s)" % "abc"[k], fontsize=8)
fig.tight_layout(rect=(0, 0.14, 1, 1)); fig.savefig("../fig_zloop_stability.pdf"); print("saved")
