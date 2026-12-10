"""Figure fig_three_outcomes.pdf from three_outcomes.npz (see part37_three_outcomes.py)."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "font.family": "serif", "lines.linewidth": 1.5})
D = np.load("three_outcomes.npz")
FS = 20000.0
cols = [("none", "(a) no fault-tolerant action"), ("ftc", "(b) fault-tolerant control (V trigger)"), ("stop", "(c) double fault: safe stop")]
fig, ax = plt.subplots(3, 3, figsize=(7.2, 4.4), sharex=True)
ker = np.ones(20) / 20
for j, (k, title) in enumerate(cols):
    Te = D[k + "_Te"]; wm = D[k + "_wm"]; i = D[k + "_i"]; sf = int(D[k + "_sf"]); dec = int(D[k + "_dec"])
    t = (np.arange(len(Te)) - sf) / FS * 1e3
    s = slice(max(sf - 400, 0), len(Te) - 20)
    ax[0, j].plot(t[s], Te[s], color="#9ecae1", lw=0.6, label="instantaneous")
    ax[0, j].plot(t[s], np.convolve(Te, ker, "same")[s], color="#1f5fa8", lw=1.5, label="1 ms mean")
    ax[1, j].plot(t[s], wm[s] * 60 / 2 / np.pi, color="k", lw=1.5)
    env = np.array([np.abs(i[max(n - 120, 0):n + 1, :]).max() for n in range(i.shape[0])]) / 320.0
    ax[2, j].plot(t[s], env[s], color="k", lw=1.5)
    ax[2, j].axhline(1.0, color="#c0392b", ls="--", lw=1.0)
    for a in ax[:, j]:
        a.axvline(0, color="k", ls=":", lw=1.0)
        if dec > 0: a.axvline((dec - sf) / FS * 1e3, color="#c0392b", ls=":", lw=1.2)
        a.grid(color="k", ls=":", lw=0.3)
    ax[0, j].set_title(title, fontsize=8, loc="left")
    ax[0, j].set_ylim(-20, 175); ax[1, j].set_ylim(0, 2800); ax[2, j].set_ylim(0, 1.15)
ax[0, 0].set_ylabel("torque (N m)"); ax[1, 0].set_ylabel("speed (r/min)"); ax[2, 0].set_ylabel("peak phase current,\none-period max (pu)")
for j in range(3): ax[2, j].set_xlabel("time after fault (ms)")
ax[0, 0].legend(fontsize=6, loc="lower left", framealpha=1)
fig.tight_layout(); fig.savefig("figures/fig_three_outcomes.pdf"); fig.savefig("/tmp/fig_three_outcomes.png", dpi=110)
