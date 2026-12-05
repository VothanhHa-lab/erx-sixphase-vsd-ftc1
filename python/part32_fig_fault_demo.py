"""Figure fig_fault_demo (paper figure 6): open upper switch of phase A at 40 ms, 3000 rpm, 1 A noise.
Left: PI-GA at 0.6 of rated torque. Right: PI-GA and conventional PI at 0.05 of rated torque,
with the one-period running means of the z current and of the z voltage command."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *
R = load_res(); gam = R["gamma1"]
sim = {}
for load in [0.6, 0.05]:
    for g in ["CONV", "GA"]:
        c = dict(rpm=np.array([3000.]), load=np.array([load]), fault=np.array([1]), noise=np.ones(1))
        m, ex = simulate(c, seed=9, t_pre=0.03, t_fault=0.04, t_run=0.08, gains=g, rec_extra=True)
        m2, uz = simulate(c, seed=9, t_pre=0.03, t_fault=0.04, t_run=0.08, gains=g, return_u=True)
        z = zcur(m)[0]
        sim[(load, g)] = dict(z=z, J=np.nan_to_num(jz(zcur(m))[0]), Te=ex["Te"][0], iph=ex["iph"].transpose(1, 2, 0)[0], uz=uz[0])
Nw = int(round(FS / (3000 / 60 * 4)))
def runmean(x): return np.convolve(x, np.ones(Nw) / Nw, mode="full")[:len(x)]
post = slice(900, 1600)
for k, d in sim.items():
    print(k, "zRMS %.1f A, |mean i_z| %.1f A, |mean u_z*| %.1f V, ripple %.1f Nm" % (
        np.sqrt((abs(d["z"][post]) ** 2).mean()), np.abs(runmean(d["z"]))[post].mean(), np.abs(runmean(d["uz"]))[post].mean(), np.ptp(d["Te"][post])))
t = np.arange(1600) / FS * 1e3; CG, CC = "#1f5fa8", "k"
plt.rcParams.update({"font.size": 8, "font.family": "serif"})
fig, ax = plt.subplots(4, 2, figsize=(7.0, 7.6), sharex=True)
d = sim[(0.6, "GA")]
for k, (lab, col) in enumerate(zip("abc", ["#1f77b4", "#ff7f0e", "#2ca02c"])): ax[0, 0].plot(t, d["iph"][:, k], lw=1.5, color=col, label="$i_%s$" % lab)
ax[1, 0].plot(t, d["z"].real, lw=1.5, label="$i_{z1}$"); ax[1, 0].plot(t, d["z"].imag, lw=1.5, label="$i_{z2}$")
ax[2, 0].plot(t, d["J"], "k", lw=1.5, label="$J_z$"); ax[2, 0].axhline(gam, color="#c0392b", ls="--", lw=1.5, label=r"$\gamma$")
ax[3, 0].plot(t, sim[(0.6, "CONV")]["Te"], color=CC, lw=1.5, label="conventional PI"); ax[3, 0].plot(t, d["Te"], color=CG, lw=1.5, label="PI-GA")
for g, col, lab in [("CONV", CC, "conventional PI"), ("GA", CG, "PI-GA")]:
    e = sim[(0.05, g)]
    ax[0, 1].plot(t, e["z"].real, color=col, lw=1.5, label=lab)
    ax[1, 1].plot(t, np.abs(runmean(e["z"])), color=col, lw=1.5, label=lab)
    ax[2, 1].plot(t, np.abs(runmean(e["uz"])), color=col, lw=1.5, label=lab)
    ax[3, 1].plot(t, e["Te"], color=col, lw=1.5, label=lab)
ax[0, 0].set_title("PI-GA, 0.6 of rated torque", loc="left"); ax[0, 1].set_title("both controllers, 0.05 of rated torque", loc="left")
for a_, yl in zip(ax[:, 0], ["set ABC (A)", "$z$ current (A)", "$J_z$ (A)", "$T_e$ (N m)"]): a_.set_ylabel(yl)
for a_, yl in zip(ax[:, 1], ["$i_{z1}$ (A)", r"$|\bar{i}_z|$ (A)", r"$|\bar{u}^*_z|$ (V)", "$T_e$ (N m)"]): a_.set_ylabel(yl)
for a_ in ax.flat: a_.axvline(40, color="k", ls=":", lw=1.5); a_.grid(alpha=0.25)
for j in range(2): ax[3, j].set_xlabel("time (ms)")
for a_, loc in [(ax[0, 0], "upper left"), (ax[1, 0], "lower left"), (ax[2, 0], "upper left"), (ax[3, 0], "lower left"), (ax[0, 1], "upper left"), (ax[1, 1], "upper left")]: a_.legend(fontsize=7, loc=loc)
for i, l in enumerate("abcdefgh"): ax.flat[i].text(-0.2, 1.02, l, transform=ax.flat[i].transAxes, fontweight="bold")
fig.tight_layout(); fig.savefig("figures/fig_fault_demo.pdf")
