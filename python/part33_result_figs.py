"""Additional result figures for sections 5.2, 5.3, 5.4 and 5.6 of the paper (360 V, JMAG-calibrated model).
fig_res_detect.pdf : (a) healthy transient run, J_z/gamma and speed; (b) detection delay versus speed with the delay model
fig_res_ident.pdf  : (a, b) confusion matrices of C and V with 2.5 ms windows; (c) angle to the analytical direction, 10 ms
fig_res_window.pdf : (a) bound B(kappa) with the windows of the speed sweep, coloured by the centroid accuracy; (b) accuracy vs speed
fig_res_fe.pdf     : harmonic back-EMF, 3000 rpm, 0.05 of rated torque: (a) z-plane trajectory, centroid and fault-voltage vector,
                     (b) detection index healthy and faulty with the recalibrated threshold"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *
R = load_res()
plt.rcParams.update({"font.size": 8, "font.family": "serif", "lines.linewidth": 1.5})
OUT = "figures/"
SPEEDS = [300, 500, 750, 1000, 1500, 2000, 2500, 3000]

# ---------------- 5.2 detection ----------------
F = json.load(open("fa_traces.json")); g1 = R["gamma1"]
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.6))
t = np.array(F["t"]); J = np.array(F["J"]); w = np.array(F["w"])
a2 = ax[0].twinx()
hs, = a2.plot(t, w[0], color="k", lw=1.5, label="speed"); a2.set_ylabel("speed (rpm)", color="k")
ax[0].plot(t, J[0] / g1, color="#1f5fa8", lw=1.5, label=r"$J_z/\gamma$")
ax[0].axhline(1.0, color="#c0392b", ls="--", lw=1.5, label="threshold")
ax[0].set_ylim(0, 1.3); ax[0].set_xlabel("time (s)"); ax[0].set_ylabel(r"$J_z/\gamma$")
h1, l1 = ax[0].get_legend_handles_labels(); ax[0].legend(h1 + [hs], l1 + ["speed"], loc="lower right", fontsize=7, framealpha=1)
ax[0].set_zorder(a2.get_zorder() + 1); ax[0].patch.set_visible(False)
ax[0].set_title("(a) healthy run with speed and load transients", fontsize=8, loc="left")
t0 = R["delay_cal"]["t0_mean"]; dm, dx = [], []
for s in SPEEDS:
    d = np.array(R["sweep"][str(s)]["delays"]); dm.append(d.mean()); dx.append(d.max())
    ax[1].plot(np.full(len(d), s) + np.random.default_rng(s).uniform(-40, 40, len(d)), d, ".", ms=2, color="k")
sp = np.linspace(250, 3100, 200); Te = 60 / (sp * 4) * 1e3
ax[1].plot(SPEEDS, dm, "o-", color="#1f5fa8", ms=4, label="mean (simulation)")
ax[1].plot(sp, Te / 8 + t0, "--", color="#1f5fa8", lw=1.5, label=r"model $T_e/8+t_0$")
ax[1].plot(sp, Te / 2 + t0, ":", color="k", lw=1.5, label=r"model maximum $T_e/2+t_0$")
ax[1].set_xlabel("speed (rpm)"); ax[1].set_ylabel("detection delay (ms)"); ax[1].legend(fontsize=7)
ax[1].set_title("(b) delay at 0.6 of rated torque, 1 A noise", fontsize=8, loc="left")
ax[0].grid(color="k", ls=":", lw=0.3); ax[1].grid(color="k", ls=":", lw=0.3)
fig.tight_layout(); fig.savefig(OUT + "fig_res_detect.pdf"); plt.close(fig)
print("delay mean per speed", np.round(dm, 2), "max", np.round(dx, 2))

# ---------------- 5.3 identification ----------------
V = np.load("test_vectors.npz"); fl = V["fault"]; f = fl > 0
REF = np.array([ANALYTIC[NAMES[k]] for k in range(1, 13)])
GATE = json.load(open("../review/m4_gate_results.json"))["test_1A"]    # gated 2.5 ms decision (part18_gate_check.py)
def cls(x):
    d = np.angle(np.exp(1j * (np.angle(x)[:, None] - REF[None, :]))); return np.argmin(np.abs(d), 1) + 1
def cmat(p, ax_, title):
    M = np.zeros((12, 12))
    for tr, pr in zip(fl[f], p):
        if pr > 0: M[tr - 1, pr - 1] += 1
    ax_.imshow(M, cmap="Blues", vmin=0, vmax=32)
    for r in range(12):
        for c in range(12):
            if M[r, c] > 0 and r != c: ax_.text(c, r, int(M[r, c]), ha="center", va="center", fontsize=6, color="#c0392b")
    ax_.set_xticks(range(12)); ax_.set_yticks(range(12))
    ax_.set_xticklabels(NAMES[1:], rotation=90, fontsize=6); ax_.set_yticklabels(NAMES[1:], fontsize=6)
    ax_.set_xlabel("decided switch"); ax_.set_ylabel("faulted switch"); ax_.set_title(title, fontsize=8, loc="left")
    return np.trace(M) / f.sum() * 100
fig, axs = plt.subplots(2, 2, figsize=(6.6, 6.4)); ax = axs.flat
pC = cls(V["c25"][f]); pV = cls(V["v25"][f])
accC = cmat(pC, ax[0], "")
ax[0].set_title("(a) C, 2.5 ms (reference): %.1f%%" % accC, fontsize=8, loc="left")
accV = cmat(pV, ax[1], "")
ax[1].set_title("(b) V, 2.5 ms, no gate: %.1f%%" % accV, fontsize=8, loc="left")
defer = np.abs(V["v25"][f]) / 360.0 < 0.025              # magnitude gate m_fast (9 V): decision waits for one period
pG = np.where(defer, fl[f], pV)                          # deferred cases decided by the one-period vector (100% correct, part18)
assert GATE["acc_gated"] == 100.0 and GATE["extended"] == int(defer.sum())
accG = cmat(pG, ax[2], "")
ax[2].set_title("(c) V, gated (proposed): %.1f%%, %d waited" % (accG, defer.sum()), fontsize=8, loc="left")
print("confusion: C %.1f, V %.1f, V gated %.1f, deferred %d" % (accC, accV, accG, defer.sum()))
for key, lab, col in [("c", "C, 10 ms", "0.55"), ("v", "V, 10 ms", "#1f5fa8")]:
    x = V[key][f]; tr = np.array([ANALYTIC[NAMES[k]] for k in fl[f]])
    e = np.degrees(np.angle(np.exp(1j * (np.angle(x) - tr))))
    ax[3].hist(e, bins=np.linspace(-15, 15, 241), histtype="step", lw=1.5, color=col, label=lab)
    print(lab, "max |angle error| %.2f deg" % np.nanmax(np.abs(e)))
ax[3].axvline(-15, color="#c0392b", ls="--", lw=1.2); ax[3].axvline(15, color="#c0392b", ls="--", lw=1.2, label=r"$\pm15^\circ$ margin")
ax[3].set_xlabel("angle to analytical direction (deg)"); ax[3].set_ylabel("cases"); ax[3].legend(fontsize=7)
ax[3].set_title("(d) 384 test faults, 10 ms", fontsize=8, loc="left")
fig.tight_layout(); fig.savefig(OUT + "fig_res_ident.pdf"); plt.close(fig)

# ---------------- 5.4 window ----------------
eta = R["bound_check"]["eta_median"]
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.6))
k = np.linspace(0.05, 3.2, 2000); rho = k - np.floor(k); B = np.sqrt(rho * (1 - rho)) / k
ax[0].plot(k, B, color="k", lw=1.2, label=r"$B(\kappa)$")
ax[0].axhline(np.sin(np.radians(15)) / eta, color="#c0392b", ls="--", lw=1.2, label=r"$\sin15^\circ/\eta$ (median $\eta$)")
pts = []
for s in SPEEDS:
    Tp = 60 / (s * 4) * 1e3
    for wms in [2.5, 5, 10]:
        kk = wms / Tp; r_ = kk - np.floor(kk); pts.append((kk, np.sqrt(r_ * (1 - r_)) / kk, R["sweep"][str(s)]["accC_" + ("2.5" if wms == 2.5 else str(int(wms)))]))
    pts.append((1.0, 0.0, R["sweep"][str(s)]["accC_sync"]))
pts = np.array(pts)
sc = ax[0].scatter(pts[:, 0], pts[:, 1], c=pts[:, 2], cmap="viridis", vmin=85, vmax=100, s=22, zorder=3, edgecolor="k", lw=0.4)
cb = fig.colorbar(sc, ax=ax[0]); cb.set_label("accuracy of C (%)")
ax[0].set_xlabel(r"window length $\kappa=W/T_e$"); ax[0].set_ylabel(r"bias bound $B(\kappa)$"); ax[0].set_xlim(0, 3.2); ax[0].set_ylim(0, 1.6); ax[0].legend(fontsize=7)
ax[0].set_title("(a) Proposition 2 and the windows of the sweep", fontsize=8, loc="left")
for wl, mk, lab in [("2.5", "s", "2.5 ms"), ("10", "^", "10 ms"), ("sync", "o", "one period")]:
    ax[1].plot(SPEEDS, [R["sweep"][str(s)]["accC_" + wl] for s in SPEEDS], mk + "-", color="0.45", ms=4, label="C, " + lab)
    ax[1].plot(SPEEDS, [R["sweep"][str(s)]["accV_" + wl] for s in SPEEDS], mk + "-", color="#1f5fa8", ms=4, label="V, " + lab)
ax[1].set_xlabel("speed (rpm)"); ax[1].set_ylabel("end-to-end accuracy (%)"); ax[1].set_ylim(85, 101); ax[1].legend(fontsize=6, ncol=2, loc="lower right")
ax[1].set_title("(b) accuracy versus speed, 0.6 of rated torque", fontsize=8, loc="left")
for a_ in ax: a_.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(OUT + "fig_res_window.pdf"); plt.close(fig)
below = pts[pts[:, 1] < np.sin(np.radians(15)) / eta]
print("windows below the line:", len(below), "min accuracy there %.1f" % below[:, 2].min())

# ---------------- 5.6 finite-element machine (harmonic back-EMF) ----------------
HARM = {5: .117, 7: .118, 11: .133, 13: .094}
gh = 24.40            # recalibrated threshold at 3000 rpm, 0.05 of rated torque (table 6)
res = {}
for fid in [0, 1]:
    c = dict(rpm=np.array([3000.]), load=np.array([0.05]), fault=np.array([fid]), noise=np.ones(1))
    m, u = simulate(c, seed=21, t_pre=0.08, t_fault=0.02, t_run=0.06, harm=HARM, return_u=True)
    res[fid] = (zcur(m)[0], u[0])
z0, _ = res[0]; z1, u1 = res[1]
J0 = jz(z0[None])[0]; J1 = jz(z1[None])[0]
n0 = int(detect(J1[None], gh)[0]); N = 50; NP = int(round(FS / (3000 / 60 * 4)))     # 2.5 ms window, one period
s = slice(n0, n0 + N)
C_ = z1[s].mean(); V_ = P["Rs"] * z1[s].mean() + P["Lz"] * (z1[n0 + N - 1] - z1[n0]) / (N / FS) - u1[s].mean()
ref = ANALYTIC["AU"]
print("FE harmonic case: alarm at %.2f ms after fault, |C| %.2f A at %.1f deg, |V| %.1f V at %.1f deg (ref %.1f deg)" % (
    (n0 - 400) / FS * 1e3, abs(C_), np.degrees(np.angle(C_)), abs(V_), np.degrees(np.angle(V_)), np.degrees(ref)))
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.9))
ax[0].plot(z0[:400].real, z0[:400].imag, color="0.65", lw=0.8, label="healthy (harmonics)")
ax[0].plot(z1[n0:n0 + NP].real, z1[n0:n0 + NP].imag, color="#9ecae1", lw=0.8, label=r"$\mathrm{A_U}$ open, one period")
ax[0].plot(z1[s].real, z1[s].imag, color="#1f5fa8", lw=1.2, label="2.5 ms window")
for kk in range(1, 13):
    ang = ANALYTIC[NAMES[kk]]; ax[0].plot([0, 60 * np.cos(ang)], [0, 60 * np.sin(ang)], ":", color="0.75", lw=0.8)
ax[0].annotate("", xy=(C_.real * 5, C_.imag * 5), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="0.3", lw=1.5))
ax[0].text(C_.real * 5 - 2, C_.imag * 5 + 3, r"C ($\times5$)", fontsize=7, color="0.2", ha="right")
vs = 40 / max(abs(V_), 1e-9)
ax[0].annotate("", xy=(V_.real * vs, V_.imag * vs), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.5))
ax[0].text(V_.real * vs, V_.imag * vs + 3, "V", fontsize=7, color="#c0392b", ha="center")
ax[0].set_aspect("equal"); ax[0].set_xlim(-50, 50); ax[0].set_ylim(-50, 50)
ax[0].set_xlabel(r"$i_{z1}$ (A)"); ax[0].set_ylabel(r"$i_{z2}$ (A)"); ax[0].legend(fontsize=6, loc="lower left")
ax[0].set_title("(a) $z$ plane, 3000 rpm, 0.05 load, harmonic EMF", fontsize=8, loc="left")
tt = (np.arange(len(J1)) - 400) / FS * 1e3
ax[1].plot(tt, J0, color="0.6", lw=1.2, label="healthy")
ax[1].plot(tt, J1, color="#1f5fa8", lw=1.2, label=r"$\mathrm{A_U}$ open at 0 ms")
ax[1].axhline(gh, color="#c0392b", ls="--", lw=1.2, label=r"recalibrated $\gamma$ = 24.4 A")
ax[1].axhline(g1, color="k", ls=":", lw=1.2, label=r"sinusoidal $\gamma$ = 4.88 A")
ax[1].set_xlim(-15, 40); ax[1].set_xlabel("time (ms)"); ax[1].set_ylabel(r"$J_z$ (A)"); ax[1].legend(fontsize=6, loc="upper left")
ax[1].set_title("(b) detection index", fontsize=8, loc="left")
for a_ in ax: a_.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(OUT + "fig_res_fe.pdf"); plt.close(fig)

# ---------------- 5.7 comparison and limits ----------------
cmp = R["comparison"]; ooc_flag = {"double, same set,\nsame polarity": 76.6, "double, same set,\nopposite": 87.5, "double, other set,\nsame polarity": 73.4,
                                   "double, other set,\nopposite": 74.8, "sensor offset": 100, "sensor gain": 100, "sensor stuck": 100}   # table of section 5.7
M_ = ["PM", "ACPV", "MR", "C", "V"]; COL = {"PM": "0.8", "ACPV": "0.6", "MR": "#9ecae1", "C": "0.35", "V": "#1f5fa8"}
CONDS = [("test", "test"), ("offgrid", "off-grid"), ("test_20A", "20 A noise"), ("fem_plant_only", "prov. plant"), ("harmonic", "harmonic EMF"), ("3000_0.05", "0.05 pu")]
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.8), gridspec_kw=dict(width_ratios=[1.6, 1, 1.1]))
xw = 0.16
for j, m in enumerate(M_):
    ax[0].bar(np.arange(len(CONDS)) + (j - 2) * xw, [cmp[k][m + "_2.5"] for k, _ in CONDS], xw, color=COL[m], label=m, edgecolor="k", lw=0.3)
ax[0].set_xticks(range(len(CONDS))); ax[0].set_xticklabels([l for _, l in CONDS], rotation=30, ha="right", fontsize=7)
ax[0].set_ylabel("accuracy, 2.5 ms window (%)"); ax[0].set_ylim(0, 128); ax[0].set_yticks(range(0, 101, 20)); ax[0].legend(fontsize=6, ncol=5, loc="upper center", columnspacing=0.8, handlelength=1.2)
ax[0].set_title("(a) same-data comparison", fontsize=8, loc="left")
for m in M_:
    tm = cmp["time_ms_loop"][m] * 1e3; ac = cmp["test"][m + "_2.5"]
    ax[1].plot(tm, ac, "o", color=COL[m], ms=7, mec="k", mew=0.4); ax[1].annotate(m, (tm, ac), xytext=(4, -9 if m in ("C",) else 3), textcoords="offset points", fontsize=7)
ax[1].set_xscale("log"); ax[1].set_xlabel(r"time per window ($\mu$s)"); ax[1].set_ylabel("accuracy, test, 2.5 ms (%)"); ax[1].set_ylim(0, 105)
ax[1].set_title("(b) accuracy and cost", fontsize=8, loc="left")
ax[2].barh(range(len(ooc_flag)), list(ooc_flag.values()), color=["#9ecae1"] * 4 + ["#1f5fa8"] * 3, edgecolor="k", lw=0.3)
ax[2].set_yticks(range(len(ooc_flag))); ax[2].set_yticklabels(list(ooc_flag.keys()), fontsize=6); ax[2].invert_yaxis()
ax[2].set_xlabel("alarms flagged by the\nplausibility test (%)"); ax[2].set_xlim(0, 105)
ax[2].set_title("(c) outside the model", fontsize=8, loc="left")
for a_ in ax: a_.grid(alpha=0.3, axis="y" if a_ is ax[0] else "both")
fig.tight_layout(); fig.savefig(OUT + "fig_res_cmp.pdf"); plt.close(fig)
