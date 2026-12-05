import numpy as np, json, matplotlib, matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sim6 import ANALYTIC, NAMES
plt.rcParams.update({"font.size":9,"font.family":"serif","axes.linewidth":0.8,"lines.linewidth":1.3,"savefig.bbox":"tight","pdf.fonttype":42})
OUT="figures/"
R=json.load(open("results.json"))
# 1 demo
D=json.load(open("demo.json"))
fig,ax=plt.subplots(4,2,figsize=(7.0,7.2),sharex=True)
for j,(g,ttl) in enumerate([("CONV","conventional PI"),("GA","PI-GA")]):
    d=D[g]; t=np.array(d["t"])*1e3
    for k,lab in enumerate("abc"): ax[0,j].plot(t,d["iabc"][k],lw=0.8,label="$i_%s$"%lab)
    ax[1,j].plot(t,d["z1"],lw=0.8,label="$i_{z1}$"); ax[1,j].plot(t,d["z2"],lw=0.8,label="$i_{z2}$")
    ax[2,j].plot(t,d["J"],"k",lw=0.9,label="$J_z$"); ax[2,j].axhline(R["gamma1"],color="tab:red",ls="--",lw=0.9,label=r"$\gamma$")
    ax[3,j].plot(t,d["Te"],"tab:blue",lw=0.8)
    ax[0,j].set_title(ttl,fontsize=9)
    for i in range(4): ax[i,j].axvline(40,color="0.4",ls=":",lw=0.8); ax[i,j].grid(alpha=0.3)
ax[0,0].set_ylabel("set ABC (A)"); ax[1,0].set_ylabel("$z$ current (A)"); ax[2,0].set_ylabel("$J_z$ (A)"); ax[3,0].set_ylabel("$T_e$ (N m)")
for j in range(2): ax[3,j].set_xlabel("time (ms)")
ax[0,1].legend(fontsize=7,ncol=3,loc="lower right"); ax[1,1].legend(fontsize=7,loc="lower right"); ax[2,1].legend(fontsize=7,loc="upper left")
for i,l in enumerate("abcdefgh"): ax.flat[i].text(0.01,0.88,"(%s)"%l,transform=ax.flat[i].transAxes,fontsize=8)
fig.tight_layout(); fig.savefig(OUT+"fig_fault_demo.pdf")
# 2 vectors
V=np.load("test_vectors.npz")
fig,ax=plt.subplots(1,2,figsize=(7.0,3.4))
cols=plt.cm.tab20(np.linspace(0,1,13))
for a,(key,ttl,un) in zip(ax,[("c","(a) current centroid, 10 ms","A"),("v25","(b) fault-voltage vector, 2.5 ms","V")]):
    x=V[key]; f=V["fault"]
    R0=np.nanpercentile(abs(x[f>0]),95)*1.15
    for k in range(1,13):
        ang=ANALYTIC[NAMES[k]]; a.plot([0,R0*np.cos(ang)],[0,R0*np.sin(ang)],"--",color="0.6",lw=0.6)
        a.text(1.08*R0*np.cos(ang),1.08*R0*np.sin(ang),"$\\mathrm{%s_%s}$"%(NAMES[k][0],NAMES[k][1]),ha="center",va="center",fontsize=7)
        s=f==k; a.plot(x[s].real,x[s].imag,".",ms=3,color=cols[k])
    s=f==0; a.plot(x[s].real,x[s].imag,"k^",ms=3,label="healthy")
    a.set_aspect("equal"); a.set_xlim(-1.25*R0,1.25*R0); a.set_ylim(-1.25*R0,1.25*R0); a.grid(alpha=0.3)
    a.set_title(ttl,fontsize=9); a.set_xlabel("real (%s)"%un); a.set_ylabel("imag (%s)"%un)
fig.tight_layout(); fig.savefig(OUT+"fig_vectors.pdf")
# 3 speed sweep
S=R["sweep"]; sp=sorted(int(k) for k in S)
fig,ax=plt.subplots(1,2,figsize=(7.0,2.8))
for key,lab,st in [("accC_10","C, fixed 10 ms","s-"),("accC_2.5","C, fixed 2.5 ms","v-"),("accC_sync","C, one period","o-"),("accV_2.5","V, fixed 2.5 ms","^--"),("accV_sync","V, one period","D--")]:
    ax[0].plot(sp,[S[str(s)][key] for s in sp],st,ms=4,label=lab)
ax[0].set_xscale("log"); ax[0].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax[0].set_xticks(sp); ax[0].set_xticklabels(sp,rotation=45); ax[0].set_ylim(80,101); ax[0].grid(alpha=0.3)
ax[0].set_xlabel("speed (rpm), 0.6 pu"); ax[0].set_ylabel("end-to-end accuracy (%)"); ax[0].legend(fontsize=7,loc="lower left"); ax[0].set_title("(a) accuracy",fontsize=9)
for key,lab,st in [("ready_mean_10","fixed 10 ms","s-"),("ready_mean_2.5","fixed 2.5 ms","v-"),("ready_mean_sync","one period","o-")]:
    ax[1].plot(sp,[S[str(s)][key] for s in sp],st,ms=4,label=lab)
ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax[1].set_xticks(sp); ax[1].set_xticklabels(sp,rotation=45); ax[1].set_yticks([3,5,10,20,50]); ax[1].set_yticklabels([3,5,10,20,50]); ax[1].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax[1].grid(alpha=0.3,which="both")
ax[1].set_xlabel("speed (rpm), 0.6 pu"); ax[1].set_ylabel("mean data-ready time (ms)"); ax[1].legend(fontsize=7); ax[1].set_title("(b) time to decision",fontsize=9)
fig.tight_layout(); fig.savefig(OUT+"fig_speed_sweep.pdf")
# 4 delay model out-of-sample
cal=R["delay_cal"]
fig,ax=plt.subplots(1,2,figsize=(7.0,2.7))
Te=np.array([15000/s for s in sp])
data=[np.array(S[str(s)]["delays"]) for s in sp]
ax[0].plot(Te/2,[d.max() for d in data],"o",color="tab:red",ms=4,label="observed max")
x=np.linspace(0,26,10); ax[0].plot(x,x+cal["dev_max"],"k--",lw=1,label=r"bound $T_e/2+%.2f$ ms (train)"%cal["dev_max"])
ax[0].set_xlabel(r"$T_e/2$ (ms)"); ax[0].set_ylabel("maximum delay (ms)"); ax[0].grid(alpha=0.3); ax[0].legend(fontsize=7); ax[0].set_title("(a) maximum delay",fontsize=9)
ax[1].plot(Te/8,[d.mean() for d in data],"o",color="tab:red",ms=4,label="observed mean")
x=np.linspace(0,7,10); ax[1].plot(x,x+cal["t0_mean"],"k--",lw=1,label=r"prediction $T_e/8+%.2f$ ms (train)"%cal["t0_mean"])
ax[1].set_xlabel(r"$T_e/8$ (ms)"); ax[1].set_ylabel("mean delay (ms)"); ax[1].grid(alpha=0.3); ax[1].legend(fontsize=7); ax[1].set_title("(b) mean delay",fontsize=9)
fig.tight_layout(); fig.savefig(OUT+"fig_delay_model.pdf")
# 5 window bound
a=np.load("bound_cases.npy")
k=np.linspace(0.05,4,4000); r=k-np.floor(k); B=np.sqrt(np.minimum(r,1-r))/k
eta=R["bound_check"]["eta_median"]
fig,ax=plt.subplots(1,2,figsize=(7.0,2.7))
ax[0].plot(k,B,"k",label=r"$B(\kappa)$"); ax[0].axhline(np.sin(np.radians(15))/eta,color="tab:red",ls="--",lw=1,label=r"$\sin15^\circ/\eta$, $\eta=%.2f$"%eta)
ax[0].set_ylim(0,2.2); ax[0].set_xlim(0,4); ax[0].grid(alpha=0.3); ax[0].legend(fontsize=7.5); ax[0].set_xlabel(r"$\kappa=W/T_e$"); ax[0].set_ylabel(r"bias bound $/\sigma_{\rm ac}$"); ax[0].set_title("(a) worst-case centroid bias",fontsize=9)
m=np.maximum(a[:,2],0.011); ok=a[:,3]>0
bins=np.logspace(-2,2,41); idx=np.digitize(m,bins)
ax[1].hist([m[ok],m[~ok]],bins=bins,stacked=True,color=["tab:green","tab:red"],label=["correct","wrong"])
ax[1].axvline(1,color="k",ls="--",lw=1); ax[1].set_xscale("log"); ax[1].set_xlabel(r"margin ratio $\sigma_{\rm ac}B(\kappa)/(|\underline{c}|\sin(15^\circ-\delta_s))$"); ax[1].set_ylabel("fault cases")
ax[1].text(0.013,ax[1].get_ylim()[1]*0.80,"guaranteed:\ninteger $\\kappa$\n(ratio = 0)",fontsize=7); ax[1].legend(fontsize=7,loc="upper right"); ax[1].set_title("(b) Proposition 2 on 4608 decisions",fontsize=9)
fig.tight_layout(); fig.savefig(OUT+"fig_window_bound.pdf")
# 6 light load
L=R["lightload"]
fig,ax=plt.subplots(1,2,figsize=(7.0,2.7))
lds=[0.05,0.1,0.2]
for rpm,mk in [(1500,"o"),(3000,"s")]:
    for g,ls in [("GA","-"),("CONV","--")]:
        ax[0].plot(lds,[L["%d_%.2f_%s"%(rpm,l,g)]["accC_sync"] for l in lds],mk+ls,ms=4,label="C, %d rpm, %s"%(rpm,"PI-GA" if g=="GA" else "conv. PI"))
    ax[0].plot(lds,[L["%d_%.2f_GA"%(rpm,l)]["accV_sync"] for l in lds],mk+":",color="k",ms=4,label="V, %d rpm, PI-GA"%rpm)
ax[0].set_xlabel("load (pu)"); ax[0].set_ylabel("accuracy, one-period window (%)"); ax[0].grid(alpha=0.3); ax[0].legend(fontsize=6.5,loc="lower right"); ax[0].set_title("(a) light load",fontsize=9)
for rpm,mk in [(1500,"o"),(3000,"s")]:
    for g,ls in [("GA","-"),("CONV","--")]:
        ax[1].plot(lds,[L["%d_%.2f_%s"%(rpm,l,g)]["cmag"] for l in lds],mk+ls,ms=4,label="%d rpm, %s"%(rpm,"PI-GA" if g=="GA" else "conv. PI"))
ax[1].set_yscale("log"); ax[1].set_xlabel("load (pu)"); ax[1].set_ylabel(r"mean $|\bar{\underline{i}}_z|$ (A)"); ax[1].grid(alpha=0.3,which="both"); ax[1].legend(fontsize=7); ax[1].set_title("(b) current-centroid magnitude",fontsize=9)
fig.tight_layout(); fig.savefig(OUT+"fig_lightload.pdf")
# 7 false-alarm traces
T=json.load(open("fa_traces.json"))
fig,ax=plt.subplots(3,2,figsize=(7.0,5.0),sharex=True)
t=np.array(T["t"])
for j,ttl in enumerate(["(a) representative run","(b) run with largest $J_z/\\gamma$"]):
    ax[0,j].plot(t,T["w"][j],"tab:blue"); ax[0,j].set_title(ttl,fontsize=9)
    ax[1,j].plot(t,T["Te"][j],"tab:green")
    ax[2,j].plot(t,np.array(T["J"][j])/T["g"],"tab:red",lw=0.7); ax[2,j].axhline(1,color="k",ls="--",lw=0.9); ax[2,j].axhline(1.4,color="k",ls=":",lw=0.9)
    ax[2,j].set_xlabel("time (s)")
    for i in range(3): ax[i,j].grid(alpha=0.3)
ax[0,0].set_ylabel("speed (rpm)"); ax[1,0].set_ylabel("$T_e$ (N m)"); ax[2,0].set_ylabel(r"$J_z/\gamma$")
fig.tight_layout(); fig.savefig(OUT+"fig_falsealarm.pdf")
print("ok")
# 8 same-data comparison
Cm = R["comparison"]
meth = [("C", "current centroid (C)"), ("V", "fault-voltage vector (V)"), ("PM", "phase means [Wang 2019]"),
        ("ACPV", "avg. current Park vector [Guo 2021]"), ("MR", "model voltage residual [Wang 2023]")]
scen = [("test", "2.5", "test\n2.5 ms"), ("test", "sync", "test\none period"), ("test_20A", "2.5", "20 A noise\n2.5 ms"),
        ("fem_plant_only", "2.5", "FEM plant\n2.5 ms"), ("harmonic", "2.5", "harm. EMF\n2.5 ms"),
        ("3000_0.05", "2.5", "0.05 pu\n2.5 ms"), ("3000_0.05", "sync", "0.05 pu\none period"), ("750_0.60", "10", "750 rpm\n10 ms")]
fig, ax = plt.subplots(figsize=(7.0, 3.0))
w = 0.16; x = np.arange(len(scen))
for i, (k, lab) in enumerate(meth):
    ax.bar(x + (i - 2) * w, [Cm[s][k + "_" + win] for s, win, _ in scen], w, label=lab)
ax.set_xticks(x); ax.set_xticklabels([l for _, _, l in scen], fontsize=7.5)
ax.set_ylabel("end-to-end accuracy (%)"); ax.set_ylim(0, 105); ax.grid(axis="y", alpha=0.3)
ax.legend(fontsize=7, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False)
fig.tight_layout(); fig.savefig(OUT + "fig_comparison.pdf")

# ---- theory checks: random-start prediction (Prop. 2) and fault-voltage decomposition (Prop. 3)
R = json.load(open("results.json")); PR = R["prop2_sharp"]["prediction"]
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.9))
mk = {"10": "o", "5": "s", "2.5": "^"}
for w in ["10", "5", "2.5"]:
    k = [PR[r][w]["kappa"] for r in PR]; ps = [PR[r][w]["pred"] for r in PR]; sm = [PR[r][w]["sim"] for r in PR]
    ax[0].plot(k, sm, mk[w], mfc="none", color="C0", label="simulated" if w == "10" else None)
    ax[0].plot(k, ps, mk[w], color="C3", label="random-start model" if w == "10" else None)
kk = np.linspace(0.04, 2.05, 400); r = kk - np.floor(kk)
ax[0].set_xscale("log"); ax[0].set_xlabel(r"$\kappa=W/T_e$"); ax[0].set_ylabel("accuracy of C (%)"); ax[0].set_ylim(45, 102)
ax[0].legend(fontsize=7, loc="lower right", title=r"○ 10 ms, □ 5 ms, △ 2.5 ms", title_fontsize=7); ax[0].set_title("(a) current centroid", fontsize=9)
D = np.load("vvec_decomp.npz")
lab = {"ideal360": "ideal inverter\n360 V", "ext360": "drops + DCM\n360 V (main)"}
for i, n in enumerate(lab):
    p = D[n + "_sync_perp"]; p = p[np.isfinite(p)]
    ax[1].boxplot(np.maximum(p, 1e-5), positions=[i], widths=0.5, whis=(0, 100), showfliers=False)
ax[1].axhline(np.tan(np.radians(15)), color="C3", ls="--", lw=1); ax[1].text(1.45, 0.17, r"$\tan 15^\circ$", color="C3", fontsize=8, ha="right")
ax[1].set_yscale("log"); ax[1].set_xticks(range(len(lab))); ax[1].set_xticklabels(list(lab.values()), fontsize=7)
ax[1].set_ylabel(r"$|r_\perp|/|F|$, synchronized window"); ax[1].set_title("(b) fault-voltage vector", fontsize=9)
fig.tight_layout(); fig.savefig(OUT + "fig_theory.pdf")

# ---- diagnosis-triggered fault-tolerant operation (scenario B torque/current, scenario A torque)
TRc = np.load("ftc_traces.npz")
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7))
lab = {"none": "no FTC", "ideal": "FTC, ideal diagnosis", "C": "FTC, triggered by C", "V": "FTC, triggered by V"}
sty = {"none": dict(color="0.55", ls="--", lw=0.9), "ideal": dict(color="k", lw=1.6), "C": dict(color="C0", lw=0.9), "V": dict(color="C3", lw=0.9)}
ker = np.ones(20) / 20
for meth in ["none", "ideal", "C", "V"]:
    for sc, axi, span in [("B", 0, (200, 900)), ("A", 2, (200, 2390))]:
        sf = int(TRc[sc + "_" + meth + "_sf"]); te = TRc[sc + "_" + meth + "_Te"]; tt = (np.arange(len(te)) - sf) / 20.0
        s_ = slice(sf - span[0], sf + span[1])
        ax[axi].plot(tt[s_], np.convolve(te, ker, "same")[s_], label=lab[meth], **sty[meth])
    sf = int(TRc["B_" + meth + "_sf"]); ii = np.abs(TRc["B_" + meth + "_i"]).max(1) / 320.0
    env = np.array([ii[max(j - 40, 0):j + 1].max() for j in range(len(ii))]); tt = (np.arange(len(ii)) - sf) / 20.0
    s_ = slice(sf - 200, sf + 900); ax[1].plot(tt[s_], env[s_], **sty[meth])
    if meth != "none":
        d = (int(TRc["B_" + meth + "_dec"]) - sf) / 20.0
        ax[1].axvline(d, **dict(sty[meth], lw=0.6, ls=":"))
ax[0].set_xlabel("time after fault (ms)"); ax[0].set_ylabel("torque, 1 ms mean (N m)"); ax[0].set_title("(a) 2500 rpm, 0.75 load, dynamometer", fontsize=7.5)
ax[1].axhline(1.0, color="k", ls=":", lw=0.8); ax[1].set_xlabel("time after fault (ms)"); ax[1].set_ylabel("peak phase current, 2 ms max (pu)")
ax[1].set_title("(b) same case, dotted lines: decision", fontsize=7.5)
ax[2].set_xlabel("time after fault (ms)"); ax[2].set_ylabel("torque, 1 ms mean (N m)"); ax[2].set_title("(c) 1500 rpm, 0.4 load, speed control", fontsize=7.5)
ax[0].legend(fontsize=6, loc="lower left")
fig.tight_layout(); fig.savefig(OUT + "fig_ftc.pdf")
