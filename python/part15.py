# diagnosis-triggered fault-tolerant operation at 360 V (extended inverter model, JMAG-calibrated machine)
from common import *
from sim_ftc import simulate_ftc, DER, zref_post
from ftc_metrics import metrics
R = load_res(); t0 = time.time(); F = {}
G = R["gamma1"]; PL = dict(r_thr=R["plaus"]["r_thr"], mnorm=R["plaus"]["m_thr"] / 360.0)
def summ(o, c):
    m = metrics(o); legok = o["post_k"] == (c["fault"] - 1) // 2
    d = {k: dict(mean=float(np.nanmean(v)), max=float(np.nanmax(v)) if np.isfinite(v).any() else None) for k, v in m.items()}
    i = o["iph"]; sf = o["s_fault"]
    toc = ((np.abs(i[:, sf:]).max(2) > 1.05 * 320).sum(1) / FS * 1e3)
    d["t_oc"] = dict(mean=float(toc.mean()), max=float(toc.max())); d["leg_ok"] = int(legok.sum()); d["N"] = len(legok)
    return d
import sys
ONLY_MIS = len(sys.argv) > 1 and sys.argv[1] == 'mis'
if ONLY_MIS: F = R['ftc']
# 1. post-fault modes, analytical derating and losses (unit alpha-beta current)
if not ONLY_MIS:
    th = np.linspace(0, 2 * np.pi, 3601)[:-1]; MODES = {}
    for md in ["ML", "MT", "SS"]:
        iab = np.exp(1j * th); iz = zref_post(iab, np.zeros_like(th, int), md)
        ip = np.stack([iab.real, iab.imag, iz.real, iz.imag, 0 * th, 0 * th], 1) @ T
        MODES[md] = dict(D=float((1 / np.sqrt(3)) / np.abs(ip).max()), loss=float((abs(iab) ** 2 + abs(iz) ** 2).mean()), iA=float(np.abs(ip[:, 0]).max()))
    F["modes"] = MODES; print(MODES, flush=True)
    # 2. scenario A: load within the post-fault capability, speed control with constant load torque
    A = [(1500, .4), (2500, .4), (3000, .35)]
    cA = make_cases(A, noise=1.0, per=2, classes=range(1, 13)); F["A"] = {}; TR = {}
    for meth in ["none", "ideal", "C", "V"]:
        o = simulate_ftc(cA, method=meth, mode="ML", seed=3000, gamma=G); F["A"][meth] = summ(o, cA)
        TR["A_" + meth] = dict(Te=o["Te"][0], wm=o["wm"][0], i=o["iph"][0], dec=int(o["dec_n"][0]), sf=o["s_fault"])
        print("A", meth, {k: (round(v["mean"], 2) if isinstance(v, dict) else v) for k, v in F["A"][meth].items()}, round(time.time() - t0), flush=True)
    for md in ["MT", "SS"]:
        o = simulate_ftc(cA, method="ideal", mode=md, seed=3000, gamma=G); F["A"]["ideal_" + md] = summ(o, cA)
        print("A ideal", md, {k: (round(v["mean"], 2) if isinstance(v, dict) else v) for k, v in F["A"]["ideal_" + md].items()}, flush=True)
    # 3. scenario B: heavy load beyond the post-fault capability, dynamometer (constant speed)
    Bp = [(1500, .8), (2500, .75), (3000, .7)]
    cB = make_cases(Bp, noise=1.0, per=2, classes=range(1, 13)); F["B"] = {}
    for meth in ["none", "ideal", "C", "V"]:
        o = simulate_ftc(cB, method=meth, mode="ML", seed=3100, gamma=G, speed_free=False); F["B"][meth] = summ(o, cB)
        TR["B_" + meth] = dict(Te=o["Te"][12 * 2 * 1], wm=o["wm"][24], i=o["iph"][24], dec=int(o["dec_n"][24]), sf=o["s_fault"])
        print("B", meth, {k: (round(v["mean"], 2) if isinstance(v, dict) else v) for k, v in F["B"][meth].items()}, round(time.time() - t0), flush=True)
# 4a. misdiagnosis: wrong leg isolated (same set / other set), reconfiguration at the fault instant
cM = make_cases([(2500, .4)], noise=1.0, per=2, classes=range(1, 13)); kf = (cM["fault"] - 1) // 2
same = np.where(kf < 3, (kf + 1) % 3, 3 + (kf - 3 + 1) % 3); other = (kf + 3) % 6
F["mis"] = {}
for nm, fl in [("correct", None), ("same_set", same), ("other_set", other)]:
    o = simulate_ftc(cM, method="ideal", mode="ML", seed=3200, gamma=G, force_leg=fl, speed_free=False); F["mis"][nm] = summ(o, cM)
    print("mis", nm, {k: (round(v["mean"], 2) if isinstance(v, dict) else v) for k, v in F["mis"][nm].items()}, flush=True)
# 4b. double open-switch faults: no plausibility test vs plausibility test with fall-back
sw = list(range(1, 13)); pairs = [(a, b) for i, a in enumerate(sw) for b in sw[i + 1:] if (a - 1) // 2 != (b - 1) // 2]
rpm = []; ld = []; f1 = []; f2 = []
for (a, b) in pairs: rpm.append(2500.); ld.append(.4); f1.append(a); f2.append(b)
cD = dict(rpm=np.array(rpm), load=np.array(ld), fault=np.array(f1), noise=np.ones(len(rpm))); f2 = np.array(f2)
ss = ((cD["fault"] - 1) // 2 < 3) == ((f2 - 1) // 2 < 3)
F["double"] = dict(N=len(rpm), same_set=int(ss.sum()))
for nm, kw in [("V_noplaus", {}), ("V_plaus_STOP", dict(plaus=PL, plaus_action="STOP"))]:
    o = simulate_ftc(cD, method="V", mode="ML", seed=3300, gamma=G, fault2=f2, speed_free=False, **kw); m = metrics(o)
    i = o["iph"]; sf = o["s_fault"]; toc = (np.abs(i[:, sf:]).max(2) > 1.05 * 320).sum(1) / FS * 1e3
    d = dict(flagged=int(o["flagged"].sum()))
    for gname, sel in [("same", ss), ("cross", ~ss)]:
        d[gname] = dict(loss=float(np.nanmean(m['loss'][sel])), ripple=float(np.nanmean(m["ripple"][sel])), ripple_max=float(np.nanmax(m["ripple"][sel])), ipk=float(np.nanmean(m["ipk"][sel])), ipk_max=float(np.nanmax(m["ipk"][sel])),
                        tmean=float(np.nanmean(m["tmean"][sel])), toc=float(toc[sel].mean()), flagged=int(o["flagged"][sel].sum()), n=int(sel.sum()))
    F["double"][nm] = d; print("double", nm, d, round(time.time() - t0), flush=True)
R["ftc"] = F; save_res(R)
if not ONLY_MIS: np.savez("ftc_traces.npz", **{k + "_" + kk: np.asarray(vv) for k, v in TR.items() for kk, vv in v.items()})
print("t", time.time() - t0)
