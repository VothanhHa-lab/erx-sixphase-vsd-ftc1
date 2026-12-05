# plausibility test at 360 V: Vdc-normalized magnitude threshold, recalibrated on 360 V training points; double-fault flagging
from common import *
R = load_res(); t0 = time.time()
DR = dict(Vce0=1.0, rce=2.0e-3, Vf0=1.0, rd=1.5e-3)
cfg = dict(drops=DR, dcm=True, Vdc=360, fw=True, speed_fixed=True, t_pre=0.08); g = R["extended"]["ext360"]["gamma"]
FW = [(2750, .85), (3000, .75), (3500, .6)]
def vec(c, seed, **kw):
    m, full = simulate(c, seed=seed, return_full=True, **cfg, **kw); z = zcur(m); n0 = detect(jz(z), g)
    V = v_vec(z, full["uz"], n0, windows_for(c, "sync")); ok = np.isfinite(V)
    res = np.full(len(V), np.nan); pred = np.zeros(len(V), int)
    pred[ok], r = classify(V[ok], ANALYTIC); res[ok] = np.degrees(r)
    return V, res, pred, n0
tr = [p for p in TRAIN if p != (3000, .9)]
c = make_cases(tr, noise=1.0, per=8, classes=range(1, 13)); V, res, _, _ = vec(c, 1900)
r_thr = 2 * np.nanmax(res); mn_thr = 0.5 * np.nanmin(abs(V)) / 360
P = dict(r_thr=float(r_thr), mnorm_thr=float(mn_thr), mnorm_thr_700=float(R["plaus"]["m_thr"] / 700))
plaus = lambda V, res: (res <= r_thr) & (abs(V) / 360 >= mn_thr)
c = make_cases(TEST + FW, noise=1.0, per=8, classes=range(1, 13)); V, res, pred, n0 = vec(c, 1901)
P["test_accept"] = float(100 * plaus(V, res).mean()); P["test_correct_and_accept"] = float(100 * (plaus(V, res) & (pred == c["fault"])).mean())
print(P, flush=True)
sw = list(range(1, 13)); pairs = [(a, b) for i, a in enumerate(sw) for b in sw[i + 1:] if (a - 1) // 2 != (b - 1) // 2]
rpm = []; ld = []; f1 = []; f2 = []
for (a, b) in pairs:
    for (s, l) in TEST:
        for _ in range(2): rpm.append(s); ld.append(l); f1.append(a); f2.append(b)
cd = dict(rpm=np.array(rpm, float), load=np.array(ld), fault=np.array(f1), noise=np.ones(len(rpm)))
V, res, pred, n0 = vec(cd, 1902, fault2=np.array(f2)); al = n0 >= 0
P["double_cases"] = len(rpm); P["double_alarm"] = float(100 * al.mean()); P["double_flagged"] = float(100 * np.mean(~plaus(V, res)[al]))
print(P, round(time.time() - t0, 1)); R["plaus360"] = P; save_res(R)
# attribution: same double-fault alarms with the 700 V residual threshold and the 360 V magnitude threshold
P["double_flagged_rthr700"] = float(100 * np.mean(~((res <= R["plaus"]["r_thr"]) & (abs(V) / 360 >= mn_thr))[al]))
P["double_flagged_by_mag_only"] = float(100 * np.mean((abs(V) / 360 < mn_thr)[al]))
c = make_cases(TEST + FW, noise=1.0, per=8, classes=range(1, 13)); V2, res2, pred2, _ = vec(c, 1901)
P["single_accept_rthr700"] = float(100 * np.mean((res2 <= R["plaus"]["r_thr"]) & (abs(V2) / 360 >= mn_thr)))
print(P); R["plaus360"] = P; save_res(R)
