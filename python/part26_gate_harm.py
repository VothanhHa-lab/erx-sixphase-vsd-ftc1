import json
from common import *
HARM = {5: .117, 7: .118, 11: .133, 13: .094}
RV = json.load(open("results_review.json")); g = RV["harm"]["gamma_1A"]["gamma"]
ct = make_cases(TRAIN, noise=1.0)
mt, ut = simulate(ct, seed=311, return_u=True, harm=HARM)
zt = zcur(mt); n0 = detect(jz(zt), g); f = ct["fault"] > 0
v = v_vec(zt, ut, n0, np.full(len(n0), 50)); ok = score(ct, n0, decide(v, ct, n0)[0]).astype(bool)
w = f & ~ok & np.isfinite(v)
print("wrong", w.sum(), "max|e|", np.abs(v[w]).max() if w.any() else 0, "median ok", np.median(np.abs(v[f & ok])))
# FTC scenarios A and B with the harmonic EMF and the gate recalibrated on the harmonic training data
from sim_ftc import simulate_ftc
from ftc_metrics import metrics
mf = 5 * float(np.abs(v[w]).max()) / 360.0
A = [(1500, .4), (2500, .4), (3000, .35)]; Bp = [(1500, .8), (2500, .75), (3000, .7)]
HM = {5: .117, 7: .118, 11: .133, 13: .094}
OUT = json.load(open("results_review_ftc.json"))
for nm, pts, kw in [("A_harm_gate", A, dict(seed=3000)), ("B_harm_gate", Bp, dict(seed=3100, speed_free=False))]:
    c = make_cases(pts, noise=1.0, per=2, classes=range(1, 13))
    o = simulate_ftc(c, method="V", mode="ML", gamma=g, harm=HM, m_fast=mf, **kw)
    m = metrics(o); i = o["iph"]; sf = o["s_fault"]
    toc = ((np.abs(i[:, sf:]).max(2) > 1.05 * 320).sum(1) / FS * 1e3)
    d = {k: dict(mean=float(np.nanmean(x)), max=float(np.nanmax(x))) for k, x in m.items()}
    d["t_oc"] = dict(mean=float(toc.mean()), max=float(toc.max())); d["leg_ok"] = int((o["post_k"] == (c["fault"] - 1) // 2).sum()); d["m_fast"] = mf
    OUT[nm] = {"V": d}; print(nm, {k: (round(x["mean"], 2), round(x["max"], 2)) for k, x in d.items() if isinstance(x, dict)}, d["leg_ok"], flush=True)
json.dump(OUT, open("results_review_ftc.json", "w"), indent=1)
