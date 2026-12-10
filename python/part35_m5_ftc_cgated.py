"""Review v52, M5: diagnosis-triggered FTC with a gated centroid trigger (2.5 ms window, |C| >= c_fast,
otherwise one period), same cases and seeds as part15 (scenarios A: seed 3000, B: seed 3100).
The V trigger is rerun as a consistency check against table ftc.  Output: results_review_v52_m5_ftc.json"""
import json
from common import *
from sim_ftc import simulate_ftc
from ftc_metrics import metrics
R = load_res(); t0 = time.time(); G = R["gamma1"]
c_fast = json.load(open("results_review_v52_m4m5.json"))["calibration"]["c_fast_A"]


def summ(o, c):   # identical to part15.summ
    m = metrics(o); legok = o["post_k"] == (c["fault"] - 1) // 2
    d = {k: dict(mean=float(np.nanmean(v)), max=float(np.nanmax(v)) if np.isfinite(v).any() else None) for k, v in m.items()}
    i = o["iph"]; sf = o["s_fault"]
    toc = ((np.abs(i[:, sf:]).max(2) > 1.05 * 320).sum(1) / FS * 1e3)
    d["t_oc"] = dict(mean=float(toc.mean()), max=float(toc.max())); d["leg_ok"] = int(legok.sum()); d["N"] = len(legok)
    return d


OUT = dict(c_fast_A=c_fast)
A = [(1500, .4), (2500, .4), (3000, .35)]; Bp = [(1500, .8), (2500, .75), (3000, .7)]
for sc, pts, seed, sf in [("A", A, 3000, True), ("B", Bp, 3100, False)]:
    c = make_cases(pts, noise=1.0, per=2, classes=range(1, 13)); OUT[sc] = {}
    for meth in ["Cg", "V"]:
        o = simulate_ftc(c, method=meth, mode="ML", seed=seed, gamma=G, speed_free=sf, c_fast=c_fast)
        OUT[sc][meth] = summ(o, c)
        print(sc, meth, {k: ((round(v["mean"], 2), None if v["max"] is None else round(v["max"], 2)) if isinstance(v, dict) else v)
                         for k, v in OUT[sc][meth].items()}, round(time.time() - t0), flush=True)
json.dump(OUT, open("results_review_v52_m5_ftc.json", "w"), indent=1)
print("done", round(time.time() - t0))
