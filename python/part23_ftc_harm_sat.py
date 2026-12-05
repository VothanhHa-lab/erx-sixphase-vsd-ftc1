"""Review M6 + harmonic FTC.
(a) Scenarios A and B of the FTC campaign with the JMAG no-load harmonic back-EMF (threshold recalibrated, 39.3 A).
(b) Scenario B with the first-order FE saturation correction sat_fe (sinusoidal EMF), to check the over-current
    results outside the calibrated range.  Same cases and seeds as part15.  Output: results_review_ftc.json"""
import json
from common import *
from sim_ftc import simulate_ftc, sat_fe
from ftc_metrics import metrics
R = load_res(); RV = json.load(open("results_review.json")); t0 = time.time()
G = R["gamma1"]; GH = RV["harm"]["gamma_1A"]["gamma"]
HARM = {5: .117, 7: .118, 11: .133, 13: .094}
def summ(o, c):
    m = metrics(o); legok = o["post_k"] == (c["fault"] - 1) // 2
    d = {k: dict(mean=float(np.nanmean(v)), max=float(np.nanmax(v)) if np.isfinite(v).any() else None) for k, v in m.items()}
    i = o["iph"]; sf = o["s_fault"]
    toc = ((np.abs(i[:, sf:]).max(2) > 1.05 * 320).sum(1) / FS * 1e3)
    d["t_oc"] = dict(mean=float(toc.mean()), max=float(toc.max())); d["leg_ok"] = int(legok.sum()); d["N"] = len(legok)
    d["false_or_none"] = int((o["dec_n"] < 0).sum()) if "dec_n" in o else None
    return d
A = [(1500, .4), (2500, .4), (3000, .35)]; Bp = [(1500, .8), (2500, .75), (3000, .7)]
cA = make_cases(A, noise=1.0, per=2, classes=range(1, 13)); cB = make_cases(Bp, noise=1.0, per=2, classes=range(1, 13))
OUT = {}
runs = [("A_harm", cA, dict(seed=3000, gamma=GH, harm=HARM)),
        ("B_harm", cB, dict(seed=3100, gamma=GH, harm=HARM, speed_free=False)),
        ("B_sat", cB, dict(seed=3100, gamma=G, sat=sat_fe, speed_free=False)),
        ("B_lin", cB, dict(seed=3100, gamma=G, speed_free=False))]
for name, c, kw in runs:
    OUT[name] = {}
    for meth in ["none", "ideal", "C", "V"]:
        o = simulate_ftc(c, method=meth, mode="ML", **kw); OUT[name][meth] = summ(o, c)
        print(name, meth, {k: (round(v["mean"], 2) if isinstance(v, dict) else v) for k, v in OUT[name][meth].items()}, round(time.time() - t0), flush=True)
        json.dump(OUT, open("results_review_ftc.json", "w"), indent=1)
print("done", round(time.time() - t0))
