"""Tuning of harmonic resonant terms for the post-fault drive with the JMAG harmonic back-EMF (scenario A, ideal trigger)."""
import json, time
from common import *
from sim_ftc import simulate_ftc
from ftc_metrics import metrics
RV = json.load(open("results_review.json")); GH = RV["harm"]["gamma_1A"]["gamma"]
HM = {5: .117, 7: .118, 11: .133, 13: .094}
A = [(1500, .4), (2500, .4), (3000, .35)]; c = make_cases(A, noise=1.0, per=2, classes=range(1, 13))
OUT = {}
for nm, rh, rd, ld in [("none", None, None, 1.5), ("z57_500", {5: 500., 7: 500.}, None, 1.5),
                       ("z57_dq12_500", {5: 500., 7: 500.}, {12: 500.}, 1.5), ("z57_dq12_1500", {5: 1500., 7: 1500.}, {12: 1500.}, 1.5),
                       ("z57_dq6_12_500", {5: 500., 7: 500.}, {6: 500., 12: 500.}, 1.5)]:
    t = time.time(); o = simulate_ftc(c, method="ideal", mode="ML", seed=3000, gamma=GH, harm=HM, res_h=rh, res_dq=rd, lead_h=ld); m = metrics(o)
    OUT[nm] = dict(ripple=float(np.nanmean(m["ripple"])), ripple_max=float(np.nanmax(m["ripple"])), loss=float(np.nanmean(m["loss"])), ipk=float(np.nanmean(m["ipk"])))
    print(nm, {k: round(v, 2) for k, v in OUT[nm].items()}, round(time.time() - t), flush=True)
json.dump(OUT, open("results_res_tune.json", "w"), indent=1)
