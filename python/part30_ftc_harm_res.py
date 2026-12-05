"""FTC with the JMAG harmonic back-EMF and harmonic resonant terms after reconfiguration:
z axes at 5we and 7we, d-q axes at 12we (11th/13th), k = 500 Ohm/s each, prewarped, delay-compensating lead 1.5 Ts*h*we.
Threshold and gate recalibrated on harmonic training data (part21, part26). Scenarios A and B, methods none/ideal/C/V."""
import json, time
from common import *
from sim_ftc import simulate_ftc
from ftc_metrics import metrics
RV = json.load(open("results_review.json")); GH = RV["harm"]["gamma_1A"]["gamma"]
MF = json.load(open("results_review_ftc.json"))["B_harm_gate"]["V"]["m_fast"]
HM = {5: .117, 7: .118, 11: .133, 13: .094}; RH = {5: 500., 7: 500.}; RD = {12: 500.}
t0 = time.time(); OUT = dict(res_h=RH, res_dq=RD, m_fast=MF)
def summ(o, c):
    m = metrics(o); legok = o["post_k"] == (c["fault"] - 1) // 2
    d = {k: dict(mean=float(np.nanmean(v)), max=float(np.nanmax(v)) if np.isfinite(v).any() else None) for k, v in m.items()}
    i = o["iph"]; sf = o["s_fault"]; toc = ((np.abs(i[:, sf:]).max(2) > 1.05 * 320).sum(1) / FS * 1e3)
    d["t_oc"] = dict(mean=float(toc.mean()), max=float(toc.max())); d["leg_ok"] = int(legok.sum()); d["N"] = len(legok)
    return d
A = [(1500, .4), (2500, .4), (3000, .35)]; Bp = [(1500, .8), (2500, .75), (3000, .7)]
for nm, pts, kw in [("A", A, dict(seed=3000)), ("B", Bp, dict(seed=3100, speed_free=False))]:
    c = make_cases(pts, noise=1.0, per=2, classes=range(1, 13)); OUT[nm] = {}
    for meth in ["none", "ideal", "C", "V"]:
        o = simulate_ftc(c, method=meth, mode="ML", gamma=GH, harm=HM, res_h=RH, res_dq=RD, m_fast=MF, **kw)
        OUT[nm][meth] = summ(o, c)
        print(nm, meth, {k: (round(v["mean"], 2) if isinstance(v, dict) else v) for k, v in OUT[nm][meth].items()}, round(time.time() - t0), flush=True)
        json.dump(OUT, open("results_ftc_harm_res.json", "w"), indent=1)
