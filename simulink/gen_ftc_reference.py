"""Regenerate python_ftc_reference.json for the Simulink/MATLAB kit (noise-free exact cases + campaign).
Cases 1-4: main model. Case 5: JMAG harmonic back-EMF (fixed phases) with harmonic resonant terms.
Case 6: first-order FE saturation. Case 7: finite-element z-plane inductance (0.075 mH, scaled z gains and k_r).
The 'opt' of each case uses the MATLAB option names of erx_case_params_ftc.m; to_py() translates them."""
import json, sys, numpy as np
import sim6
from sim_ftc import simulate_ftc, sat_fe
from common import load_res
R = load_res(); G = R["gamma1"]; PL = dict(r_thr=R["plaus"]["r_thr"], mnorm=R["plaus"]["m_thr"] / 360.0)
HA = [0.117, 0.118, 0.133, 0.094]; HPH = [0.3, 1.1, 2.0, 4.0]
CASES = [(2500, .4, 1, dict(method="V", mode="ML", th0=0.7)),
         (3000, .35, 4, dict(method="C", mode="MT", th0=1.9)),
         (3000, .35, 4, dict(method="V", mode="ML", th0=1.9, plaus=True, plaus_action="STOP", fault2=8)),
         (2500, .75, 7, dict(method="V", mode="ML", th0=0.3, speed_free=False)),
         (2500, .4, 3, dict(method="V", mode="ML", th0=1.2, gamma=39.3245562, m_fast=0.2792, harm=HA, harm_ph=HPH,
                             res_h=[500.0, 500.0], res_dq=500.0)),
         (2500, .75, 7, dict(method="V", mode="ML", th0=0.3, speed_free=False, sat=True)),
         (2500, .4, 1, dict(method="V", mode="ML", th0=0.7, gamma=16.24, Lz=0.075e-3, zscale=0.25, kr=375.0))]


def to_py(o):
    kw = {k: v for k, v in o.items() if k in ("method", "mode", "th0", "plaus_action", "speed_free", "gamma", "m_fast", "kr")}
    if "harm" in o:
        kw["harm"] = dict(zip([5, 7, 11, 13], o["harm"])); kw["harm_phase"] = dict(zip([5, 7, 11, 13], o["harm_ph"]))
    if o.get("sat"):
        kw["sat"] = sat_fe
    if "res_h" in o:
        kw["res_h"] = {5: o["res_h"][0], 7: o["res_h"][1]}
    if o.get("res_dq"):
        kw["res_dq"] = {12: o["res_dq"]}
    if "Lz" in o:
        kw["Lz_n"] = o["Lz"]
    return kw


ex = []
L0 = sim6.P["Lz"]; G0 = dict(sim6.GAINS["GA"])
for rpm, ld, f, o in CASES:
    kw = to_py(o); f2 = o.get("fault2")
    kw.setdefault("gamma", G)
    sim6.P["Lz"] = o.get("Lz", L0)
    sc = o.get("zscale", 1.0); sim6.GAINS["GA_ref"] = dict(G0, kpz=G0["kpz"] * sc, kiz=G0["kiz"] * sc)
    c = dict(rpm=np.array([float(rpm)]), load=np.array([ld]), fault=np.array([f]), noise=np.zeros(1))
    out = simulate_ftc(c, spread=0.0, gain_spread=0.0, t_run=0.03, seed=1, gains="GA_ref",
                       plaus=PL if o.get("plaus") else None, fault2=None if f2 is None else np.array([f2]), **kw)
    ex.append(dict(rpm=rpm, load=ld, fault=f, opt=o, dec_switch=int(out["dec_switch"][0]), dec_n=int(out["dec_n"][0]),
                   leg=int(out["post_k"][0]) + 1, flagged=bool(out["flagged"][0]), Te=out["Te"][0].tolist()))
    print(rpm, ld, f, {k: v for k, v in o.items() if k not in ("harm", "harm_ph")}, ex[-1]["dec_switch"], ex[-1]["dec_n"], ex[-1]["leg"], ex[-1]["flagged"])
sim6.P["Lz"] = L0
json.dump(dict(gamma=G, r_thr=PL["r_thr"], mnorm=PL["mnorm"], exact_cases=ex, campaign=R["ftc"]),
          open(sys.argv[1] if len(sys.argv) > 1 else "python_ftc_reference.json", "w"))
