"""Regenerate python_ftc_reference.json for the Simulink/MATLAB kit (noise-free exact cases + campaign)."""
import json, sys, numpy as np
from sim_ftc import simulate_ftc
from common import load_res
R = load_res(); G = R["gamma1"]; PL = dict(r_thr=R["plaus"]["r_thr"], mnorm=R["plaus"]["m_thr"] / 360.0)
CASES = [(2500, .4, 1, dict(method="V", mode="ML", th0=0.7)),
         (3000, .35, 4, dict(method="C", mode="MT", th0=1.9)),
         (3000, .35, 4, dict(method="V", mode="ML", th0=1.9, plaus=True, plaus_action="STOP", fault2=8)),
         (2500, .75, 7, dict(method="V", mode="ML", th0=0.3, speed_free=False))]
ex = []
for rpm, ld, f, o in CASES:
    kw = dict(o); kw.pop("plaus", None); f2 = kw.pop("fault2", None)
    c = dict(rpm=np.array([float(rpm)]), load=np.array([ld]), fault=np.array([f]), noise=np.zeros(1))
    out = simulate_ftc(c, gamma=G, spread=0.0, gain_spread=0.0, t_run=0.03, seed=1,
                       plaus=PL if o.get("plaus") else None, fault2=None if f2 is None else np.array([f2]), **kw)
    ex.append(dict(rpm=rpm, load=ld, fault=f, opt=o, dec_switch=int(out["dec_switch"][0]), dec_n=int(out["dec_n"][0]),
                   leg=int(out["post_k"][0]) + 1, flagged=bool(out["flagged"][0]), Te=out["Te"][0].tolist()))
    print(rpm, ld, f, o, ex[-1]["dec_switch"], ex[-1]["dec_n"], ex[-1]["leg"], ex[-1]["flagged"])
json.dump(dict(gamma=G, r_thr=PL["r_thr"], mnorm=PL["mnorm"], exact_cases=ex, campaign=R["ftc"]),
          open(sys.argv[1] if len(sys.argv) > 1 else "python_ftc_reference.json", "w"))
