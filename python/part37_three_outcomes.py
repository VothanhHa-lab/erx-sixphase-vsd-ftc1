"""Three outcomes of the same open-switch fault (A_U, 2500 rpm, 0.4 of rated torque, speed loop, 1 A noise):
(1) no fault-tolerant action, (2) gated-V-triggered fault-tolerant control, (3) double fault A_U + X_L flagged by the
plausibility test -> safe stop.  Output: three_outcomes.npz (traces) and printed summary."""
from common import *
from sim_ftc import simulate_ftc
R = load_res(); G = R["gamma1"]; PL = dict(r_thr=R["plaus"]["r_thr"], mnorm=R["plaus"]["m_thr"] / 360.0)
c = dict(rpm=np.array([2500.0]), load=np.array([0.4]), fault=np.array([1]), noise=np.array([1.0]))
kw = dict(seed=3170, gamma=G, speed_free=True, t_run=0.20, th0=0.7)
O = {"none": simulate_ftc(c, method="none", mode="ML", **kw),
     "ftc": simulate_ftc(c, method="V", mode="ML", **kw),
     "stop": simulate_ftc(c, method="V", mode="ML", plaus=PL, plaus_action="STOP", fault2=np.array([8]), **kw)}
out = {}
for k, o in O.items():
    sf = o["s_fault"]; out[k + "_Te"] = o["Te"][0]; out[k + "_wm"] = o["wm"][0]; out[k + "_i"] = o["iph"][0]
    out[k + "_sf"] = sf; out[k + "_dec"] = int(o["dec_n"][0])
    Te = o["Te"][0]; i = o["iph"][0]
    post = slice(sf + 600, None)
    print(k, "dec %.2f ms" % ((o["dec_n"][0] - sf) / 20.0), "flag", bool(o["flagged"][0]), "leg", int(o["post_k"][0]),
          "Te post mean %.1f ptp %.1f" % (Te[post].mean(), np.ptp(Te[post])), "ipk %.2f pu" % (np.abs(i[sf:, :]).max() / 320),
          "speed end %.0f rpm" % (o["wm"][0][-1] * 60 / 2 / np.pi))
np.savez("three_outcomes.npz", **out)
