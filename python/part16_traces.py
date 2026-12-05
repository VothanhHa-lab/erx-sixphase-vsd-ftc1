# illustrative traces for figure fig_ftc (one case per scenario where V decides earlier than C)
from common import *
from sim_ftc import simulate_ftc
R = load_res(); G = R["gamma1"]; TR = {}
for sc, pt, sfree, seed in [("B", (2500, .75), False, 3150), ("A", (1500, .4), True, 3160)]:
    c = make_cases([pt], noise=1.0, per=1, classes=range(1, 13)); O = {}
    for meth in ["none", "ideal", "C", "V"]:
        O[meth] = simulate_ftc(c, method=meth, mode="ML", seed=seed, gamma=G, speed_free=sfree)
    sf = O["V"]["s_fault"]; gain = (O["C"]["dec_n"] - O["V"]["dec_n"]) / 20.0
    b = int(np.argmax(gain)); print(sc, "case", b, "fault", NAMES[c["fault"][b]], "C %.2f ms V %.2f ms" % ((O["C"]["dec_n"][b] - sf) / 20, (O["V"]["dec_n"][b] - sf) / 20))
    for meth, o in O.items():
        TR[sc + "_" + meth] = dict(Te=o["Te"][b], wm=o["wm"][b], i=o["iph"][b], dec=int(o["dec_n"][b]), sf=sf)
    TR[sc + "_info"] = dict(fault=int(c["fault"][b]), rpm=pt[0], load=pt[1])
np.savez("ftc_traces.npz", **{k + "_" + kk: np.asarray(vv) for k, v in TR.items() for kk, vv in v.items()})
