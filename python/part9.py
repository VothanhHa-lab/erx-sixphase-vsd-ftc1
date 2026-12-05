# light-load mechanism: z integrator removed, and z integrator frozen at the alarm (PI-GA)
from common import *
import sim6
R = load_res(); sim6.GAINS["GA_noIz"] = dict(sim6.GAINS["GA"], kiz=1e-9); out = {}
for rpm, l in [(3000, .05), (3000, .1)]:
    for tag, kw in [("noIz", dict(gains="GA_noIz")), ("freeze", {})]:
        gk = kw.get("gains", "GA")
        ch, zh, uh, mh = run([(rpm, l)], 1.0, 5000 + rpm, classes=[0], per=16, gains=gk); g, _, _ = threshold(jz(zh))
        if tag == "freeze": kw = dict(freeze_gamma=g)
        c, z, u, m = run([(rpm, l)], 1.0, 6000 + rpm, per=16, **kw)
        o, n0 = full_eval(c, z, u, g, windows=("sync",)); f = c["fault"] > 0
        out["%s_%d_%.2f" % (tag, rpm, l)] = dict(accC_sync=o["accC_sync"], accV_sync=o["accV_sync"],
            cmag=float(np.nanmean(abs(c_vec(z, n0, windows_for(c, "sync"))[f]))))
R["zloop_mechanism"] = out; save_res(R); print(out)
