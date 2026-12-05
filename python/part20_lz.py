"""Review M1: sensitivity of detection/identification to the z-plane inductance L_z.
Plant L_z in {0.05, 0.10, 0.20, 0.30} mH (FEM estimate at rated current: L_zq ~0.05 mH, L_zd ~0.1-0.2 mH).
Variants: (a) controller and locator nominal (L_z = 0.30 mH, PI-GA gains unchanged);
          (b) z-loop gains scaled with L_z (same bandwidth), locator nominal L_z;
          (c) as (b) with matched locator L_z.
Threshold recalibrated on healthy training points in every case. Output: results_review.json["Lz"]."""
import json, os, sys
from common import *
import sim6

OUT = "results_review.json"
RV = json.load(open(OUT)) if os.path.exists(OUT) else {}
G0 = dict(sim6.GAINS["GA"])
L0 = sim6.P["Lz"]


def evalset(c, z, u, g, Lz_loc):
    J = jz(z); n0 = detect(J, g); f = c["fault"] > 0; h = ~f
    o = dict(gamma=float(g), FA=int((n0[h] >= 0).sum()), miss=int((n0[f] < 0).sum()),
             early=int(((n0[f] >= 0) & (n0[f] + 9 < 200)).sum()))
    d = (n0[f] + 9 - 200) / FS * 1e3; d = d[n0[f] >= 0]
    o["dmean"] = float(d.mean()) if len(d) else None
    for w in ("2.5", "sync"):
        Ns = windows_for(c, w)
        o["accC_" + w] = float(100 * decide(c_vec(z, n0, Ns), c, n0)[1].mean())
        o["accV_" + w] = float(100 * decide(v_vec(z, u, n0, Ns, Lz=Lz_loc), c, n0)[1].mean())
    return o


res = {}
t0 = time.time()
for Lz in [0.05e-3, 0.10e-3, 0.20e-3, 0.30e-3]:
    sim6.P["Lz"] = Lz
    for var in ("a", "b", "c"):
        if var == "a" and Lz == L0:
            pass
        if var in ("b", "c") and Lz == L0:
            continue                      # identical to (a)
        if var == "c" and False:
            continue
        gname = "GA"
        if var in ("b", "c"):
            s = Lz / L0
            sim6.GAINS["GA_Lz"] = dict(G0, kpz=G0["kpz"] * s, kiz=G0["kiz"] * s)
            gname = "GA_Lz"
        Lz_loc = Lz if var == "c" else L0
        ch, zh, uh, mh = run(TRAIN, 1.0, 11, classes=[0], gains=gname)
        Jh = jz(zh)
        g, mu, sd = threshold(Jh)
        healthy_zrms = float(np.sqrt(np.mean(np.abs(zh[:, 200:]) ** 2)))
        c, z, u, m = run(TEST, 1.0, 12, gains=gname)
        o = evalset(c, z, u, g, Lz_loc)
        o.update(muJ=float(mu), zrms_healthy=healthy_zrms, ipk=float(np.abs(m[c["fault"] == 0]).max()))
        key = "%.2fmH_%s" % (Lz * 1e3, var)
        res[key] = o
        print(key, round(time.time() - t0, 1), {k: (round(v, 2) if isinstance(v, float) else v) for k, v in o.items()}, flush=True)
sim6.P["Lz"] = L0
RV["Lz"] = res
json.dump(RV, open(OUT, "w"), indent=1)
