"""Review v52, M5 add-on: gated C and gated V with the JMAG harmonic back-EMF. Both gates recalibrated on the
harmonic training data (seed 311, as part26) by the same rule (six times the largest wrong-decision magnitude).
Test sets and seeds as part25b.  Output: results_review_v52_m5_harm.json"""
import json
from common import *
HARM = {5: .117, 7: .118, 11: .133, 13: .094}
RV = json.load(open("results_review.json")); g = RV["harm"]["gamma_1A"]["gamma"]; VDC = 360.0
ct = make_cases(TRAIN, noise=1.0)
mt, ut = simulate(ct, seed=311, return_u=True, harm=HARM)
zt = zcur(mt); n0 = detect(jz(zt), g); f = ct["fault"] > 0; N25 = np.full(len(n0), 50)
v = v_vec(zt, ut, n0, N25); cc = c_vec(zt, n0, N25)
OUT = {}
gates = {}
for k, x in (("V", v), ("C", cc)):
    ok = score(ct, n0, decide(x, ct, n0)[0]).astype(bool); w = f & ~ok & np.isfinite(x)
    gates[k] = 6 * float(np.abs(x[w]).max()) if w.any() else 0.0
    OUT["train_" + k] = dict(wrong=int(w.sum()), max_wrong=float(np.abs(x[w]).max()) if w.any() else 0.0,
                             median_correct=float(np.median(np.abs(x[f & ok]))), gate=gates[k])
print(OUT, flush=True)
for name, pts, seed, per, gg in [("test_1A", TEST, 12 + 400 - 1, 8, g), ("light_3000_0.05", [(3000, .05)], 6000 + 3005, 16, RV["harm"]["3000_0.05"]["gamma"])]:
    c = make_cases(pts, noise=1.0, per=per)
    m, u = simulate(c, seed=seed, t_run=0.035, return_u=True, harm=HARM)
    z = zcur(m); n0 = detect(jz(z), gg); f = c["fault"] > 0
    Ns = windows_for(c, "sync"); N25 = np.full(len(n0), 50)
    o = {}
    for k, fn in (("V", lambda N: v_vec(z, u, n0, N)), ("C", lambda N: c_vec(z, n0, N))):
        x25 = fn(N25); xs = fn(Ns)
        p25 = decide(x25, c, n0)[0]; ps = decide(xs, c, n0)[0]
        gate = np.abs(x25) >= gates[k]
        pg = np.where(gate, p25, ps)
        td = (n0 + np.where(gate, 50, Ns) - 1 - 200) / FS * 1e3
        o[k] = dict(acc25=float(100 * np.mean((p25 == c["fault"])[f])), acc_gated=float(100 * np.mean((pg == c["fault"])[f])),
                    deferred=int((f & ~gate).sum()), n=int(f.sum()), t_dec_mean=float(np.mean(td[f])))
    OUT[name] = o; print(name, o, flush=True)
json.dump(OUT, open("results_review_v52_m5_harm.json", "w"), indent=1)
