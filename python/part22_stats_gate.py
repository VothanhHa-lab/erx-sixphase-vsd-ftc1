"""Review M4 (confidence intervals, McNemar tests on paired decisions) and M5 (noise-dependent gate, residual risk).
Same seeds as the main campaign (part1/part10), so the accuracies reproduce tables acc and cmp.
Output: results_review_m45.json"""
import json
from math import comb, sqrt
from common import *
from baselines import model_residual_rule

R = load_res(); t0 = time.time()


def wilson(x, n, z=1.96):
    p = x / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [100 * (c - h), 100 * (c + h)]


def mcnemar(a, b):
    """exact two-sided McNemar test; a, b boolean arrays of correct decisions"""
    n10 = int((a & ~b).sum()); n01 = int((~a & b).sum()); n = n10 + n01
    if n == 0:
        return dict(n10=0, n01=0, p=1.0)
    k = min(n10, n01)
    p = min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
    return dict(n10=n10, n01=n01, p=p)


def per_case(c, m, full, g, windows=("2.5", "sync")):
    z = zcur(m); n0 = detect(jz(z), g); out = {}
    for w in windows:
        Ns = windows_for(c, w)
        out["C_" + w] = score(c, n0, decide(c_vec(z, n0, Ns), c, n0)[0]).astype(bool)
        out["V_" + w] = score(c, n0, decide(v_vec(z, full["uz"], n0, Ns), c, n0)[0]).astype(bool)
        out["MR_" + w] = score(c, n0, model_residual_rule(m, full, n0, Ns)).astype(bool)
    return out, z, n0, full["uz"]


def summarize(pc):
    o = {}
    for k, a in pc.items():
        x, n = int(a.sum()), len(a)
        o[k] = dict(acc=100 * x / n, ci=wilson(x, n), x=x, n=n)
    for w in ("2.5",):
        o["mcnemar_V_vs_C_" + w] = mcnemar(pc["V_" + w], pc["C_" + w])
        o["mcnemar_V_vs_MR_" + w] = mcnemar(pc["V_" + w], pc["MR_" + w])
    return o


OUT = {}
SETS = [("test_1A", TEST, 1.0, 12, R["gamma1"], 0.035, 8), ("test_5A", TEST, 5.0, 121, R["gamma5"], 0.035, 8),
        ("test_20A", TEST, 20.0, 122, R["gamma20"], 0.035, 8), ("offgrid_1A", OFFGRID, 1.0, 13, R["gamma1"], 0.035, 8)]
for rpm in (3000, 1500):
    Te = 60 / (4 * rpm)
    SETS.append(("light_%d_0.05" % rpm, [(rpm, .05)], 1.0, 9000 + rpm, R["lightload"]["%d_0.05_GA" % rpm]["gamma"],
                 max(0.035, 0.010 + 3.5 * Te + 0.004), 16))
KEEP = {}
for name, pts, nz, seed, g, tr, per in SETS:
    c = make_cases(pts, noise=nz, per=per)
    m, full = simulate(c, seed=seed, t_run=tr, return_full=True)
    pc, z, n0, uz = per_case(c, m, full, g)
    OUT[name] = summarize(pc)
    KEEP[name] = (c, z, n0, uz)
    print(name, round(time.time() - t0), {k: (round(v["acc"], 1), [round(x, 1) for x in v["ci"]]) for k, v in OUT[name].items() if "acc" in v},
          {k: v for k, v in OUT[name].items() if k.startswith("mcnemar")}, flush=True)

# ---------------- M5: gate calibrated per noise level ----------------
GATE = {}
for nz, s_tr, testname in [(1.0, 11, "test_1A"), (5.0, 21, "test_5A"), (20.0, 22, "test_20A")]:
    gname = {1.0: "gamma1", 5.0: "gamma5", 20.0: "gamma20"}[nz]
    ct = make_cases(TRAIN, noise=nz)
    mt, ut = simulate(ct, seed=s_tr if nz == 1.0 else s_tr + 1000, return_u=True)
    zt = zcur(mt); n0t = detect(jz(zt), R[gname]); f = ct["fault"] > 0
    v25 = v_vec(zt, ut, n0t, np.full(len(n0t), 50))
    okt = score(ct, n0t, decide(v25, ct, n0t)[0]).astype(bool)
    wrong = f & ~okt & np.isfinite(v25)
    mx = float(np.abs(v25[wrong]).max()) if wrong.any() else 0.0
    gate_V = 5 * mx
    c, z, n0, uz = KEEP[testname]
    v25 = v_vec(z, uz, n0, np.full(len(n0), 50)); vs = v_vec(z, uz, n0, windows_for(c, "sync"))
    ok25 = score(c, n0, decide(v25, c, n0)[0]).astype(bool); oks = score(c, n0, decide(vs, c, n0)[0]).astype(bool)
    ff = c["fault"] > 0
    res = {}
    for lab, gv in (("fixed_9V", 0.025 * 360), ("cal_%gA" % nz, gate_V)):
        ext = ff & (np.abs(v25) < gv)
        final = np.where(ext, oks, ok25)
        res[lab] = dict(gate_V=float(gv), extended=int(ext.sum()), errors_after=int((ff & ~final).sum()),
                        nf=int(ff.sum()), acc_after=float(100 * final[ff].mean()))
    GATE["%gA" % nz] = dict(train_wrong=int(wrong.sum()), train_wrong_max_V=mx, **res)
    print("gate", nz, GATE["%gA" % nz], flush=True)
OUT["gate"] = GATE
json.dump(OUT, open("results_review_m45.json", "w"), indent=1)
print("done", round(time.time() - t0))
