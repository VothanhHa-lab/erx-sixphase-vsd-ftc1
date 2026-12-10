"""Review v52, M4 and M5.
M4: Wilson 95 % intervals and exact McNemar tests on paired per-case decisions (faults only, 2.5 ms):
    C, V, gated V (9 V gate, deferred decisions by the one-period V), and the RBF-SVM baseline of part25
    (same features, training data and seeds as part25, so its accuracies reproduce results_review_m8.json).
M5: centroid trigger with a magnitude gate calibrated like m_fast (six times the largest |C| of a wrong
    2.5 ms decision on the 1 A training points), accuracy and deferral on the same sets.
Output: results_review_v52_m4m5.json"""
import json
from math import comb, sqrt
from common import *
from sklearn.svm import SVC
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GridSearchCV, StratifiedKFold

R = load_res(); t0 = time.time(); W = 50; VDC = 360.0; MF = 0.025


def wilson(x, n, z=1.96):
    p = x / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [100 * (c - h), 100 * (c + h)]


def mcnemar(a, b):
    n10 = int((a & ~b).sum()); n01 = int((~a & b).sum()); n = n10 + n01
    if n == 0:
        return dict(n10=0, n01=0, p=1.0)
    k = min(n10, n01)
    return dict(n10=n10, n01=n01, p=min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n))


def feats(c, m, u, g):   # identical to part25_ml_baseline.feats
    z = zcur(m); J = jz(z); n0 = detect(J, g)
    Ns = np.full(len(n0), W)
    cv = c_vec(z, n0, Ns); vv = v_vec(z, u, n0, Ns)
    X = []
    for b in range(len(n0)):
        if n0[b] < 0 or n0[b] + W > m.shape[1]:
            X.append(np.full(13, np.nan)); continue
        s = slice(n0[b], n0[b] + W)
        ipre = np.abs(m[b, max(0, n0[b] - 400):n0[b], :]).max() + 1e-6
        mp = m[b, s, :].mean(0) / ipre
        X.append(np.r_[np.cos(np.angle(cv[b])), np.sin(np.angle(cv[b])), np.log1p(abs(cv[b])),
                       np.cos(np.angle(vv[b])), np.sin(np.angle(vv[b])), np.log1p(abs(vv[b])), mp,
                       np.sqrt(np.mean(np.abs(z[b, s]) ** 2)) / g])
    return np.array(X), n0, cv, vv, z


def dataset(pts, nz, seed, g, per=8, t_run=0.035):
    c = make_cases(pts, noise=nz, per=per)
    m, u = simulate(c, seed=seed, t_run=t_run, return_u=True)
    X, n0, cv, vv, z = feats(c, m, u, g)
    return c, X, n0, cv, vv, z, u


# ---- training data (1 A training points, seed 11, as part25 and the gate calibration) ----
ct, Xt, n0t, cvt, vvt, zt, ut = dataset(TRAIN, 1.0, 11, R["gamma1"])
ft = ct["fault"] > 0
okC_t = (decide(cvt, ct, n0t)[0] == ct["fault"]) & ft
wrongC = ft & ~okC_t & np.isfinite(cvt)
okV_t = (decide(vvt, ct, n0t)[0] == ct["fault"]) & ft
wrongV = ft & ~okV_t & np.isfinite(vvt)
CAL = dict(train_faults=int(ft.sum()),
           C_wrong=int(wrongC.sum()), C_wrong_mag=dict(max=float(np.abs(cvt[wrongC]).max()), median=float(np.median(np.abs(cvt[wrongC])))),
           C_correct_mag=dict(median=float(np.median(np.abs(cvt[okC_t]))), min=float(np.abs(cvt[okC_t]).min()),
                              p10=float(np.percentile(np.abs(cvt[okC_t]), 10))),
           V_wrong=int(wrongV.sum()), V_wrong_mag_max=float(np.abs(vvt[wrongV]).max()))
c_fast = 6.0 * CAL["C_wrong_mag"]["max"]          # same rule as m_fast (about six times the largest error magnitude)
CAL["c_fast_A"] = c_fast
# share of correct training decisions that the gate would also defer
CAL["train_deferred_share"] = float(100 * np.mean(np.abs(cvt[ft]) < c_fast))
print("calibration", CAL, round(time.time() - t0), flush=True)

mt = ft & np.isfinite(Xt).all(1)
svm = GridSearchCV(make_pipeline(StandardScaler(), SVC(kernel="rbf")),
                   dict(svc__C=[1, 10, 100, 1000], svc__gamma=["scale", 0.01, 0.1, 1.0]),
                   cv=StratifiedKFold(5, shuffle=True, random_state=0)).fit(Xt[mt], ct["fault"][mt])
print("svm", svm.best_params_, round(time.time() - t0), flush=True)

SETS = [("test_1A", TEST, 1.0, 12, R["gamma1"], 0.035, 8), ("test_5A", TEST, 5.0, 121, R["gamma5"], 0.035, 8),
        ("test_20A", TEST, 20.0, 122, R["gamma20"], 0.035, 8), ("offgrid_1A", OFFGRID, 1.0, 13, R["gamma1"], 0.035, 8)]
for rpm in (3000, 1500):
    Te = 60 / (4 * rpm)
    SETS.append(("light_%d_0.05" % rpm, [(rpm, .05)], 1.0, 9000 + rpm, R["lightload"]["%d_0.05_GA" % rpm]["gamma"],
                 max(0.035, 0.010 + 3.5 * Te + 0.004), 16))
OUT = dict(calibration=CAL)
for name, pts, nz, seed, g, tr, per in SETS:
    c, X, n0, cv, vv, z, u = dataset(pts, nz, seed, g, per=per, t_run=tr)
    f = c["fault"] > 0; ok = np.isfinite(X).all(1)
    Nsync = windows_for(c, "sync")
    cs = c_vec(z, n0, Nsync); vs = v_vec(z, u, n0, Nsync)
    pr = {}
    pr["C"] = decide(cv, c, n0)[0]; pr["V"] = decide(vv, c, n0)[0]
    pC_s = decide(cs, c, n0)[0]; pV_s = decide(vs, c, n0)[0]
    gV = np.abs(vv) / VDC >= MF; gC = np.abs(cv) >= c_fast
    pr["Vg"] = np.where(gV, pr["V"], pV_s); pr["Cg"] = np.where(gC, pr["C"], pC_s)
    p_s = np.zeros(len(f), int); p_s[ok] = svm.predict(X[ok]); pr["SVM"] = p_s
    corr = {k: (p == c["fault"])[f] for k, p in pr.items()}
    o = {}
    for k, a in corr.items():
        x, n = int(a.sum()), len(a); o[k] = dict(acc=100 * x / n, ci=wilson(x, n), x=x, n=n)
    # decision time from the fault (ms): alarm sample + window, deferred cases use one period
    Nfast = np.full(len(n0), W)
    for k, gate in (("Vg", gV), ("Cg", gC)):
        Nw = np.where(gate, Nfast, Nsync)
        td = (n0 + Nw - 1 - 200) / FS * 1e3
        o[k]["deferred"] = int((f & ~gate).sum()); o[k]["t_dec_mean"] = float(np.mean(td[f])); o[k]["t_dec_max"] = float(np.max(td[f]))
    o["C_sync_t_dec_mean"] = float(np.mean(((n0 + Nsync - 1 - 200) / FS * 1e3)[f]))
    for a, b in [("V", "C"), ("V", "SVM"), ("Vg", "SVM"), ("Vg", "Cg"), ("Cg", "C")]:
        o["mcnemar_%s_vs_%s" % (a, b)] = mcnemar(corr[a], corr[b])
    OUT[name] = o
    print(name, {k: (round(v["acc"], 1), [round(x, 1) for x in v["ci"]], v.get("deferred"), round(v.get("t_dec_mean", 0), 2)) for k, v in o.items() if isinstance(v, dict) and "acc" in v},
          {k: (v["n10"], v["n01"], round(v["p"], 4)) for k, v in o.items() if k.startswith("mcnemar")}, round(time.time() - t0), flush=True)
json.dump(OUT, open("results_review_v52_m4m5.json", "w"), indent=1)
print("done", round(time.time() - t0))
