"""Review M8: a stronger, data-driven baseline trained on the same simulated information.
Features from the 2.5 ms window after the alarm (identical inputs to the proposed locator plus phase-domain means):
  current centroid and fault-voltage vector (cos, sin of angle, log magnitude), mean phase currents of the window
  normalized by the pre-fault current amplitude, z RMS over the window normalized by the threshold.
Classifiers: random forest (300 trees) and RBF-SVM (C and gamma chosen by 5-fold CV on the training set only).
Trained on the training points (1 A noise, all 12 fault classes, per=8), tested on the same test, off-grid,
20 A and light-load data as part22 (same seeds).  Output: results_review_m8.json"""
import json
from common import *
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GridSearchCV, StratifiedKFold

R = load_res(); t0 = time.time()
W = 50   # 2.5 ms at 20 kHz


def feats(c, m, u, g):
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
    X = np.array(X)
    return X, n0, cv, vv


def dataset(pts, nz, seed, g, per=8, t_run=0.035):
    c = make_cases(pts, noise=nz, per=per)
    m, u = simulate(c, seed=seed, t_run=t_run, return_u=True)
    X, n0, cv, vv = feats(c, m, u, g)
    return c, X, n0, cv, vv


# training data: 1 A training points (same as the threshold calibration seed), faults only
ct, Xt, n0t, _, _ = dataset(TRAIN, 1.0, 11, R["gamma1"])
mt = (ct["fault"] > 0) & np.isfinite(Xt).all(1)
yt = ct["fault"][mt]; Xt = Xt[mt]
print("train", Xt.shape, round(time.time() - t0), flush=True)
rf = RandomForestClassifier(n_estimators=300, random_state=0).fit(Xt, yt)
svm = GridSearchCV(make_pipeline(StandardScaler(), SVC(kernel="rbf")),
                   dict(svc__C=[1, 10, 100, 1000], svc__gamma=["scale", 0.01, 0.1, 1.0]),
                   cv=StratifiedKFold(5, shuffle=True, random_state=0)).fit(Xt, yt)
print("svm best", svm.best_params_, round(svm.best_score_, 4), flush=True)

OUT = dict(train_n=int(len(yt)), svm_params={k: str(v) for k, v in svm.best_params_.items()}, svm_cv=float(svm.best_score_))
SETS = [("test_1A", TEST, 1.0, 12, R["gamma1"], 0.035, 8), ("test_5A", TEST, 5.0, 121, R["gamma5"], 0.035, 8),
        ("test_20A", TEST, 20.0, 122, R["gamma20"], 0.035, 8), ("offgrid_1A", OFFGRID, 1.0, 13, R["gamma1"], 0.035, 8)]
for rpm in (3000, 1500):
    Te = 60 / (4 * rpm)
    SETS.append(("light_%d_0.05" % rpm, [(rpm, .05)], 1.0, 9000 + rpm, R["lightload"]["%d_0.05_GA" % rpm]["gamma"],
                 max(0.035, 0.010 + 3.5 * Te + 0.004), 16))
for name, pts, nz, seed, g, tr, per in SETS:
    c, X, n0, cv, vv = dataset(pts, nz, seed, g, per=per, t_run=tr)
    f = c["fault"] > 0; ok = np.isfinite(X).all(1)
    res = {}
    for lab, mdl in (("RF", rf), ("SVM", svm)):
        pred = np.zeros(len(f), int); pred[ok] = mdl.predict(X[ok])
        res[lab] = float(100 * np.mean(pred[f] == c["fault"][f]))
    res["V"] = float(100 * np.mean(decide(vv, c, n0)[0][f] == c["fault"][f]))
    res["C"] = float(100 * np.mean(decide(cv, c, n0)[0][f] == c["fault"][f]))
    res["n_faults"] = int(f.sum())
    OUT[name] = res
    print(name, {k: (round(v, 1) if isinstance(v, float) else v) for k, v in res.items()}, round(time.time() - t0), flush=True)
json.dump(OUT, open("results_review_m8.json", "w"), indent=1)
print("done")
