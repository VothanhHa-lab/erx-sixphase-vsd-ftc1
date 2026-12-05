"""Review M8 (cont.): data-driven baseline under a change not seen in training (JMAG harmonic back-EMF).
Models trained exactly as in part25 (sinusoidal EMF); tested on harmonic-EMF data with the recalibrated threshold."""
import json
import part25_ml_baseline as B
from common import *
HARM = {5: .117, 7: .118, 11: .133, 13: .094}
RV = json.load(open("results_review.json")); g = RV["harm"]["gamma_1A"]["gamma"]
OUT = json.load(open("results_review_m8.json")); OUT["harm_shift"] = {}
for name, pts, seed, tr, per, gg in [("test_1A", TEST, 12 + 400 - 1, 0.035, 8, g), ("light_3000_0.05", [(3000, .05)], 6000 + 3005, 0.035, 16, RV["harm"]["3000_0.05"]["gamma"])]:
    c = make_cases(pts, noise=1.0, per=per)
    m, u = simulate(c, seed=seed, t_run=tr, return_u=True, harm=HARM)
    X, n0, cv, vv = B.feats(c, m, u, gg)
    f = c["fault"] > 0; ok = np.isfinite(X).all(1); res = {}
    for lab, mdl in (("RF", B.rf), ("SVM", B.svm)):
        pred = np.zeros(len(f), int); pred[ok] = mdl.predict(X[ok]); res[lab] = float(100 * np.mean(pred[f] == c["fault"][f]))
    res["V"] = float(100 * np.mean(decide(vv, c, n0)[0][f] == c["fault"][f])); res["C"] = float(100 * np.mean(decide(cv, c, n0)[0][f] == c["fault"][f]))
    OUT["harm_shift"][name] = res; print(name, res, flush=True)
json.dump(OUT, open("results_review_m8.json", "w"), indent=1)
