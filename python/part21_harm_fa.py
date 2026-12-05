"""Review M2 + M3.
M2: main diagnosis results with the JMAG no-load harmonic back-EMF (5th-13th) in the plant, threshold recalibrated.
M3: transient false-alarm runs with seeds independent of those used during design (part5 used 500+nz / 600+nz),
    for the sinusoidal and the harmonic back-EMF. Output: results_review.json["harm"], ["fa_indep"]."""
import json, os
from common import *

OUT = "results_review.json"
RV = json.load(open(OUT)) if os.path.exists(OUT) else {}
HARM = {5: .117, 7: .118, 11: .133, 13: .094}
t0 = time.time()


def ev(c, z, u, g):
    o, n0 = full_eval(c, z, u, g, windows=("10", "2.5", "sync"))
    return {k: v for k, v in o.items() if not k.startswith(("maxerr", "incomplete", "ready_max"))}


# ---------------- M2: harmonic back-EMF campaign ----------------
H = {}
gam = {}
for nz, s in [(1, 11), (5, 21), (20, 22)]:
    ch, zh, uh, mh = run(TRAIN, nz, s + 300, classes=[0], harm=HARM)
    g, mu, sd = threshold(jz(zh)); gam[nz] = g
    H["gamma_%dA" % nz] = dict(gamma=float(g), muJ=float(mu), sdJ=float(sd))
    for nm, pts, ss in [("test", TEST, s + 400), ("offgrid", OFFGRID, s + 500)]:
        if nz != 1 and nm == "offgrid":
            continue
        c, z, u, m = run(pts, nz, ss, harm=HARM)
        H["%s_%dA" % (nm, nz)] = ev(c, z, u, g)
        print(nm, nz, round(time.time() - t0), {k: round(v, 2) for k, v in H["%s_%dA" % (nm, nz)].items() if isinstance(v, float)}, flush=True)
for rpm, ld in [(300, .6), (1500, .05), (3000, .05), (3000, .7)]:
    Te_ms = 60 / (4 * rpm) * 1e3
    trun = max(0.035, 0.010 + (Te_ms * 1.5 + 2 * Te_ms + 4) / 1e3)
    ch, zh, uh, mh = run([(rpm, ld)], 1.0, 5000 + rpm + int(ld * 100), t_run=trun, classes=[0], per=16, harm=HARM)
    g, _, _ = threshold(jz(zh))
    c, z, u, m = run([(rpm, ld)], 1.0, 6000 + rpm + int(ld * 100), t_run=trun, per=16, harm=HARM)
    H["%d_%.2f" % (rpm, ld)] = ev(c, z, u, g)
    print(rpm, ld, round(time.time() - t0), {k: round(v, 2) for k, v in H["%d_%.2f" % (rpm, ld)].items() if isinstance(v, float)}, flush=True)
RV["harm"] = H
json.dump(RV, open(OUT, "w"), indent=1)


# ---------------- M3: independent transient false-alarm runs ----------------
def transients(nz, g, seed_prof, seed_sim, harm=None, B=128, Tsim=1.5):
    rng = np.random.default_rng(seed_prof)
    K = 7
    sp = rng.uniform(300, 3000, (B, K)); sp[rng.random((B, K)) < 0.08] *= -1
    ov = rng.random((B, K)) < 0.08; sp[ov] = rng.uniform(3000, 3300, ov.sum())
    step = rng.random((B, K)) < 0.3
    ld = rng.uniform(0, 1.0, (B, K)); ld[rng.random((B, K)) < 0.15] = 0

    def profile(t, Bn, sp=sp, ld=ld, step=step):
        tt = max(t - 0.01, 0); k = min(int(tt // 0.25), K - 1); tk = tt - k * 0.25
        prev = sp[:, k - 1] if k > 0 else sp[:, 0]
        a = np.where(step[:, k], 1.0, min(tk / 0.15, 1.0))
        r = prev + (sp[:, k] - prev) * a
        return r, np.minimum(ld[:, k], tcap(r)) * np.sign(np.where(r == 0, 1, r))
    c = dict(rpm=sp[:, 0].copy(), load=ld[:, 0].copy(), fault=np.zeros(B, int), noise=np.full(B, float(nz)))
    kw = dict(harm=harm) if harm else {}
    m = simulate(c, seed=seed_sim, t_run=Tsim, profile=profile, **kw)
    if isinstance(m, tuple):
        m = m[0]
    J = jz(zcur(m)); J[:, :400] = np.nan
    n0 = detect(J, g)
    return dict(gamma=float(g), runs=B, time_s=float(B * (Tsim - 0.02)), alarms=int((n0 >= 0).sum()),
                max_ratio=float(np.nanmax(J, 1).max() / g))


R = load_res()
FAI = {}
for nz in [1, 5, 20]:
    g_sin = R["gamma1"] if nz == 1 else R["gamma%d" % nz]
    FAI["sin_%dA" % nz] = transients(nz, g_sin, 900 + nz, 950 + nz)
    FAI["harm_%dA" % nz] = transients(nz, gam[nz], 900 + nz, 970 + nz, harm=HARM)
    print("FA", nz, FAI["sin_%dA" % nz], FAI["harm_%dA" % nz], round(time.time() - t0), flush=True)
RV = json.load(open(OUT)) if os.path.exists(OUT) else {}
RV["fa_indep"] = FAI
json.dump(RV, open(OUT, "w"), indent=1)
print("done", round(time.time() - t0))
