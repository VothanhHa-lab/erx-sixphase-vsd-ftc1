import numpy as np, json, os, pickle, time
from sim6 import simulate as _simulate, NAMES, ANALYTIC, P, T, TH
import sim6
# Operating conditions of the paper: 360 V DC link with field weakening, extended inverter model
# (device drops, discontinuous conduction), speed held during an 80 ms pre-roll and free afterwards.
DROPS = dict(Vce0=1.0, rce=2.0e-3, Vf0=1.0, rd=1.5e-3)
CFG = dict(Vdc=360.0, fw=True, drops=DROPS, dcm=True, speed_fixed="pre", t_pre=0.08)
IDEAL = dict(drops=None, dcm=False)          # ideal inverter model at the same voltage


def simulate(cases, **kw):
    for k, v in CFG.items():
        kw.setdefault(k, v)
    return _simulate(cases, **kw)


sim6.simulate_paper = simulate


def tcap(rpm):
    """load capability of the 360 V drive (fraction of rated torque) used to bound transient load profiles"""
    return np.clip(1 - (np.abs(rpm) - 2000.0) * 0.3 / 1000.0, 0.55, 1.0)
from diag import FS, TEST, VAL, TRAIN, OFFGRID, make_cases, zcur, jz, threshold, detect, centroid, classify, score

RES = "results360.json"


def load_res():
    return json.load(open(RES)) if os.path.exists(RES) else {}


def save_res(R):
    json.dump(R, open(RES, "w"), indent=1, default=float)


def ns_period(rpm):
    return int(round(FS * 60 / (4 * rpm)))


def run(points, noise, seed, t_run=0.035, per=8, classes=range(13), **kw):
    c = make_cases(points, noise=noise, per=per, classes=classes)
    m, u = simulate(c, seed=seed, t_run=t_run, return_u=True, **kw)
    return c, zcur(m), u, m


def windows_for(c, w):
    if w == "sync":
        return np.array([ns_period(r) for r in c["rpm"]])
    return np.full(len(c["rpm"]), int(round(float(w) * 20)))


def c_vec(z, n0, Ns):
    out = np.full(len(n0), np.nan + 0j)
    for b in range(len(n0)):
        if n0[b] >= 0 and n0[b] + Ns[b] <= z.shape[1]:
            out[b] = z[b, n0[b]:n0[b] + Ns[b]].mean()
    return out


def v_vec(z, u, n0, Ns, Rs=P["Rs"], Lz=P["Lz"]):
    """mean z-plane fault-voltage estimate: Rs*mean(iz) + Lz*(iz_end-iz_start)/W - mean(uz*)"""
    out = np.full(len(n0), np.nan + 0j)
    for b in range(len(n0)):
        a, N = n0[b], Ns[b]
        if a >= 0 and a + N <= z.shape[1]:
            s = slice(a, a + N)
            out[b] = Rs * z[b, s].mean() + Lz * (z[b, a + N - 1] - z[b, a]) / (N / FS) - u[b, s].mean()
    return out


def true_ref(c):
    return np.array([ANALYTIC[NAMES[k]] if k > 0 else 0.0 for k in c["fault"]])


def decide(vec, c, n0):
    pred = np.zeros(len(n0), int)
    ok = np.isfinite(vec)
    pred[ok] = classify(vec[ok], ANALYTIC)[0]
    sc = score(c, n0, pred)
    f = c["fault"] > 0
    err = np.full(len(n0), np.nan)
    tr = true_ref(c)
    err[ok] = np.degrees(np.abs(np.angle(np.exp(1j * (np.angle(vec[ok]) - tr[ok])))))
    resid = np.full(len(n0), np.nan)
    resid[ok] = np.degrees(classify(vec[ok], ANALYTIC)[1])
    return pred, sc, err, resid


def full_eval(c, z, u, g, windows=("10", "5", "2.5", "sync")):
    J = jz(z)
    n0 = detect(J, g)
    f = c["fault"] > 0
    h = ~f
    o = dict(FA=int((n0[h] >= 0).sum()), Nh=int(h.sum()), miss=int((n0[f] < 0).sum()),
             early=int(((n0[f] >= 0) & (n0[f] + 9 < 200)).sum()), Nf=int(f.sum()), gamma=float(g))
    d = (n0[f] + 9 - 200) / FS * 1e3
    d = d[n0[f] >= 0]
    if len(d):
        o.update(dmean=float(d.mean()), dp95=float(np.percentile(d, 95)), dmax=float(d.max()))
    for w in windows:
        Ns = windows_for(c, w)
        for name, vec in (("C", c_vec(z, n0, Ns)), ("V", v_vec(z, u, n0, Ns))):
            pred, sc, err, resid = decide(vec, c, n0)
            o["acc%s_%s" % (name, w)] = float(100 * sc.mean())
            o["maxerr%s_%s" % (name, w)] = float(np.nanmax(err[f])) if np.isfinite(err[f]).any() else None
            o["incomplete%s_%s" % (name, w)] = int((~np.isfinite(vec[f])).sum())
        ready = (n0[f] + Ns[f] - 1 - 200) / FS * 1e3
        o["ready_mean_" + w] = float(np.nanmean(ready))
        o["ready_max_" + w] = float(np.nanmax(ready))
    return o, n0


def phase_mean_rule(m, n0, Ns):
    """phase-domain average-current principle: phase with largest |mean|, polarity from sign"""
    pred = np.zeros(len(n0), int)
    for b in range(len(n0)):
        if n0[b] >= 0 and n0[b] + Ns[b] <= m.shape[1]:
            mu = m[b, n0[b]:n0[b] + Ns[b]].mean(0)
            k = int(np.argmax(np.abs(mu)))
            pred[b] = 1 + 2 * k + (0 if mu[k] < 0 else 1)   # mean<0 -> upper open
    return pred


def blank_after_sat(J, sat, hold):
    """zero the index while the voltage limit is active and for `hold` samples afterwards"""
    cs = np.cumsum(np.pad(sat.astype(int), ((0, 0), (1, 0))), axis=1)
    idx = np.arange(sat.shape[1])
    lo = np.maximum(idx - hold + 1, 0)
    recent = (cs[:, idx + 1] - cs[:, lo]) > 0
    Jb = J.copy(); Jb[recent] = 0.0
    return Jb
