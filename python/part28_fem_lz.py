"""Item 6 (review M1 follow-up): main tables with the finite-element z-plane inductance.
Plant and locator L_z = 0.075 mH (mean of the FE estimates L_zq ~0.047, L_zd ~0.10 mH); PI-GA z gains and the resonant
gain k_r scaled by 0.075/0.30. Threshold and fast-decision gate recalibrated on the training points.
Same seeds as the main campaign. Output: results_fem_lz.json"""
import json
from common import *
import sim6
from sim_ftc import simulate_ftc
from ftc_metrics import metrics

LZ = 0.075e-3; SC = LZ / sim6.P["Lz"]
sim6.P["Lz"] = LZ
G0 = sim6.GAINS["GA"]; sim6.GAINS["GA_FEM"] = dict(G0, kpz=G0["kpz"] * SC, kiz=G0["kiz"] * SC)
GN = "GA_FEM"; KR = 1500.0 * SC
t0 = time.time(); OUT = dict(Lz=LZ, scale=SC, kr=KR)


def ev(c, z, u, g):
    J = jz(z); n0 = detect(J, g); f = c["fault"] > 0; h = ~f
    o = dict(gamma=float(g), FA=int((n0[h] >= 0).sum()), Nh=int(h.sum()), miss=int((n0[f] < 0).sum()),
             early=int(((n0[f] >= 0) & (n0[f] + 9 < 200)).sum()), Nf=int(f.sum()))
    d = (n0[f] + 9 - 200) / FS * 1e3; d = d[n0[f] >= 0]
    o.update(dmean=float(d.mean()), dp95=float(np.percentile(d, 95)), dmax=float(d.max()))
    for w in ("10", "2.5", "sync"):
        Ns = windows_for(c, w)
        o["accC_" + w] = float(100 * decide(c_vec(z, n0, Ns), c, n0)[1].mean())
        o["accV_" + w] = float(100 * decide(v_vec(z, u, n0, Ns, Lz=LZ), c, n0)[1].mean())
    return o, n0


def pr(k, o):
    print(k, round(time.time() - t0), {a: (round(b, 2) if isinstance(b, float) else b) for a, b in o.items()}, flush=True)


# thresholds and test sets
gam = {}
for nz, s_tr, s_te in [(1.0, 11, 12), (5.0, 21, 121), (20.0, 22, 122)]:
    ch, zh, uh, mh = run(TRAIN, nz, s_tr, classes=[0], gains=GN)
    g, mu, sd = threshold(jz(zh)); gam[nz] = g
    c, z, u, m = run(TEST, nz, s_te, gains=GN)
    o, _ = ev(c, z, u, g); o.update(muJ=float(mu), sdJ=float(sd)); OUT["test_%gA" % nz] = o; pr("test_%gA" % nz, o)
c, z, u, m = run(OFFGRID, 1.0, 13, gains=GN); o, _ = ev(c, z, u, gam[1.0]); OUT["offgrid_1A"] = o; pr("offgrid", o)
# speed sweep and light load (own threshold per condition, as in the main campaign)
for rpm, ld in [(300, .6), (750, .6), (1500, .6), (3000, .6), (1500, .05), (3000, .05)]:
    Te_ms = 60 / (4 * rpm) * 1e3; trun = max(0.035, 0.010 + (Te_ms * 1.5 + 2 * Te_ms + 4) / 1e3)
    ch, zh, uh, mh = run([(rpm, ld)], 1.0, 5000 + rpm + int(ld * 100), t_run=trun, classes=[0], per=16, gains=GN)
    g, _, _ = threshold(jz(zh))
    c, z, u, m = run([(rpm, ld)], 1.0, 6000 + rpm + int(ld * 100), t_run=trun, per=16, gains=GN)
    o, _ = ev(c, z, u, g); OUT["%d_%.2f" % (rpm, ld)] = o; pr("%d_%.2f" % (rpm, ld), o)
json.dump(OUT, open("results_fem_lz.json", "w"), indent=1)

# fast-decision gate recalibrated on the training points (5 x largest wrong 2.5 ms magnitude)
ct = make_cases(TRAIN, noise=1.0)
mt, ut = simulate(ct, seed=11, return_u=True, gains=GN)
zt = zcur(mt); n0 = detect(jz(zt), gam[1.0]); f = ct["fault"] > 0
v = v_vec(zt, ut, n0, np.full(len(n0), 50), Lz=LZ); okt = score(ct, n0, decide(v, ct, n0)[0]).astype(bool)
wr = f & ~okt & np.isfinite(v); mx = float(np.abs(v[wr]).max()) if wr.any() else 0.0
MF = max(5 * mx / 360.0, 0.025)
OUT["gate"] = dict(train_wrong=int(wr.sum()), max_wrong_V=mx, m_fast=MF); print("gate", OUT["gate"], flush=True)


# transient false alarms (1 A, independent seeds)
def transients(nz, g, seed_prof, seed_sim, B=128, Tsim=1.5):
    rng = np.random.default_rng(seed_prof); K = 7
    sp = rng.uniform(300, 3000, (B, K)); sp[rng.random((B, K)) < 0.08] *= -1
    ov = rng.random((B, K)) < 0.08; sp[ov] = rng.uniform(3000, 3300, ov.sum())
    step = rng.random((B, K)) < 0.3
    ld = rng.uniform(0, 1.0, (B, K)); ld[rng.random((B, K)) < 0.15] = 0

    def profile(t, Bn):
        tt = max(t - 0.01, 0); k = min(int(tt // 0.25), K - 1); tk = tt - k * 0.25
        prev = sp[:, k - 1] if k > 0 else sp[:, 0]
        a = np.where(step[:, k], 1.0, min(tk / 0.15, 1.0)); r = prev + (sp[:, k] - prev) * a
        return r, np.minimum(ld[:, k], tcap(r)) * np.sign(np.where(r == 0, 1, r))
    c = dict(rpm=sp[:, 0].copy(), load=ld[:, 0].copy(), fault=np.zeros(B, int), noise=np.full(B, float(nz)))
    m = simulate(c, seed=seed_sim, t_run=Tsim, profile=profile, gains=GN)
    if isinstance(m, tuple): m = m[0]
    J = jz(zcur(m)); J[:, :400] = np.nan; n0 = detect(J, g)
    return dict(runs=B, alarms=int((n0 >= 0).sum()), max_ratio=float(np.nanmax(J, 1).max() / g))


OUT["fa_1A"] = transients(1.0, gam[1.0], 901, 951); print("FA", OUT["fa_1A"], flush=True)
json.dump(OUT, open("results_fem_lz.json", "w"), indent=1)

# FTC scenarios A and B
R = load_res(); PL = dict(r_thr=R["plaus"]["r_thr"], mnorm=R["plaus"]["m_thr"] / 360.0)


def summ(o, c):
    m = metrics(o); legok = o["post_k"] == (c["fault"] - 1) // 2
    d = {k: dict(mean=float(np.nanmean(v)), max=float(np.nanmax(v)) if np.isfinite(v).any() else None) for k, v in m.items()}
    i = o["iph"]; sf = o["s_fault"]; toc = ((np.abs(i[:, sf:]).max(2) > 1.05 * 320).sum(1) / FS * 1e3)
    d["t_oc"] = dict(mean=float(toc.mean()), max=float(toc.max())); d["leg_ok"] = int(legok.sum()); d["N"] = len(legok)
    return d


A = [(1500, .4), (2500, .4), (3000, .35)]; Bp = [(1500, .8), (2500, .75), (3000, .7)]
for nm, pts, kw in [("A", A, dict(seed=3000)), ("B", Bp, dict(seed=3100, speed_free=False))]:
    c = make_cases(pts, noise=1.0, per=2, classes=range(1, 13)); OUT["ftc_" + nm] = {}
    for meth in ["none", "ideal", "C", "V"]:
        o = simulate_ftc(c, method=meth, mode="ML", gamma=gam[1.0], gains=GN, kr=KR, Lz_n=LZ, m_fast=MF, **kw)
        OUT["ftc_" + nm][meth] = summ(o, c)
        print("ftc", nm, meth, {k: (round(v["mean"], 2) if isinstance(v, dict) else v) for k, v in OUT["ftc_" + nm][meth].items()}, round(time.time() - t0), flush=True)
        json.dump(OUT, open("results_fem_lz.json", "w"), indent=1)
print("done", round(time.time() - t0))
