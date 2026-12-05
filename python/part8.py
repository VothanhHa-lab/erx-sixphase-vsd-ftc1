# margin trade-off, k_gamma=1.4 check, healthy-set share, noise scaling, torque check
from common import *
R = load_res()
# --- 1 A transient runs exactly as in part5.py
nz = 1; g = R["gamma1"]; rng = np.random.default_rng(500 + nz); B = 128; K = 7
sp = rng.uniform(300, 3000, (B, K)); sp[rng.random((B, K)) < 0.08] *= -1
ov = rng.random((B, K)) < 0.08; sp[ov] = rng.uniform(3000, 3300, ov.sum())
step = rng.random((B, K)) < 0.3
ld = rng.uniform(0, 1.0, (B, K)); ld[rng.random((B, K)) < 0.15] = 0
def profile(t, Bn):
    tt = max(t - 0.01, 0); k = min(int(tt // 0.25), K - 1); tk = tt - k * 0.25
    prev = sp[:, k - 1] if k > 0 else sp[:, 0]
    a = np.where(step[:, k], 1.0, min(tk / 0.15, 1.0)); r = prev + (sp[:, k] - prev) * a
    return r, np.minimum(ld[:, k], tcap(r)) * np.sign(np.where(r == 0, 1, r))
c = dict(rpm=sp[:, 0].copy(), load=ld[:, 0].copy(), fault=np.zeros(B, int), noise=np.full(B, 1.0))
m, ex = simulate(c, seed=600 + nz, t_run=1.5, profile=profile, rec_extra=True)
J = jz(zcur(m)); J[:, :400] = np.nan
c2 = make_cases(TEST, noise=1.0); J2 = jz(zcur(simulate(c2, seed=12))); f = c2["fault"] > 0
out = []
for kg in [1.0, 1.2, 1.4]:
    for pers in [10, 20, 40]:
        n = detect(J2, kg * g, persist=pers); d = (n[f] + pers - 1 - 200) / FS * 1e3; ok = n[f] >= 0
        out.append(dict(k=kg, persist=pers, fa_runs=int((detect(J, kg * g, persist=pers) >= 0).sum()),
                        miss=int((~ok).sum()), dmean=float(d[ok].mean()), dmax=float(d[ok].max())))
R["fa_tradeoff_1A"] = out
# --- k_gamma = 1.4 at light load / low speed
res = {}
for rpm, l in [(1500, .05), (3000, .05), (300, .6), (3000, .6), (1500, .6)]:
    Te = 60 / (4 * rpm); tr = max(0.035, 0.010 + 3.5 * Te + 0.004)
    ch, zh, uh, mh = run([(rpm, l)], 1.0, 7000 + rpm, t_run=tr, classes=[0], per=16); gc, _, _ = threshold(jz(zh))
    cc, z, u, mm = run([(rpm, l)], 1.0, 8000 + rpm, t_run=tr, per=16)
    o, _ = full_eval(cc, z, u, 1.4 * gc, windows=("sync",))
    res["%d_%.2f" % (rpm, l)] = dict(miss=o["miss"], FA=o["FA"], dmean=o["dmean"], accV=o["accV_sync"], accC=o["accC_sync"])
R["k14_check"] = res
# --- healthy-set share of the centroid in the A_U example
hs = {}
for gname in ["CONV", "GA"]:
    cc = dict(rpm=np.array([3000.]), load=np.array([.6]), fault=np.array([1]), noise=np.zeros(1))
    m, ex = simulate(cc, seed=9, t_pre=0.03, t_fault=0.04, t_run=0.08, gains=gname, rec_extra=True)
    mu = ex["iph"].transpose(1, 2, 0)[0][900:1600].mean(0)
    zA = np.sqrt(1 / 3) * (mu[:3] * np.exp(1j * 5 * TH[:3])).sum(); zX = np.sqrt(1 / 3) * (mu[3:] * np.exp(1j * 5 * TH[3:])).sum()
    hs[gname] = float(abs(zX) / abs(zA + zX) * 100)
R["healthy_share"] = hs
J0sq = R["muJ1"] ** 2 - 2
R["noise_scaling"] = dict(pred5=float(np.sqrt(J0sq + 50)), pred20=float(np.sqrt(J0sq + 800)), meas5=R["muJ5"], meas20=R["muJ20"])
cc = dict(rpm=np.array([3000., 1500.]), load=np.array([0.9, 0.9]), fault=np.zeros(2, int), noise=np.zeros(2))
m, ex = simulate(cc, seed=1, t_pre=0.05, t_run=0.03, rec_extra=True)
TL = 0.9 * 319.5 + 0.005 * np.array([3000, 1500]) * np.pi / 30
R["torque_check"] = dict(err_pct=(100 * (ex["Te"].mean(1) - TL) / TL).tolist())
save_res(R); print(out, res, hs, R["noise_scaling"], R["torque_check"])
