# inverter model: ideal vs extended (device drops + discontinuous conduction), both at 360 V
from common import *
from baselines import model_residual_rule
R = load_res(); t0 = time.time()
DR = dict(Vce0=1.0, rce=2.0e-3, Vf0=1.0, rd=1.5e-3)
CFG = {"ideal360": dict(IDEAL), "ext360": dict()}
FWPTS = [(2750, .75), (3000, .7)]     # high load at the voltage limit
def runx(points, seed, cfg, per=8, classes=range(13), t_run=0.035, noise=1.0):
    c = make_cases(points, noise=noise, per=per, classes=classes)
    m, full = simulate(c, seed=seed, t_run=t_run, return_full=True, **cfg)
    return c, m, full
def ev(c, m, full, g, windows=("10", "2.5", "sync")):
    z = zcur(m); n0 = detect(jz(z), g); f = c["fault"] > 0; h = ~f
    o = dict(gamma=float(g), FA=int((n0[h] >= 0).sum()), Nh=int(h.sum()), miss=int((n0[f] < 0).sum()),
             early=int(((n0[f] >= 0) & (n0[f] + 9 < 200)).sum()), Nf=int(f.sum()))
    d = (n0[f] + 9 - 200) / FS * 1e3; d = d[n0[f] >= 0]
    if len(d): o.update(dmean=float(d.mean()), dmax=float(d.max()))
    for w in windows:
        Ns = windows_for(c, w)
        o["accC_" + w] = float(100 * score(c, n0, decide(c_vec(z, n0, Ns), c, n0)[0]).mean())
        o["accV_" + w] = float(100 * score(c, n0, decide(v_vec(z, full["uz"], n0, Ns), c, n0)[0]).mean())
        o["accMR_" + w] = float(100 * score(c, n0, model_residual_rule(m, full, n0, Ns)).mean())
    return o
def calib(points, seed, cfg, per=8, t_run=0.035):
    c, m, full = runx(points, seed, cfg, per=per, classes=[0], t_run=t_run)
    return threshold(jz(zcur(m)))[0]
EXT = {}
for name, cfg in CFG.items():
    E = {}
    tr = list(TRAIN)
    g = calib(tr, 1100, cfg); E["gamma"] = float(g)
    for sname, pts, sd in [("test", TEST, 1200), ("offgrid", OFFGRID, 1300)] + [("highload", FWPTS, 1400)]:
        c, m, full = runx(pts, sd, cfg); E[sname] = ev(c, m, full, g)
        print(name, sname, {k: round(v, 2) if isinstance(v, float) else v for k, v in E[sname].items()}, round(time.time() - t0, 1), flush=True)
    for rpm, l in [(3000, .05), (1500, .05), (300, .6)]:
        Te = 60 / (4 * rpm); trn = max(0.035, 0.010 + 3.5 * Te + 0.004)
        gc = calib([(rpm, l)], 1500 + rpm, cfg, per=16, t_run=trn)
        c, m, full = runx([(rpm, l)], 1600 + rpm, cfg, per=16, t_run=trn)
        E["%d_%.2f" % (rpm, l)] = ev(c, m, full, gc)
        print(name, rpm, l, {k: round(v, 2) if isinstance(v, float) else v for k, v in E["%d_%.2f" % (rpm, l)].items()}, round(time.time() - t0, 1), flush=True)
    EXT[name] = E
# sign check of Proposition 3 (extended): faulted-leg voltage deviation from normal operation
SC = {}
for name, cfg in CFG.items():
    pts = TEST + FWPTS
    c = make_cases(pts, noise=0.0, per=2, classes=range(1, 13))
    m, dv = simulate(c, seed=1700, rec_fault_dv=True, **cfg)
    up = ((c["fault"] - 1) % 2 == 0)[:, None]
    viol = np.where(up, dv > 1e-9, dv < -1e-9)
    SC[name] = dict(cases=int(len(c["fault"])), steps=int(dv.size), active=int((np.abs(dv) > 1e-9).sum()), violations=int(viol.sum()))
    print("sign", name, SC[name], flush=True)
EXT["sign_check"] = SC
EXT["drops"] = DR; EXT["fw_points"] = FWPTS
R["extended"] = EXT; save_res(R); print("t", time.time() - t0)
