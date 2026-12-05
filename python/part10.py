# same-data comparison with re-implemented published principles
from common import *
from baselines import acpv_rule, model_residual_rule
import timeit
R = load_res(); g1 = R["gamma1"]; t0 = time.time()
def evalset(c, m, full, g, windows=("10", "5", "2.5", "sync")):
    z = zcur(m); n0 = detect(jz(z), g); o = {}
    for w in windows:
        Ns = windows_for(c, w)
        preds = dict(C=decide(c_vec(z, n0, Ns), c, n0)[0], V=decide(v_vec(z, full["uz"], n0, Ns), c, n0)[0],
                     PM=phase_mean_rule(m, n0, Ns), ACPV=acpv_rule(m, n0, Ns), MR=model_residual_rule(m, full, n0, Ns))
        for k, p in preds.items():
            o["%s_%s" % (k, w)] = float(100 * score(c, n0, p).mean())
    return o
def sim(points, seed, per=8, t_run=0.035, cases_extra=None, **kw):
    c = make_cases(points, noise=1.0, per=per)
    if cases_extra:
        for k, v in cases_extra.items(): c[k] = np.full(len(c["rpm"]), v)
    m, full = simulate(c, seed=seed, t_run=t_run, return_full=True, **kw)
    return c, m, full
CMP = {}
c, m, full = sim(TEST, 12); CMP["test"] = evalset(c, m, full, g1)
c, m, full = sim(OFFGRID, 13); CMP["offgrid"] = evalset(c, m, full, g1)
c, m, full = sim(TEST, 12 + 100, ); c["noise"][:] = 20
c, m, full = (lambda cc: (cc, *simulate(cc, seed=122, return_full=True)))(make_cases(TEST, noise=20.0)); CMP["test_20A"] = evalset(c, m, full, R["gamma20"])
# FEM-calibrated plant with fitted-model diagnosis parameters (model mismatch for model-based methods)
gfem = R["robust"]["fem_plant_only"]["test"]["gamma_cal"]
c, m, full = sim(TEST, 112, cases_extra=dict(psi_p=0.1169, Ld_p=0.45e-3, Lq_p=0.65e-3)); CMP["fem_plant_only"] = evalset(c, m, full, gfem)
gh = R["robust"]["harmonic"]["test"]["gamma_cal"]
c, m, full = sim(TEST, 122, harm={5: .117, 7: .118, 11: .133, 13: .094}); CMP["harmonic"] = evalset(c, m, full, gh)
# light load and low speed (thresholds from the light-load / sweep runs)
for rpm, l in [(3000, .05), (1500, .05), (300, .6), (750, .6)]:
    Te = 60 / (4 * rpm); tr = max(0.035, 0.010 + 3.5 * Te + 0.004)
    key = "%d_%.2f" % (rpm, l)
    if l < 0.5: g = R["lightload"]["%d_%.2f_GA" % (rpm, l)]["gamma"]
    else: g = R["sweep"][str(rpm)]["gamma"]
    c, m, full = sim([(rpm, l)], 9000 + rpm, per=16, t_run=tr); CMP[key] = evalset(c, m, full, g)
    print(key, {k: round(v, 1) for k, v in CMP[key].items()}, round(time.time() - t0, 1), flush=True)
# double faults: share of alarms where each method names one of the two failed switches
sw = list(range(1, 13)); pairs = [(a, b) for i, a in enumerate(sw) for b in sw[i + 1:] if (a - 1) // 2 != (b - 1) // 2]
rpm = []; ld = []; f1 = []; f2 = []
for (a, b) in pairs:
    for (s, l) in TEST:
        for _ in range(8): rpm.append(s); ld.append(l); f1.append(a); f2.append(b)
cd = dict(rpm=np.array(rpm, float), load=np.array(ld), fault=np.array(f1), noise=np.ones(len(rpm))); f2 = np.array(f2)
m, full = simulate(cd, seed=301, fault2=f2, return_full=True); z = zcur(m); n0 = detect(jz(z), g1); Ns = windows_for(cd, "sync")
hit = {}
for k, p in dict(C=decide(c_vec(z, n0, Ns), cd, n0)[0], V=decide(v_vec(z, full["uz"], n0, Ns), cd, n0)[0],
                 PM=phase_mean_rule(m, n0, Ns), ACPV=acpv_rule(m, n0, Ns), MR=model_residual_rule(m, full, n0, Ns)).items():
    hit[k] = float(100 * np.mean((p == cd["fault"]) | (p == f2)))
CMP["double_hit"] = hit
# computation time per window (10 ms), same batch protocol
c, m, full = sim(TEST, 12); z = zcur(m); n0 = detect(jz(z), g1); Ns = windows_for(c, "10")
TMc = {}
for k, fn in dict(C=lambda: c_vec(z, n0, Ns), V=lambda: v_vec(z, full["uz"], n0, Ns), PM=lambda: phase_mean_rule(m, n0, Ns),
                  ACPV=lambda: acpv_rule(m, n0, Ns), MR=lambda: model_residual_rule(m, full, n0, Ns)).items():
    TMc[k] = float(np.median([timeit.timeit(fn, number=3) / 3 for _ in range(5)]) / len(n0) * 1e3)
CMP["time_ms_loop"] = TMc
R["comparison"] = CMP; save_res(R)
for k, v in CMP.items(): print(k, {a: round(b, 4 if k.startswith("time") else 1) for a, b in v.items()})
