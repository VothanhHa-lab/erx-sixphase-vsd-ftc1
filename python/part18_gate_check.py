# m4/M5 check: magnitude gate of the 2.5 ms fault-voltage-vector decision at 360 V (JMAG, extended inverter, PI-GA)
from common import *
R = load_res(); g1 = R["gamma1"]; VDC = 360.0; MF = 0.025
OUT = {}

def analyse(c, z, u, n0, Nsync, tag):
    f = (c["fault"] > 0) & (n0 >= 0)
    N25 = np.full(len(n0), 50)
    V25 = v_vec(z, u, n0, N25); Vs = v_vec(z, u, n0, Nsync)
    p25, sc25, _, r25 = decide(V25, c, n0)
    ps, scs, _, rs = decide(Vs, c, n0)
    mag = np.abs(V25)
    gate = mag / VDC >= MF
    scg = np.where(gate, sc25, scs)
    fault = c["fault"]
    wrongph = f & (p25 > 0) & ((p25 - 1) // 2 != (fault - 1) // 2)
    wrongpol = f & (p25 > 0) & ((p25 - 1) // 2 == (fault - 1) // 2) & (p25 != fault)
    ok = f & sc25.astype(bool)
    o = dict(n=int(f.sum()), wrong_phase=int(wrongph.sum()), wrong_polarity=int(wrongpol.sum()),
             err25=int((f & ~sc25.astype(bool)).sum()),
             max_mag_wrongphase=float(mag[wrongph].max()) if wrongph.any() else None,
             max_mag_anyerr=float(mag[f & ~sc25.astype(bool)].max()) if (f & ~sc25.astype(bool)).any() else None,
             med_mag_correct=float(np.median(mag[ok])), min_mag_correct=float(mag[ok].min()), max_mag_correct=float(mag[ok].max()),
             resid_wrongphase=[float(np.nanmin(r25[wrongph])), float(np.nanmax(r25[wrongph]))] if wrongph.any() else None,
             resid_correct_max=float(np.nanmax(r25[ok])),
             extended=int((f & ~gate).sum()), acc25=float(100 * sc25[f].mean()), acc_gated=float(100 * scg[f].mean()),
             err_after_gate=int((f & ~scg.astype(bool)).sum()),
             errs_after_gate_wrongphase=int((f & gate & wrongph).sum()))
    OUT[tag] = o; print(tag, o, flush=True)

t0 = time.time()
c, z, u, m = run(TRAIN, 1.0, 11); n0 = detect(jz(z), g1)
analyse(c, z, u, n0, windows_for(c, "sync"), "train"); print(time.time() - t0, flush=True)
c, z, u, m = run(TEST, 1.0, 12); n0 = detect(jz(z), g1)
analyse(c, z, u, n0, windows_for(c, "sync"), "test_1A")
for nz, s in [(5, 21), (20, 22)]:
    c, z, u, m = run(TEST, nz, s + 100); n0 = detect(jz(z), R["gamma%d" % nz])
    analyse(c, z, u, n0, windows_for(c, "sync"), "test_%dA" % nz)
print(time.time() - t0, flush=True)
for rpm in [300, 500, 750, 1000, 1500, 2000, 2500, 3000]:
    Te_ms = 60 / (4 * rpm) * 1e3
    trun = max(0.035, 0.010 + (Te_ms * 1.5 + 2 * Te_ms + 4) / 1e3)
    ch, zh, uh, mh = run([(rpm, .6)], 1.0, 1000 + rpm, t_run=trun, classes=[0], per=16); g, _, _ = threshold(jz(zh))
    c, z, u, m = run([(rpm, .6)], 1.0, 2000 + rpm, t_run=trun, per=16); n0 = detect(jz(z), g)
    analyse(c, z, u, n0, windows_for(c, "sync"), "sweep_%d" % rpm)
    print(time.time() - t0, flush=True)
json.dump(OUT, open("../review/m4_gate_results.json", "w"), indent=1)
