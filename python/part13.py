# decomposition of the fault-voltage vector: exact fault term vs healthy-leg/parameter/noise remainder
from common import *
R = load_res(); t0 = time.time()
DR = dict(Vce0=1.0, rce=2.0e-3, Vf0=1.0, rd=1.5e-3)
CFG = {"ideal360": (dict(IDEAL), R["extended"]["ideal360"]["gamma"], 360),
       "ext360": (dict(), R["gamma1"], 360)}
FW = [(2750, .75), (3000, .7)]
PL = R["plaus"]; OUT = {}; ARR = {}
for name, (cfg, g, vdc) in CFG.items():
    pts = TEST + FW
    c = make_cases(pts, noise=1.0, per=8, classes=range(1, 13))
    m, full = simulate(c, seed=1800, return_full=True, **cfg)
    m2, dv = simulate(c, seed=1800, rec_fault_dv=True, **cfg)
    assert np.allclose(m, m2)
    z = zcur(m); n0 = detect(jz(z), g); tr = true_ref(c)
    o = {}
    for w in ["2.5", "sync"]:
        Ns = windows_for(c, w); e = v_vec(z, full["uz"], n0, Ns)
        F = np.full(len(n0), np.nan + 0j)
        for b in range(len(n0)):
            if n0[b] < 200: continue
            s0 = (n0[b] - 200) * 10; s1 = s0 + Ns[b] * 10
            up = (c["fault"][b] - 1) % 2 == 0
            F[b] = np.sqrt(1 / 3) * (-1 if up else 1) * dv[b, s0:s1].mean() * np.exp(1j * tr[b])
        # sign check: F must lie on its own reference direction (angle 0)
        angF = np.degrees(np.abs(np.angle(F * np.exp(-1j * tr))))
        rest = e - F; ratio = np.abs(rest) / np.maximum(np.abs(F), 1e-9)
        pred, sc, err, resid = decide(e, c, n0)
        u_ = np.exp(1j * tr); perp = np.abs((rest * np.conj(u_)).imag) / np.maximum(np.abs(F), 1e-9)
        par = (rest * np.conj(u_)).real / np.maximum(np.abs(F), 1e-9)
        guar = perp < np.sin(np.radians(15)) * (1 + np.minimum(par, 0))   # tan(angle) < tan 15 deg (sufficient)
        o[w] = dict(angF_max=float(np.nanmax(angF)), Fmag_min=float(np.nanmin(abs(F))), Fmag_med=float(np.nanmedian(abs(F))),
                    ratio_med=float(np.nanmedian(ratio)), ratio_p95=float(np.nanpercentile(ratio, 95)), ratio_max=float(np.nanmax(ratio)), perp_med=float(np.nanmedian(perp)), perp_max=float(np.nanmax(perp)), par_min=float(np.nanmin(par)),
                    guaranteed=float(100 * np.nanmean(guar)), acc=float(100 * sc.mean()), acc_in_guar=float(100 * sc[guar].mean()) if guar.any() else None,
                    resid_max=float(np.nanmax(resid)), emag_min=float(np.nanmin(abs(e))))
        ARR[name + "_" + w + "_perp"] = perp; ARR[name + "_" + w + "_par"] = par; ARR[name + "_" + w + "_ok"] = sc.astype(float)
        if w == "sync":
            o[w]["plaus_accept_raw"] = float(100 * np.mean((resid <= PL["r_thr"]) & (abs(e) >= PL["m_thr"])))
            o[w]["plaus_accept_scaled"] = float(100 * np.mean((resid <= PL["r_thr"]) & (abs(e) >= PL["m_thr"])))
    OUT[name] = o
    print(name, {w: {k: (round(v, 3) if isinstance(v, float) else v) for k, v in d.items()} for w, d in o.items()}, round(time.time() - t0, 1), flush=True)
R["vvec_decomp"] = OUT; save_res(R); np.savez("vvec_decomp.npz", **ARR)
