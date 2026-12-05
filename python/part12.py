# Proposition 2 (sharpened): sharp worst-case bound, harmonic bound, random-start RMS bias and accuracy prediction
from common import *
R = load_res(); t0 = time.time()
def frac(k): return k - np.floor(k)
def B_old(k): r = frac(k); return np.sqrt(np.minimum(r, 1 - r)) / k
def B_sharp(k): r = frac(k); return np.sqrt(r * (1 - r)) / k
rows = []; PRED = {}
for rpm in [300, 500, 750, 1000, 1500, 2000, 2500, 3000]:
    Ns = ns_period(rpm); Te_ms = 60 / (4 * rpm) * 1e3; trun = max(0.035, 0.010 + (Te_ms * 1.5 + 2 * Te_ms + 4) / 1e3)
    g = R["sweep"][str(rpm)]["gamma"]
    c, z, u, m = run([(rpm, .6)], 1.0, 2000 + rpm, t_run=trun, per=16); n0 = detect(jz(z), g); f = c["fault"] > 0
    tr = true_ref(c); P_ = {}
    for w in ["10", "5", "2.5"]:
        N = int(float(w) * 20); kap = N / Ns
        sc = decide(c_vec(z, n0, np.full(len(n0), N)), c, n0)[1]
        pc = []; rms_th = []; rms_emp = []
        for b in np.where(f)[0]:
            a = n0[b] + Ns
            if a + Ns > z.shape[1]: continue
            seg = z[b, a:a + Ns]; cs = seg.mean(); ac = seg - cs; sac = np.sqrt((abs(ac) ** 2).mean())
            A = np.fft.fft(ac) / Ns; h = np.fft.fftfreq(Ns, 1 / Ns)            # A_h, h in Z (aliased to |h|<Ns/2)
            nz = h != 0
            sh = np.abs(np.sin(np.pi * h[nz] * kap)) / (np.pi * np.abs(h[nz]) * kap)
            Bh = (np.abs(A[nz]) * sh).sum() / sac                           # harmonic worst case (normalized)
            rms = np.sqrt(((np.abs(A[nz]) * sh) ** 2).sum())                  # random-start RMS bias
            ds = np.degrees(abs(np.angle(np.exp(1j * (np.angle(cs) - tr[b])))))
            marg = abs(cs) * np.sin(np.radians(max(15 - ds, 0)))
            # exact periodic-steady-state window means for every start sample
            ext = np.tile(seg, int(np.ceil((Ns + N) / Ns)) + 1)
            cum = np.concatenate([[0], np.cumsum(ext)])
            means = (cum[N:N + Ns] - cum[0:Ns]) / N
            okst = np.abs(np.angle(means * np.exp(-1j * tr[b]))) < np.radians(15)
            # the rule picks nearest of 12 refs, spacing 30 deg -> correct iff within 15 deg of own ref
            pc.append(okst.mean()); rms_th.append(rms); rms_emp.append(np.sqrt((abs(means - cs) ** 2).mean()))
            rows.append((rpm, kap, sac * B_old(kap) / max(marg, 1e-9), sac * B_sharp(kap) / max(marg, 1e-9),
                         sac * Bh / max(marg, 1e-9), rms ** 2 / max(marg, 1e-9) ** 2, okst.mean(), int(sc[b])))
        P_[w] = dict(kappa=kap, pred=100 * float(np.mean(pc)), sim=100 * float(sc[f].mean()),
                     rms_rel_err=float(np.max(np.abs(np.array(rms_th) - np.array(rms_emp)) / np.array(rms_emp))))
    PRED[str(rpm)] = P_
    print(rpm, {w: (round(v["kappa"], 2), round(v["pred"], 1), round(v["sim"], 1), round(v["rms_rel_err"], 3)) for w, v in P_.items()}, round(time.time() - t0, 1), flush=True)
a = np.array(rows)
G = {}
for i, nm in [(2, "old"), (3, "sharp"), (4, "harm")]:
    gm = a[:, i] < 1
    G[nm] = dict(n=int(gm.sum()), ok=int(a[gm, 7].sum()), ok_periodic=float(a[gm, 6].min()) if gm.any() else None)
cheb = np.minimum(a[:, 5], 1); G["cheb_bound_mean"] = float(cheb.mean()); G["err_periodic_mean"] = float(1 - a[:, 6].mean())
G["cheb_valid"] = bool((1 - a[:, 6] <= cheb + 1e-9).all()); G["N"] = int(len(a))
# Fourier identity check: sum_{h!=0} sin^2(pi h r)/(pi h)^2 = r(1-r)
hh = np.arange(1, 200001); G["identity_check"] = [float(abs(2 * (np.sin(np.pi * hh * r) ** 2 / (np.pi * hh) ** 2).sum() - r * (1 - r))) for r in [0.1, 0.25, 0.5, 0.8]]
print(G)
R["prop2_sharp"] = dict(guarantee=G, prediction=PRED); save_res(R); np.save("bound_cases2.npy", a); print("t", time.time() - t0)
