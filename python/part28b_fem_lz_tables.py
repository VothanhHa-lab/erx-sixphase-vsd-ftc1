"""Review M1 (v52): main-text accuracy table with the finite-element z-plane inductance.
Same configuration as part28_fem_lz.py (plant and locator Lz = 0.075 mH, PI-GA z gains scaled by 0.25,
thresholds recalibrated on healthy training cases with the same seeds 11/21/22, test seeds 12/121/122, off-grid 1 A seed 13).
Adds the 5 ms window, off-grid at 20 A (seed 123, threshold of 20 A) and the gated V decision
(2.5 ms if |V|/360 >= m_fast = 0.03 from part28, otherwise one period). Output: results_fem_lz_tables.json"""
import json
from common import *
import sim6
LZ = 0.075e-3; SC = LZ / sim6.P["Lz"]; sim6.P["Lz"] = LZ
G0 = sim6.GAINS["GA"]; sim6.GAINS["GA_FEM"] = dict(G0, kpz=G0["kpz"] * SC, kiz=G0["kiz"] * SC); GN = "GA_FEM"
MF = json.load(open("results_fem_lz.json"))["gate"]["m_fast"]
t0 = time.time(); OUT = dict(Lz=LZ, m_fast=MF)
gam = {}
for nz, s in [(1.0, 11), (5.0, 21), (20.0, 22)]:
    ch, zh, uh, mh = run(TRAIN, nz, s, classes=[0], gains=GN); gam[nz] = threshold(jz(zh))[0]
OUT["gamma"] = gam
for key, pts, nz, s in [("test_1A", TEST, 1.0, 12), ("test_5A", TEST, 5.0, 121), ("test_20A", TEST, 20.0, 122),
                        ("offgrid_1A", OFFGRID, 1.0, 13), ("offgrid_20A", OFFGRID, 20.0, 123)]:
    c, z, u, m = run(pts, nz, s, gains=GN); n0 = detect(jz(z), gam[nz]); f = c["fault"] > 0; h = ~f
    o = dict(FA=int((n0[h] >= 0).sum()), miss=int((n0[f] < 0).sum()), N=len(n0))
    for w in ("10", "5", "2.5", "sync"):
        Ns = windows_for(c, w)
        o["C_" + w] = float(100 * decide(c_vec(z, n0, Ns), c, n0)[1].mean())
        o["V_" + w] = float(100 * decide(v_vec(z, u, n0, Ns, Lz=LZ), c, n0)[1].mean())
    v25 = v_vec(z, u, n0, windows_for(c, "2.5"), Lz=LZ); vs = v_vec(z, u, n0, windows_for(c, "sync"), Lz=LZ)
    defer = ~(np.abs(v25) / 360.0 >= MF)
    vg = np.where(defer, vs, v25)
    o["V_gated"] = float(100 * decide(vg, c, n0)[1].mean()); o["deferred_faults"] = int((defer & f & (n0 >= 0)).sum())
    ready = np.where(defer, windows_for(c, "sync"), 50) / FS * 1e3 + (n0 + 9 - 200) / FS * 1e3  # fault -> end of window (ms)
    o["V_gated_ready_ms"] = float(np.mean(ready[f & (n0 >= 0)]))
    OUT[key] = o; print(key, round(time.time() - t0), {a: round(b, 2) if isinstance(b, float) else b for a, b in o.items()}, flush=True)
json.dump(OUT, open("results_fem_lz_tables.json", "w"), indent=1, default=float)
print("done", round(time.time() - t0))
