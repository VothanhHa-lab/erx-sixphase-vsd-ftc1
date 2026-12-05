"""Review M9 (HIL preparation): export test cases and Python reference decisions for the C implementation."""
import json, struct
from common import *
R = load_res(); g = R["gamma1"]
c = make_cases(TEST, noise=1.0, per=8)
m, u = simulate(c, seed=12, return_u=True)
z = zcur(m); n0 = detect(jz(z), g)
Nsync = windows_for(c, "sync")
cs = c_vec(z, n0, Nsync); v25 = v_vec(z, u, n0, np.full(len(n0), 50)); vs = v_vec(z, u, n0, Nsync)
pC = decide(cs, c, n0)[0]; p25 = decide(v25, c, n0)[0]; pS = decide(vs, c, n0)[0]
gate = np.abs(v25) >= 0.025 * 360
pV = np.where(gate, p25, pS)
B, N, _ = m.shape
with open("../hil/cases.bin", "wb") as f:
    f.write(struct.pack("iif", B, N, float(g)))
    np.asarray(c["rpm"], np.float32).tofile(f)
    np.asarray(m, np.float32).tofile(f)
    np.stack([u.real, u.imag], -1).astype(np.float32).tofile(f)
json.dump(dict(n0=n0.tolist(), C=pC.tolist(), V=pV.tolist(), fault=c["fault"].tolist(), gate=gate.tolist()), open("../hil/python_ref.json", "w"))
f = c["fault"] > 0
print(B, N, "py C acc", np.mean(pC[f] == c["fault"][f]), "py gated V acc", np.mean(pV[f] == c["fault"][f]))
