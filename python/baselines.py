"""Re-implementations of published diagnosis principles on the same data (principle level)."""
import numpy as np
from sim6 import P, T, TH, NAMES

FS = 20e3


def acpv_rule(m, n0, Ns):
    """Average-current Park's vector per three-phase set (principle of Guo et al. 2021):
    the set with the larger normalized ACPV modulus is faulted; the ACPV angle gives the
    phase (nearest phase axis) and polarity (along the axis: lower switch, opposite: upper)."""
    pred = np.zeros(len(n0), int)
    for b in range(len(n0)):
        a, N = n0[b], Ns[b]
        if a < 0 or a + N > m.shape[1]:
            continue
        best = None
        for s in (0, 1):
            ph = TH[3 * s:3 * s + 3]
            i = m[b, a:a + N, 3 * s:3 * s + 3]
            pv = (2 / 3) * (i * np.exp(1j * ph)).sum(1)           # Park vector of the set
            acpv = pv.mean() / max(np.abs(pv).mean(), 1e-9)          # normalized average
            if best is None or abs(acpv) > abs(best[1]):
                best = (s, acpv)
        s, acpv = best
        ph = TH[3 * s:3 * s + 3]
        cand = [(k, 1, ph[k]) for k in range(3)] + [(k, 0, ph[k] + np.pi) for k in range(3)]  # 1=lower,0=upper
        d = [abs(np.angle(np.exp(1j * (np.angle(acpv) - a_)))) for (_, _, a_) in cand]
        k, low, _ = cand[int(np.argmin(d))]
        pred[b] = 1 + 2 * (3 * s + k) + (1 if low else 0)
    return pred


def model_residual_rule(m, full, n0, Ns, psi=P["psi"], Ld=P["Ld"], Lq=P["Lq"], Rs=P["Rs"], Lz=P["Lz"]):
    """Model-based phase-voltage residual (principle of voltage-residual / predictive-model methods,
    e.g. Wang et al. 2023, Geng et al. 2024): e = R i + L di/dt + emf - u* in the d-q and z planes,
    rotated back to the phase domain and averaged over the window; the phase with the largest
    |mean residual| is faulty, a negative residual indicates an open upper switch.
    Needs psi, Ld, Lq, Rs, Lz, rotor angle and speed."""
    v = m @ T.T
    th, we, uv = full["th"], full["we"], full["uv"]
    cs, sn = np.cos(th), np.sin(th)
    idm = v[:, :, 0] * cs + v[:, :, 1] * sn
    iqm = -v[:, :, 0] * sn + v[:, :, 1] * cs
    udc = uv[:, :, 0] * cs + uv[:, :, 1] * sn
    uqc = -uv[:, :, 0] * sn + uv[:, :, 1] * cs
    dt = 1 / FS
    did = np.gradient(idm, dt, axis=1); diq = np.gradient(iqm, dt, axis=1)
    ed = Rs * idm + Ld * did - we * Lq * iqm - udc
    eq = Rs * iqm + Lq * diq + we * (Ld * idm + psi) - uqc
    ea = ed * cs - eq * sn; eb = ed * sn + eq * cs
    iz = v[:, :, 2] + 1j * v[:, :, 3]
    ez = Rs * iz + Lz * np.gradient(iz, dt, axis=1) - (uv[:, :, 2] + 1j * uv[:, :, 3])
    E = np.stack([ea, eb, ez.real, ez.imag, 0 * ea, 0 * ea], 2) @ T        # phase-domain residual
    pred = np.zeros(len(n0), int)
    for b in range(len(n0)):
        a, N = n0[b], Ns[b]
        if a < 0 or a + N > m.shape[1]:
            continue
        mu = E[b, a:a + N].mean(0)
        k = int(np.argmax(np.abs(mu)))
        pred[b] = 1 + 2 * k + (0 if mu[k] < 0 else 1)
    return pred
