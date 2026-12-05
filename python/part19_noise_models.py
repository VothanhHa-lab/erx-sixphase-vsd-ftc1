"""Reviewer item m7: ADC quantization and PWM-correlated measurement errors (360 V JMAG model, extended inverter, PI-GA).
Measurement models act on the sampled phase currents through sim6.simulate(meas_fn=...); the default path is unchanged.
For every condition the threshold is recalibrated on healthy training-point cases (as in part3), with the same seeds
for all conditions so that the comparison is paired."""
from common import *
from diag import TRAIN, TEST, make_cases, jz, zcur, threshold

FSW = 10e3


def adc(bits, fs=1000.0):
    q = 2 * fs / 2 ** bits
    def f(meas, iph, duty, rng):
        return np.clip(np.round(meas / q) * q, -fs, fs - q)
    return f, q


def edge(A, win=0.05, jitter=0.0):
    """switching-edge ringing: if an edge of leg k lies within `win` (fraction of the PWM period, 5 us) of the
    centre-aligned sampling instant, i.e. min(d_k, 1-d_k) < win, the sample of phase k carries +A*sign(i_k)
    (amplitude uniform in [0.5A, A] when jitter > 0); jitter widens the window by |tau|*fsw, tau ~ N(0, jitter)."""
    def f(meas, iph, duty, rng):
        m = np.minimum(duty, 1 - duty)
        w = win + (np.abs(rng.normal(0, jitter, m.shape)) * FSW if jitter > 0 else 0.0)
        amp = A * (rng.uniform(0.5, 1.0, m.shape) if jitter > 0 else 1.0)
        return meas + np.where(m < w, amp * np.sign(iph), 0.0)
    return f


def dutycpl(A):
    """pickup proportional to the pole-voltage command: +A*(2 d_k - 1) on phase k (deterministic, at the fundamental)."""
    def f(meas, iph, duty, rng):
        return meas + A * (2 * duty - 1)
    return f


def dutycpl_set(A, ph=slice(3, 6)):
    """pickup A*(2 d_k - 1) on the sensors of set XYZ only (different sensor routing of the two sets)."""
    def f(meas, iph, duty, rng):
        out = meas.copy(); out[:, ph] += A * (2 * duty[:, ph] - 1); return out
    return f


def run_cond(name, fn, noise, seed=1900):
    t = time.time()
    ch = make_cases(TRAIN, noise=noise, classes=[0])
    mh, _ = simulate(ch, seed=seed, return_u=True, meas_fn=fn)
    g, mu, sd = threshold(jz(zcur(mh)))
    c = make_cases(TEST, noise=noise, classes=range(13))
    m, u = simulate(c, seed=seed + 1, return_u=True, meas_fn=fn)
    o, _ = full_eval(c, zcur(m), u, g, windows=("2.5", "sync"))
    o.update(muJ=float(mu), sdJ=float(sd))
    print(name, round(time.time() - t, 1), {k: (round(v, 2) if isinstance(v, float) else v) for k, v in o.items()
                                             if k in ("gamma", "muJ", "FA", "Nh", "miss", "early", "dmean", "accC_2.5", "accV_2.5", "accC_sync", "accV_sync")}, flush=True)
    return o


if __name__ == "__main__":
    f12, q12 = adc(12); f10, q10 = adc(10)
    print("LSB 12 bit %.3f A, 10 bit %.3f A" % (q12, q10))
    C = {}
    C["gauss_1A"] = run_cond("gauss 1A", None, 1.0)
    C["adc12"] = run_cond("adc12", f12, 0.0)
    C["adc12_gauss"] = run_cond("adc12+1A", f12, 1.0)
    C["adc10"] = run_cond("adc10", f10, 0.0)
    C["adc10_gauss"] = run_cond("adc10+1A", f10, 1.0)
    C["edge2_gauss"] = run_cond("edge 2A +1A", edge(2.0), 1.0)
    C["edge3_gauss"] = run_cond("edge 3A +1A", edge(3.0), 1.0)
    C["edge3_jitter_gauss"] = run_cond("edge 3A jitter +1A", edge(3.0, jitter=2e-6), 1.0)
    C["duty2_gauss"] = run_cond("duty-coupled 2A +1A", dutycpl(2.0), 1.0)
    C["adc12_edge3_gauss"] = run_cond("adc12+edge3+1A", lambda m, i, d, r: f12(edge(3.0)(m, i, d, r), i, d, r), 1.0)
    C["edge3_w15_gauss"] = run_cond("edge 3A win15 +1A", edge(3.0, win=0.15), 1.0)
    C["edge5_w15_jitter_gauss"] = run_cond("edge 5A win15 jitter +1A", edge(5.0, win=0.15, jitter=2e-6), 1.0)
    C["duty2_xyz_gauss"] = run_cond("duty-coupled 2A XYZ only +1A", dutycpl_set(2.0), 1.0)
    C["duty5_xyz_gauss"] = run_cond("duty-coupled 5A XYZ only +1A", dutycpl_set(5.0), 1.0)
    json.dump(dict(C, lsb12=q12, lsb10=q10), open("results_m7_noise.json", "w"), indent=1)
