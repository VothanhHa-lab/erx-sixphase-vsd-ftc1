import numpy as np
from sim6 import T, NAMES, ANALYTIC, simulate

FS = 20e3
SPEEDS = [1000, 1500, 2000, 2500, 3000]
LOADS = [0.3, 0.6, 0.9]
TEST = [(1500, .6), (2500, .3), (2500, .9), (3000, .6)]
VAL = [(1000, .3), (2000, .6)]
TRAIN = [(s, l) for s in SPEEDS for l in LOADS if (s, l) not in TEST + VAL]
TRAIN = [p for p in TRAIN if p != (3000, .9)]     # above the 360 V voltage limit
OFFGRID = [(1750, .75), (2750, .75)]


def make_cases(points, noise=1.0, per=8, classes=range(13)):
    rpm, load, fault = [], [], []
    for (s, l) in points:
        for c in classes:
            for _ in range(per):
                rpm.append(s); load.append(l); fault.append(c)
    n = len(rpm)
    return dict(rpm=np.array(rpm, float), load=np.array(load, float), fault=np.array(fault),
                noise=np.full(n, float(noise)))


def zcur(meas):
    v = meas @ T.T
    return v[:, :, 2] + 1j * v[:, :, 3]


def jz(z, Nw=20):
    e = np.abs(z) ** 2
    c = np.cumsum(np.pad(e, ((0, 0), (1, 0))), axis=1)
    J = np.full(e.shape, np.nan)
    J[:, Nw - 1:] = np.sqrt((c[:, Nw:] - c[:, :-Nw]) / Nw)
    return J


KGAMMA = 1.0   # margin factor on mu+6 sigma (1.4 examined in part8)


def threshold(J, k=KGAMMA):
    x = J[:, 20:].ravel()          # skip RMS start-up
    x = x[~np.isnan(x)]
    return k * (x.mean() + 6 * x.std()), x.mean(), x.std()


def detect(J, gamma, persist=10):
    """returns index of first sample of the persistent crossing (or -1)"""
    above = np.nan_to_num(J, nan=0) > gamma
    B, N = above.shape
    n0 = np.full(B, -1)
    run = np.zeros(B, int)
    for n in range(N):
        run = np.where(above[:, n], run + 1, 0)
        hit = (run >= persist) & (n0 < 0)
        n0[hit] = n - persist + 1
    return n0


def centroid(z, n0, N):
    B = len(n0)
    c = np.full(B, np.nan + 0j)
    for b in range(B):
        if n0[b] >= 0 and n0[b] + N <= z.shape[1]:
            c[b] = z[b, n0[b]:n0[b] + N].mean()
    return c


def classify(c, refs):
    names = NAMES[1:]
    ph = np.array([refs[k] for k in names])
    d = np.angle(np.exp(1j * (np.angle(c)[:, None] - ph[None, :])))
    k = np.argmin(np.abs(d), 1)
    return k + 1, np.abs(d[np.arange(len(c)), k])


def score(cases, n0, pred, t_fault_idx=200, persist=10):
    """end-to-end correctness"""
    fault = cases["fault"]
    alarm = n0 >= 0
    ok = np.zeros(len(fault), bool)
    h = fault == 0
    ok[h] = ~alarm[h]
    f = ~h
    ok[f] = alarm[f] & (n0[f] + persist - 1 >= t_fault_idx) & (pred[f] == fault[f])
    return ok
