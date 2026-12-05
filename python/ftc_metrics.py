import numpy as np
from sim_ftc import FS
def metrics(o, pre_ms=20, tr_ms=20, ss_ms=40):
    sf = o["s_fault"]; Te = o["Te"]; TL = o["TL"][:, None]; wm = o["wm"]; i = o["iph"]; Rs = o["Rs"][:, None]
    k = int(FS * 1e-3); ker = np.ones(k) / k
    Tav = np.array([np.convolve(x, ker, "same") for x in Te])
    tr = slice(sf, sf + int(tr_ms * 20)); ss = slice(Te.shape[1] - int(ss_ms * 20), Te.shape[1]); pr = slice(sf - int(pre_ms * 20), sf)
    loss = lambda s: (Rs * (i[:, s] ** 2).sum(2)).mean(1)
    m = dict(
        dip=100 * np.max(TL - Tav[:, sf:Te.shape[1] - k], 1) / TL[:, 0],
        terr=100 * np.sqrt(((Te[:, tr] - TL) ** 2).mean(1)) / TL[:, 0],
        sdip=(o["wref"] - wm[:, sf:].min(1)) * 60 / (2 * np.pi),
        ripple=100 * Te[:, ss].std(1) / TL[:, 0],
        tmean=100 * Te[:, ss].mean(1) / TL[:, 0],
        ipk=np.abs(i[:, sf:]).max((1, 2)) / 320.0,
        loss=loss(ss) / loss(pr),
        tdec=np.where(o["dec_n"] >= 0, (o["dec_n"] - sf) / FS * 1e3, np.nan))
    return m
