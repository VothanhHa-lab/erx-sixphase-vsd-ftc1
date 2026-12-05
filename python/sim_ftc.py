"""Closed loop with on-line diagnosis and diagnosis-triggered fault-tolerant operation.

Same plant, inverter (extended model) and pre-fault controller as sim6.py.  Added:
  * on-line detector (sliding RMS of the z current, threshold, persistence) and locator
    (current centroid C over one electrical period, or fault-voltage vector V over 2.5 ms with a
    magnitude gate and fall-back to one period), optional plausibility test;
  * isolation of the located leg (both gates off): the leg pole voltage is whatever keeps the
    phase current at zero (floating), or a diode rail when the current cannot be held at zero;
  * post-fault current references in the z plane (minimum loss ML, maximum torque MT, single
    three-phase SS) and a resonant term at the electrical frequency in the z current loop,
    with the current limit derated by the factor of the mode.
"""
import numpy as np
from sim6 import P, GAINS, T, TH, NAMES, ANALYTIC, is_ref

FS = 20e3
DER = {"ML": 0.5547, "MT": 0.5774, "SS": 0.5}          # peak-current derating factors (verified, sec. 5)
REF_ANG = np.array([ANALYTIC[n] for n in NAMES[1:]])


def zref_post(iab, k, mode):
    """post-fault z-current reference for an open phase k (leg isolated) or a disabled set (SS)"""
    if mode == "SS":
        return np.where(k < 3, -np.conj(iab), np.conj(iab))
    u = np.exp(1j * 5 * TH[k]); a = iab * np.exp(-1j * TH[k])
    if mode == "ML":
        return -a.real * u
    return -a * u                                            # MT: y = -Im(a)


def sat_fe(Ipk):
    """First-order saturation factor from the JMAG torque (table tab:jmag): 1 up to the rated per-set peak
    current (320 A, calibration point), 0.498 at 1 kA and 0.233 at 2 kA per set; applied to psi_f, L_d, L_q, L_z."""
    return np.interp(Ipk, [0.0, 320.0, 1000.0, 2000.0], [1.0, 1.0, 0.4865 / 0.9765, 0.2272 / 0.9765])


def simulate_ftc(cases, method="V", mode="ML", Vdc=360.0, fw=True, drops=None, gamma=4.90,
                 t_pre=0.08, t_fault=0.010, t_run=0.12, seed=0, gains="GA", kfw=300.0,
                 w_fast=2.5e-3, m_fast=0.025, plaus=None, plaus_action="SS", force_leg=None,
                 fault2=None, speed_free=True, spread=0.05, gain_spread=0.005, kr=1500.0, wc=5.0,
                 Rs_n=P["Rs"], Lz_n=P["Lz"], record_every=10, ramp=2e-3, th0=None, zres=0.1, harm=None, sat=None, res_h=None, lead_h=1.5, res_dq=None, harm_phase=None):
    """cases: rpm, load, fault (1..12), noise.  method: none | ideal | C | V.
    force_leg: array of legs to isolate instead of the located one (misdiagnosis study).
    plaus: dict(r_thr deg, mnorm) -> if the one-period V decision is implausible, plaus_action."""
    drops = drops if drops is not None else dict(Vce0=1.0, rce=2.0e-3, Vf0=1.0, rd=1.5e-3)
    rng = np.random.default_rng(seed)
    B = len(cases["rpm"]); g = GAINS[gains]; p, dt = P["p"], P["dt"]
    psi_c, Ld_c, Lq_c = P["psi"], P["Ld"], P["Lq"]
    sp = lambda: 1 + rng.uniform(-spread, spread, B)
    Rs = P["Rs"] * sp(); Ld = P["Ld"] * sp(); Lq = P["Lq"] * sp(); Lz = P["Lz"] * sp(); psi = P["psi"]
    gain_err = 1 + rng.uniform(-gain_spread, gain_spread, (B, 6))
    noise = cases["noise"][:, None]
    tdk = np.full((B, 6), P["td"])
    wm = cases["rpm"] * 2 * np.pi / 60; wref = wm.copy(); TL = cases["load"] * P["Tmax"]
    th = rng.uniform(0, 2 * np.pi, B)
    if th0 is not None: th = np.full(B, float(th0))
    harm_ph = {h: rng.uniform(0, 2 * np.pi, B) for h in harm} if harm is not None else None
    if harm is not None and harm_phase is not None:
        harm_ph = {h: np.full(B, float(harm_phase[h])) for h in harm}
    Is = is_ref(TL, psi_c, Ld_c, Lq_c)
    idq = np.stack([-Is * np.sin(P["delta"]), Is * np.cos(P["delta"])], 1); iz = np.zeros((B, 2))
    we = p * wm
    xd = Rs * idq[:, 0] + we * (Lq_c - Lq) * idq[:, 1]
    xq = Rs * idq[:, 1] + we * (Ld * idq[:, 0] + psi - Ld_c * idq[:, 0] - psi_c)
    xz = np.zeros((B, 2)); xw = TL + P["B"] * wm
    ra = np.zeros((B, 2)); rb = np.zeros((B, 2))           # resonant states (per z axis)
    RH = {h: [np.zeros((B, 2)), np.zeros((B, 2))] for h in (res_h or {})}   # harmonic resonant states
    RD = {h: [np.zeros((B, 2)), np.zeros((B, 2))] for h in (res_dq or {})}  # d-q resonant states (h*we in the rotor frame)
    duty = np.full((B, 6), 0.5); duty_next = duty.copy(); did_fw = np.zeros(B)
    fault = cases["fault"].astype(int)
    fphase = np.where(fault > 0, (fault - 1) // 2, -1); fupper = (fault > 0) & ((fault - 1) % 2 == 0)
    if fault2 is not None:
        f2phase = np.where(fault2 > 0, (fault2 - 1) // 2, -1); f2upper = (fault2 > 0) & ((fault2 - 1) % 2 == 0)
    nsteps = int(round((t_pre + t_fault + t_run) / dt)); ctrl_every = 10; Tc = 1 / P["fsw"]
    umax = 0.95 * np.sqrt(3) * Vdc / 2; Ts = 1 / P["fc"]; udqmax = umax * np.sqrt(1 - zres ** 2)
    sub = (np.arange(8) + 0.5) / 8 * dt; rows = np.arange(B)
    nsamp = nsteps // ctrl_every + 1
    zh = np.zeros((B, nsamp), complex); uh = np.zeros((B, nsamp), complex)
    e2 = np.zeros((B, 20)); run_ = np.zeros(B, int); n0 = np.full(B, -1); Nw = np.zeros(B, int)
    stage = np.zeros(B, int)               # 0 normal, 1 alarm (collecting), 2 decided -> post-fault
    dec_switch = np.zeros(B, int); dec_n = np.full(B, -1); flagged = np.zeros(B, bool)
    post_mode = np.array([""] * B, dtype=object); post_k = np.full(B, -1)
    off = np.zeros((B, 6), bool); off_next = off.copy()   # gate commands take effect one step later
    Imax_c = np.full(B, P["Imax"])
    uz_prev = np.zeros((B, 2)); s_idx = 0
    rec = dict(Te=[], wm=[], iph=[], t=[])
    n_fault = int(round((t_pre + t_fault) / dt))
    if method == "ideal":
        pass
    for n in range(nsteps):
        t = n * dt
        active = n >= n_fault
        if method == "ideal" and n == n_fault:                     # reconfigure at the fault instant
            stage[:] = 2; dec_switch[:] = fault; dec_n[:] = s_idx
            kk = fphase if force_leg is None else force_leg
            post_k[:] = kk; post_mode[:] = mode
            for b in range(B):
                if mode == "SS":
                    off_next[b, (0 if kk[b] < 3 else 3):(3 if kk[b] < 3 else 6)] = True
                else:
                    off_next[b, kk[b]] = True
            Imax_c[:] = DER[mode] * P["Imax"]
        off = off_next.copy()
        cs, sn = np.cos(th), np.sin(th)
        iab = np.stack([idq[:, 0] * cs - idq[:, 1] * sn, idq[:, 0] * sn + idq[:, 1] * cs], 1)
        iph = np.concatenate([iab, iz, np.zeros((B, 2))], 1) @ T
        if sat is not None:      # first-order saturation correction from the FE torque (per-set peak current, VSD scaling)
            ssat = sat(np.maximum(np.abs(iph[:, :3]).max(1), np.abs(iph[:, 3:]).max(1)))
        else:
            ssat = 1.0
        Ld_t = Ld * ssat; Lq_t = Lq * ssat; Lz_t = Lz * ssat; psi_t = psi * ssat
        if n % ctrl_every == 0:
            meas = iph * gain_err + noise * rng.standard_normal((B, 6))
            mv = meas @ T.T; zc = mv[:, 2] + 1j * mv[:, 3]
            zh[:, s_idx] = zc; uh[:, s_idx] = uz_prev[:, 0] + 1j * uz_prev[:, 1]
            if n % (ctrl_every * record_every // 10) == 0:
                rec["Te"].append(p * (psi_t * idq[:, 1] + (Ld_t - Lq_t) * idq[:, 0] * idq[:, 1])); rec["wm"].append(wm.copy())
                rec["iph"].append(iph.copy()); rec["t"].append(t)
            # ---------------- on-line detection and location ----------------
            if method in ("C", "V") and t >= t_pre:
                e2[:, s_idx % 20] = np.abs(zc) ** 2
                J = np.sqrt(e2.mean(1))
                st0 = stage == 0
                run_ = np.where(st0 & (J > gamma), run_ + 1, 0)
                hit = st0 & (run_ >= 10)
                if hit.any():
                    n0[hit] = s_idx - 9; stage[hit] = 1
                    Nper = np.round(FS * 2 * np.pi / (p * np.abs(wm))).astype(int)
                    Nw[hit] = Nper[hit] if method == "C" else int(round(w_fast * FS))
                ready = (stage == 1) & (s_idx >= n0 + Nw - 1)
                for b in np.where(ready)[0]:
                    a, N = n0[b], Nw[b]; zz = zh[b, a:a + N]
                    if method == "C":
                        x = zz.mean()
                    else:
                        x = Rs_n * zz.mean() + Lz_n * (zz[-1] - zz[0]) / (N / FS) - uh[b, a:a + N].mean()
                    Nper_b = int(round(FS * 2 * np.pi / (p * abs(wm[b]))))
                    if method == "V" and N < Nper_b and abs(x) / Vdc < m_fast:
                        Nw[b] = Nper_b; continue                  # magnitude gate failed: extend to one period
                    d = np.angle(np.exp(1j * (np.angle(x) - REF_ANG)))
                    j = int(np.argmin(np.abs(d))); sw = j + 1; resid = np.degrees(abs(d[j]))
                    dec_switch[b] = sw; dec_n[b] = s_idx; stage[b] = 2
                    kk = (sw - 1) // 2 if force_leg is None else int(force_leg[b])
                    md = mode
                    if plaus is not None:
                        # plausibility on the one-period fault-voltage vector
                        aP = n0[b]; NP = Nper_b
                        if s_idx < aP + NP - 1:
                            stage[b] = 1; Nw[b] = NP; continue        # wait for a full period
                        zz2 = zh[b, aP:aP + NP]
                        xv = Rs_n * zz2.mean() + Lz_n * (zz2[-1] - zz2[0]) / (NP / FS) - uh[b, aP:aP + NP].mean()
                        d2 = np.angle(np.exp(1j * (np.angle(xv) - REF_ANG))); j2 = int(np.argmin(np.abs(d2)))
                        if np.degrees(abs(d2[j2])) > plaus["r_thr"] or abs(xv) / Vdc < plaus["mnorm"]:
                            flagged[b] = True; md = plaus_action
                    post_k[b] = kk; post_mode[b] = md
                    if md == "SS":
                        off_next[b, (0 if kk < 3 else 3):(3 if kk < 3 else 6)] = True
                    elif md == "STOP":
                        off_next[b, :] = True
                    else:
                        off_next[b, kk] = True
                    Imax_c[b] = DER.get(md, 0.0) * P["Imax"]
            # ---------------- controller ----------------
            duty = duty_next
            ia_m, ib_m = mv[:, 0], mv[:, 1]
            idm = ia_m * cs + ib_m * sn; iqm = -ia_m * sn + ib_m * cs
            ew = wref - wm
            Tref_raw = g["kpw"] * ew + xw
            Tref = np.clip(Tref_raw, -P["Tmax"], P["Tmax"])
            xw = xw + Ts * g["kiw"] * ew + (Tref - Tref_raw) * 0.5
            Isr = np.minimum(is_ref(Tref, psi_c, Ld_c, Lq_c), Imax_c)
            idr = -Isr * np.sin(P["delta"]); iqr = np.sign(Tref) * Isr * np.cos(P["delta"])
            if fw:
                idr0 = idr.copy(); idmin = np.maximum(np.minimum(idr, -psi_c / Ld_c), -Imax_c)   # no field weakening beyond the characteristic current
                idr = np.maximum(idr + did_fw, idmin)
                iq_t = Tref / (p * (psi_c + (Ld_c - Lq_c) * idr))
                iqr = np.sign(iq_t) * np.minimum(np.abs(iq_t), np.sqrt(np.maximum(Imax_c ** 2 - idr ** 2, 0)))
            ed, eq = idr - idm, iqr - iqm
            pf_dq = ((stage == 2) & (post_mode != "") & (post_mode != "STOP"))[:, None]
            udh = np.zeros((B, 2))
            for h, st in RD.items():
                th_h = h * (p * wm) * Ts; phi = lead_h * th_h
                udh += np.where(pf_dq, np.cos(phi)[:, None] * st[0] - (np.sin(phi) * (2 / Ts) * np.sin(th_h / 2))[:, None] * st[1], 0.0)
                wh = ((2 / Ts) * np.sin(th_h / 2))[:, None]; edq = np.stack([ed, eq], 1)
                an = st[0] + Ts * (res_dq[h] * edq - wc * 2 * st[0] - wh ** 2 * st[1])
                st[1] = np.where(pf_dq, st[1] + Ts * an, 0.0); st[0] = np.where(pf_dq, an, 0.0)
            ud_raw = g["kpdq"] * ed + xd - we * Lq_c * iqm + udh[:, 0]
            uq_raw = g["kpdq"] * eq + xq + we * (Ld_c * idm + psi_c) + udh[:, 1]
            mag = np.hypot(ud_raw, uq_raw); sc = np.minimum(1, udqmax / np.maximum(mag, 1e-9))
            ud, uq = ud_raw * sc, uq_raw * sc
            if fw:
                did_fw = np.clip(did_fw + Ts * kfw * (0.95 * udqmax - mag), np.minimum(idmin - idr0, 0.0), 0.0)
            Tt = g["kpdq"] / g["kidq"]
            xd = xd + Ts * g["kidq"] * ed + (ud - ud_raw) * Ts / Tt
            xq = xq + Ts * g["kidq"] * eq + (uq - uq_raw) * Ts / Tt
            # z reference: zero before reconfiguration, post-fault reference after
            pf = (stage == 2) & (post_mode != "") & (post_mode != "STOP")
            izr = np.zeros(B, complex)
            if pf.any():
                iabr = (idr + 1j * iqr) * np.exp(1j * th)
                for md in ("ML", "MT", "SS"):
                    sel = pf & (post_mode == md)
                    if sel.any():
                        izr[sel] = zref_post(iabr[sel], post_k[sel], md)
                izr = izr * np.clip((s_idx - dec_n) / max(ramp * FS, 1), 0, 1)   # ramp the z reference in
            ez = np.stack([izr.real, izr.imag], 1) - mv[:, 2:4]
            uhr = np.zeros((B, 2))
            for h, st in RH.items():      # harmonic resonant terms at h*we, delay-compensating phase lead
                th_h = h * (p * wm) * Ts; phi = lead_h * th_h
                uhr += np.cos(phi)[:, None] * st[0] - (np.sin(phi) * (2 / Ts) * np.sin(th_h / 2))[:, None] * st[1]
            uz_raw = g["kpz"] * ez + xz + np.where(pf[:, None], ra + uhr, 0.0)
            rem = np.where(sc < 1, umax * zres, np.sqrt(np.maximum(umax ** 2 - (ud ** 2 + uq ** 2), 0)))   # z reserve when d-q saturates
            mz = np.hypot(uz_raw[:, 0], uz_raw[:, 1]); scz = np.minimum(1, rem / np.maximum(mz, 1e-9))[:, None]
            uz = uz_raw * scz; uz_prev = uz.copy()
            Ttz = g["kpz"] / g["kiz"]
            xz = xz + Ts * g["kiz"] * ez + (uz - uz_raw) * Ts / Ttz
            # resonant term at the measured electrical frequency (semi-implicit Euler), post-fault only
            wr = (p * wm)[:, None]
            ra_new = ra + Ts * (kr * ez - wc * 2 * ra - wr ** 2 * rb)
            rb = rb + Ts * ra_new; ra = np.where(pf[:, None], ra_new, 0.0); rb = np.where(pf[:, None], rb, 0.0)
            for h, st in RH.items():      # prewarped so that the discrete oscillator resonates exactly at h*we
                wh = ((2 / Ts) * np.sin(h * (p * wm) * Ts / 2))[:, None]
                an = st[0] + Ts * (res_h[h] * ez - wc * 2 * st[0] - wh ** 2 * st[1])
                st[1] = np.where(pf[:, None], st[1] + Ts * an, 0.0); st[0] = np.where(pf[:, None], an, 0.0)
            ua = ud * cs - uq * sn; ub = ud * sn + uq * cs
            vph = np.concatenate([np.stack([ua, ub], 1), uz, np.zeros((B, 2))], 1) @ T
            duty_next = np.clip(0.5 + vph / Vdc, 0, 1)
            s_idx += 1
        # ---------------- inverter (extended model) ----------------
        cphase = (((8 * n + np.arange(8)) % 160) + 0.5) / 160.0; carrier = 1 - np.abs(2 * cphase - 1)   # exact sub-sample carrier (fsw = 10 kHz, dt = 5 us)
        s = (duty[:, :, None] > carrier[None, None, :]).mean(-1)
        sgn = np.sign(iph); se = np.clip(s - sgn * tdk * P["fsw"], 0.0, 1.0)
        ai = np.abs(iph); Vsw = drops["Vce0"] + drops["rce"] * ai; Vd = drops["Vf0"] + drops["rd"] * ai
        vpole = se * Vdc - np.where(iph > 0, se * Vsw + (1 - se) * Vd, -(se * Vd + (1 - se) * Vsw)) * (ai > 0)

        def dphase(vp):
            va = vp.copy(); va[:, :3] -= va[:, :3].mean(1, keepdims=True); va[:, 3:] -= va[:, 3:].mean(1, keepdims=True)
            uu = va @ T.T
            if harm is not None:
                eh = np.zeros((B, 6)); E1 = we * psi_t / np.sqrt(3)
                for h, amp in harm.items():
                    eh += amp * E1[:, None] * np.cos(h * (th[:, None] - TH[None, :]) + harm_ph[h][:, None])
                uu = uu - eh @ T.T
            udd = uu[:, 0] * cs + uu[:, 1] * sn; uqq = -uu[:, 0] * sn + uu[:, 1] * cs
            d1 = (udd - Rs * idq[:, 0] + we * Lq_t * idq[:, 1]) / Ld_t
            d2 = (uqq - Rs * idq[:, 1] - we * (Ld_t * idq[:, 0] + psi_t)) / Lq_t
            d3 = (uu[:, 2:4] - Rs[:, None] * iz) / Lz_t[:, None]
            return d1, d2, d3

        def to_ph(d1, d2, d3):
            dab = np.stack([d1 * cs - d2 * sn, d1 * sn + d2 * cs], 1)
            return np.concatenate([dab, d3, np.zeros((B, 2))], 1) @ T

        if active:
            # open switch of the faulted leg (exact one-step model), unless that leg is isolated
            fm = (fphase >= 0) & ~off[rows, np.clip(fphase, 0, 5)]
            if fm.any():
                k = np.clip(fphase, 0, 5); ik = iph[rows, k]; vnorm_k = vpole[rows, k].copy()
                inext = ik + dt * to_ph(*dphase(vpole))[rows, k]
                w = np.zeros((B, 6)); w[rows, k] = 1.0
                setm = np.where(k[:, None] < 3, np.r_[np.ones(3), np.zeros(3)][None, :], np.r_[np.zeros(3), np.ones(3)][None, :])
                w = w - setm / 3.0; wv = w @ T.T
                wd = wv[:, 0] * cs + wv[:, 1] * sn; wq = -wv[:, 0] * sn + wv[:, 1] * cs
                lv = np.stack([(wd / Ld_t) * cs - (wq / Lq_t) * sn, (wd / Ld_t) * sn + (wq / Lq_t) * cs, wv[:, 2] / Lz_t, wv[:, 3] / Lz_t, 0 * wd, 0 * wd], 1) @ T
                gk = dt * lv[rows, k]
                Vdf = drops["Vf0"] + drops["rd"] * np.abs(ik); newv = vnorm_k.copy()
                up = fm & fupper & (ik >= 0) & (inext > 0); inext_d = inext + gk * (-Vdf - vnorm_k)
                use_d = up & (inext_d > 0); flt = up & ~(inext_d > 0)
                newv[use_d] = -Vdf[use_d]; newv[flt] = vnorm_k[flt] - inext[flt] / gk[flt]
                lo = fm & (~fupper) & (ik <= 0) & (inext < 0); inext_d2 = inext + gk * (Vdc + Vdf - vnorm_k)
                use_d2 = lo & (inext_d2 < 0); flt2 = lo & ~(inext_d2 < 0)
                newv[use_d2] = (Vdc + Vdf)[use_d2]; newv[flt2] = vnorm_k[flt2] - inext[flt2] / gk[flt2]
                vpole[rows, k] = np.where(fm, newv, vpole[rows, k])
            if fault2 is not None:
                fm2 = (f2phase >= 0) & ~off[rows, np.clip(f2phase, 0, 5)]; k2 = np.clip(f2phase, 0, 5); ik2 = iph[rows, k2]
                a0 = fm2 & f2upper & (ik2 > 0); a1 = fm2 & (~f2upper) & (ik2 < 0)
                vpole[rows[a0], k2[a0]] = -(drops["Vf0"] + drops["rd"] * ik2[a0]); vpole[rows[a1], k2[a1]] = Vdc + drops["Vf0"] - drops["rd"] * ik2[a1]
        if off.any():
            # isolated legs (both gates off): diode rail while the current flows, floating at zero current
            ob = np.where(off.any(1))[0]
            eps = 1e-6
            vD = drops["Vf0"] + drops["rd"] * ai
            vpole = np.where(off & (iph > eps), -vD, vpole)
            vpole = np.where(off & (iph < -eps), Vdc + vD, vpole)
            base = to_ph(*dphase(vpole))
            inext = iph + dt * base
            fl = off & ((np.abs(iph) <= eps) | ((iph > eps) & (inext < 0)) | ((iph < -eps) & (inext > 0)))
            if fl.any():
                S = np.zeros((B, 6, 6))
                for j in range(6):
                    if fl[:, j].any():
                        v2 = vpole.copy(); v2[:, j] += 1.0
                        S[:, :, j] = dt * (to_ph(*dphase(v2)) - base)
                Mk = fl[:, :, None] & fl[:, None, :]
                Sm = np.where(Mk, S, 0.0)
                rhs = np.where(fl, -inext, 0.0)
                dv = np.einsum("bij,bj->bi", np.linalg.pinv(Sm[ob], rcond=1e-9), rhs[ob])
                vp = vpole[ob] + np.where(fl[ob], dv, 0.0)
                vpole[ob] = np.where(fl[ob], np.clip(vp, -vD[ob], Vdc + vD[ob]), vpole[ob])
        did, diq, diz = dphase(vpole)
        Te = p * (psi_t * idq[:, 1] + (Ld_t - Lq_t) * idq[:, 0] * idq[:, 1])
        idq = idq + dt * np.stack([did, diq], 1); iz = iz + dt * diz
        if speed_free and t >= t_pre:
            wm = wm + dt * (Te - TL - P["B"] * wm) / P["J"]
        we = p * wm; th = th + dt * we
    out = {k: np.array(v) for k, v in rec.items()}
    out["Te"] = out["Te"].T; out["wm"] = out["wm"].T; out["iph"] = out["iph"].transpose(1, 0, 2)
    out.update(dec_switch=dec_switch, dec_n=dec_n, n0=n0, flagged=flagged, post_k=post_k,
               post_mode=post_mode, s_fault=int(round((t_pre + t_fault) * FS)), Rs=Rs, TL=TL, wref=wref)
    return out
