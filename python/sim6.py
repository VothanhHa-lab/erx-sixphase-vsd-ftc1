"""Re-implementation of the closed-loop switching model of the asymmetrical
six-phase IPMSM drive described in the manuscript (sections 3-5).
All cases of a batch are simulated in parallel (vectorised over cases).
"""
import numpy as np

# ---------------- parameters (fitted model, table 2) ----------------
# psi, Ld, Lq: JMAG-calibrated values (VSD scaling, section 2.3); Rs, Lz, J, B provisional.
P = dict(p=4, Rs=0.018, Ld=0.512e-3, Lq=0.652e-3, Lz=0.30e-3, psi=0.1352,
         J=0.10, B=0.005, Vdc=360.0, fsw=10e3, fc=20e3, dt=5e-6, td=2e-6,
         Tmax=None, Imax=np.sqrt(3) * 320.0, delta=np.radians(40.0))
# rated torque = model torque at the current limit and the 40 deg current angle
_iq, _id = P["Imax"] * np.cos(P["delta"]), -P["Imax"] * np.sin(P["delta"])
P["Tmax"] = float(P["p"] * (P["psi"] * _iq + (P["Ld"] - P["Lq"]) * _id * _iq))
GAINS = {"GA": dict(kpdq=4.262, kidq=7230., kpz=1.399, kiz=2947., kpw=20.56, kiw=1933.),
         "CONV": dict(kpdq=1.728, kidq=56.55, kpz=0.9425, kiz=56.55, kpw=6.283, kiw=98.7)}

TH = np.radians([0, -120, 120, 30, -90, 150])           # A B C X Y Z
T = np.sqrt(1 / 3) * np.vstack([np.cos(TH), np.sin(TH), np.cos(5 * TH), np.sin(5 * TH),
                                [1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1]])
T[4] = np.array([1, 1, 1, 0, 0, 0]) / np.sqrt(3)
T[5] = np.array([0, 0, 0, 1, 1, 1]) / np.sqrt(3)
assert np.allclose(T @ T.T, np.eye(6))
TI = T.T
NAMES = ["H", "AU", "AL", "BU", "BL", "CU", "CL", "XU", "XL", "YU", "YL", "ZU", "ZL"]
# nominal directions (Prop. 1): lower switch 5*theta_k, upper +pi
ANALYTIC = {}
for k, ph in enumerate("ABCXYZ"):
    ANALYTIC[ph + "L"] = np.angle(np.exp(1j * 5 * TH[k]))
    ANALYTIC[ph + "U"] = np.angle(np.exp(1j * (5 * TH[k] + np.pi)))


def is_ref(Te, psi, Ld, Lq, p=4, delta=P["delta"]):
    a = p * (Lq - Ld) * np.sin(delta) * np.cos(delta)
    b = p * psi * np.cos(delta)
    Te = np.abs(Te)
    return (-b + np.sqrt(b * b + 4 * a * Te)) / (2 * a)


def simulate(cases, t_pre=0.010, t_run=0.035, t_fault=0.010, gains="GA", seed=0,
             harm=None, record_every=10, td_xyz=None, sensor=None, fault2=None, freeze_gamma=None, return_u=False, profile=None, rec_extra=False, return_full=False, spread=0.05, gain_spread=0.005, th0=None,
             drops=None, dcm=False, fw=False, Vdc=None, kfw=300.0, rec_fault_dv=False, speed_fixed=False, zres=0.1, meas_fn=None):
    """cases: dict of arrays (length B): rpm, load, fault (0..12), noise (A), plus optional
    param overrides.  Returns measured phase currents at the control rate after t_pre."""
    rng = np.random.default_rng(seed)
    B = len(cases["rpm"])
    g = GAINS[gains]
    p, dt = P["p"], P["dt"]
    Vdc = P["Vdc"] if Vdc is None else float(Vdc)
    psi_c, Ld_c, Lq_c, Lz_c = (cases.get("psi_c", np.full(B, P["psi"])), cases.get("Ld_c", np.full(B, P["Ld"])),
                               cases.get("Lq_c", np.full(B, P["Lq"])), np.full(B, P["Lz"]))
    # plant parameters: +-5 % spread around the plant nominal
    sp = lambda: 1 + rng.uniform(-spread, spread, B)
    Rs = P["Rs"] * sp(); Ld = cases.get("Ld_p", np.full(B, P["Ld"])) * sp()
    Lq = cases.get("Lq_p", np.full(B, P["Lq"])) * sp(); Lz = P["Lz"] * sp()
    psi = cases.get("psi_p", np.full(B, P["psi"]))
    gain_err = 1 + rng.uniform(-gain_spread, gain_spread, (B, 6))
    gain_err0 = gain_err.copy()
    if sensor is not None:
        gain_err = gain_err * sensor.get("gain", 1.0)
    offset = np.zeros((B, 6)) if sensor is None else sensor.get("offset", np.zeros((B, 6)))
    noise = cases["noise"][:, None]
    tdk = np.full((B, 6), P["td"])
    if td_xyz is not None:
        tdk[:, 3:] = td_xyz
    wm = cases["rpm"] * 2 * np.pi / 60
    wref = wm.copy()
    TL = cases["load"] * P["Tmax"]
    th = rng.uniform(0, 2 * np.pi, B) if th0 is None else np.full(B, float(th0))
    # steady-state initial currents
    Is = is_ref(TL, psi_c, Ld_c, Lq_c)
    idq = np.stack([-Is * np.sin(P["delta"]), Is * np.cos(P["delta"])], 1)
    iz = np.zeros((B, 2))
    we = p * wm
    # integrators preset to steady state
    xd = Rs * idq[:, 0] + we * (Lq_c - Lq) * idq[:, 1]
    xq = Rs * idq[:, 1] + we * (Ld * idq[:, 0] + psi - Ld_c * idq[:, 0] - psi_c)
    xz = np.zeros((B, 2)); xw = TL + P["B"] * wm
    duty = np.full((B, 6), 0.5); duty_next = duty.copy()
    did_fw = np.zeros(B)
    dv_rec = []
    fault = cases["fault"].astype(int)
    fphase = np.where(fault > 0, (fault - 1) // 2, -1)
    fupper = (fault > 0) & ((fault - 1) % 2 == 0)
    if fault2 is not None:
        f2phase = np.where(fault2 > 0, (fault2 - 1) // 2, -1); f2upper = (fault2 > 0) & ((fault2 - 1) % 2 == 0)
    nsteps = int(round((t_pre + t_run) / dt))
    ctrl_every = int(round(1 / P["fc"] / dt))       # 10
    Tc = 1 / P["fsw"]
    umax = 0.95 * np.sqrt(3) * Vdc / 2
    udqmax = umax * np.sqrt(1 - zres ** 2)          # z-plane voltage reserve zres*umax is kept even when d-q saturates
    Ts = 1 / P["fc"]
    harm_ph = None
    if harm is not None:
        harm_ph = {h: rng.uniform(0, 2 * np.pi, B) for h in harm}
    out = []
    uout = []
    full = dict(uv=[], th=[], we=[])
    uv_prev = np.zeros((B, 6))
    ex = dict(Te=[], wm=[], iph=[], J=[], sat=[])
    sat = np.zeros(B, bool)
    uz_prev = np.zeros((B, 2))
    sub = (np.arange(8) + 0.5) / 8 * dt
    rows = np.arange(B)
    zbuf = np.zeros((B, 20)); bi = 0; run_ = np.zeros(B, int); frozen = np.zeros(B, bool)
    for n in range(nsteps):
        t = n * dt
        active = t >= t_pre + t_fault - 1e-12
        cs, sn = np.cos(th), np.sin(th)
        iab = np.stack([idq[:, 0] * cs - idq[:, 1] * sn, idq[:, 0] * sn + idq[:, 1] * cs], 1)
        iv = np.concatenate([iab, iz, np.zeros((B, 2))], 1)
        iph = iv @ T                                  # phase currents (B,6)  (TI applied as iv @ T)
        if n % ctrl_every == 0:
            son = sensor is not None and (not sensor.get("onset", False) or active)
            if son:
                meas = iph * gain_err + offset + noise * rng.standard_normal((B, 6))
            else:
                meas = iph * gain_err0 + noise * rng.standard_normal((B, 6))
            if son and "stuck" in sensor:
                meas[rows, sensor["stuck"]] = 0.0
            if meas_fn is not None:        # optional measurement-path model (ADC, PWM-correlated noise); default off
                meas = meas_fn(meas, iph, duty, rng)
            if n * dt >= t_pre - 1e-12 and (n - int(round(t_pre / dt))) % record_every == 0:
                out.append(meas.copy())
                uout.append(uz_prev.copy())
                if return_full:
                    full["uv"].append(uv_prev.copy()); full["th"].append(th.copy()); full["we"].append(we.copy())
                if rec_extra:
                    ex["Te"].append(p * (psi * idq[:, 1] + (Ld - Lq) * idq[:, 0] * idq[:, 1])); ex["wm"].append(wm.copy()); ex["iph"].append(iph.copy()); ex["sat"].append(sat.copy())
            # ---- controller ----
            if profile is not None:
                rr, ll = profile(n * dt, B)
                wref = rr * 2 * np.pi / 60; TL = ll * P["Tmax"]
            duty = duty_next
            mv = meas @ T.T
            ia_m, ib_m = mv[:, 0], mv[:, 1]
            idm = ia_m * cs + ib_m * sn; iqm = -ia_m * sn + ib_m * cs
            wem = we
            ew = wref - wm
            Tref_raw = g["kpw"] * ew + xw
            Tref = np.clip(Tref_raw, -P["Tmax"], P["Tmax"])
            xw = xw + Ts * g["kiw"] * ew + (Tref - Tref_raw) * 0.5
            Isr = np.minimum(is_ref(Tref, psi_c, Ld_c, Lq_c), P["Imax"])
            idr = -Isr * np.sin(P["delta"]); iqr = np.sign(Tref) * Isr * np.cos(P["delta"])
            if fw:
                idr0 = idr.copy(); idmin = np.maximum(np.minimum(idr, -psi_c / Ld_c), -P["Imax"])   # no field weakening beyond the characteristic current
                idr = np.maximum(idr + did_fw, idmin)
                iq_t = Tref / (P["p"] * (psi_c + (Ld_c - Lq_c) * idr))      # keep the torque reference
                iqr = np.sign(iq_t) * np.minimum(np.abs(iq_t), np.sqrt(np.maximum(P["Imax"] ** 2 - idr ** 2, 0)))
            ed, eq = idr - idm, iqr - iqm
            ud_raw = g["kpdq"] * ed + xd - wem * Lq_c * iqm
            uq_raw = g["kpdq"] * eq + xq + wem * (Ld_c * idm + psi_c)
            mag = np.hypot(ud_raw, uq_raw)
            sc = np.minimum(1, udqmax / np.maximum(mag, 1e-9))
            ud, uq = ud_raw * sc, uq_raw * sc
            if fw:   # voltage-feedback field weakening: integrate the voltage-margin error into a negative d-axis offset
                did_fw = np.clip(did_fw + Ts * kfw * (0.95 * udqmax - mag), np.minimum(idmin - idr0, 0.0), 0.0)
            Tt = g["kpdq"] / g["kidq"]
            xd = xd + Ts * g["kidq"] * ed + (ud - ud_raw) * Ts / Tt
            xq = xq + Ts * g["kidq"] * eq + (uq - uq_raw) * Ts / Tt
            ez = -mv[:, 2:4]
            if freeze_gamma is not None:
                zbuf[:, bi % 20] = (mv[:, 2:4] ** 2).sum(1); bi += 1
                Jn = np.sqrt(zbuf.mean(1)) if bi >= 20 else np.zeros(B)
                run_ = np.where(Jn > freeze_gamma, run_ + 1, 0)
                frozen |= (run_ >= 10) & (n * dt >= t_pre)
            uz_raw = g["kpz"] * ez + xz
            rem = np.where(sc < 1, umax * zres, np.sqrt(np.maximum(umax ** 2 - (ud ** 2 + uq ** 2), 0)))
            mz = np.hypot(uz_raw[:, 0], uz_raw[:, 1])
            scz = np.minimum(1, rem / np.maximum(mz, 1e-9))[:, None]
            uz = uz_raw * scz
            uz_prev = uz.copy()
            sat = (sc[:] < 1) | (scz[:, 0] < 0.999)
            Ttz = g["kpz"] / g["kiz"]
            dxz = Ts * g["kiz"] * ez + (uz - uz_raw) * Ts / Ttz
            xz = xz + np.where(frozen[:, None], 0.0, dxz)
            ua = ud * cs - uq * sn; ub = ud * sn + uq * cs
            uv = np.concatenate([np.stack([ua, ub], 1), uz, np.zeros((B, 2))], 1)
            uv_prev = uv.copy()
            vph = uv @ T
            duty_next = np.clip(0.5 + vph / Vdc, 0, 1)
        # ---- inverter ----
        cphase = ((t + sub) % Tc) / Tc
        carrier = 1 - np.abs(2 * cphase - 1)
        s = (duty[:, :, None] > carrier[None, None, :]).mean(-1)
        sgn = np.sign(iph)
        if drops is None and not dcm:
            vpole = s * Vdc - sgn * Vdc * tdk * P["fsw"]
        else:
            # extended model: dead time shortens the effective on-time (clamped to [0,1]); device drops
            se = np.clip(s - sgn * tdk * P["fsw"], 0.0, 1.0)
            vpole = se * Vdc
            if drops is not None:
                ai = np.abs(iph)
                Vsw = drops["Vce0"] + drops["rce"] * ai; Vd = drops["Vf0"] + drops["rd"] * ai
                pos = iph > 0
                vpole = vpole - np.where(pos, se * Vsw + (1 - se) * Vd, -(se * Vd + (1 - se) * Vsw)) * (ai > 0)
        cs_, sn_ = cs, sn
        def deriv(vp):
            va = vp.copy()
            va[:, :3] -= va[:, :3].mean(1, keepdims=True)
            va[:, 3:] -= va[:, 3:].mean(1, keepdims=True)
            uu = va @ T.T
            if harm is not None:
                eh = np.zeros((B, 6)); E1 = we * psi / np.sqrt(3)
                for h, amp in harm.items():
                    eh += amp * E1[:, None] * np.cos(h * (th[:, None] - TH[None, :]) + harm_ph[h][:, None])
                uu = uu - eh @ T.T
            udd = uu[:, 0] * cs_ + uu[:, 1] * sn_; uqq = -uu[:, 0] * sn_ + uu[:, 1] * cs_
            d1 = (udd - Rs * idq[:, 0] + we * Lq * idq[:, 1]) / Ld
            d2 = (uqq - Rs * idq[:, 1] - we * (Ld * idq[:, 0] + psi)) / Lq
            d3 = (uu[:, 2:4] - Rs[:, None] * iz) / Lz[:, None]
            return d1, d2, d3
        if active:
            fm = fphase >= 0
            k = np.clip(fphase, 0, 5)
            ik = iph[rows, k]
            vnorm_k = vpole[rows, k].copy()
            if not dcm:
                forced0 = fm & fupper & (ik > 0)
                forced1 = fm & (~fupper) & (ik < 0)
                vpole[rows[forced0], k[forced0]] = 0.0
                vpole[rows[forced1], k[forced1]] = Vdc
            else:
                # tentative next current of the faulted phase with the normal pole voltage
                d1, d2, d3 = deriv(vpole)
                dab = np.stack([d1 * cs - d2 * sn, d1 * sn + d2 * cs], 1)
                dph = np.concatenate([dab, d3, np.zeros((B, 2))], 1) @ T
                inext = ik + dt * dph[rows, k]
                # sensitivity of i_k(n+1) to the pole voltage of leg k: g = dt * (T' Linv T w)_k
                w = np.zeros((B, 6)); w[rows, k] = 1.0
                setm = np.where(k[:, None] < 3, np.r_[np.ones(3), np.zeros(3)][None, :], np.r_[np.zeros(3), np.ones(3)][None, :])
                w = w - setm / 3.0
                wv = w @ T.T
                wd = wv[:, 0] * cs + wv[:, 1] * sn; wq = -wv[:, 0] * sn + wv[:, 1] * cs
                ld = wd / Ld; lq = wq / Lq
                la = ld * cs - lq * sn; lb = ld * sn + lq * cs
                lv = np.stack([la, lb, wv[:, 2] / Lz, wv[:, 3] / Lz, 0 * la, 0 * la], 1) @ T
                gk = dt * lv[rows, k]
                aik = np.abs(ik)
                Vdf = (drops["Vf0"] + drops["rd"] * aik) if drops is not None else 0.0 * aik
                newv = vnorm_k.copy()
                # open upper switch: positive current impossible through the switch
                up = fm & fupper & (ik >= 0) & (inext > 0)
                vd_up = -Vdf
                inext_d = inext + gk * (vd_up - vnorm_k)
                use_d = up & (inext_d > 0)
                flt = up & ~(inext_d > 0)
                newv[use_d] = vd_up[use_d]
                newv[flt] = vnorm_k[flt] - inext[flt] / gk[flt]
                # open lower switch: negative current impossible through the switch
                lo = fm & (~fupper) & (ik <= 0) & (inext < 0)
                vd_lo = Vdc + Vdf
                inext_d2 = inext + gk * (vd_lo - vnorm_k)
                use_d2 = lo & (inext_d2 < 0)
                flt2 = lo & ~(inext_d2 < 0)
                newv[use_d2] = vd_lo[use_d2]
                newv[flt2] = vnorm_k[flt2] - inext[flt2] / gk[flt2]
                vpole[rows, k] = np.where(fm, newv, vpole[rows, k])
            if rec_fault_dv:
                dv_rec.append(np.where(fm, vpole[rows, k] - vnorm_k, 0.0))
            if fault2 is not None:
                fm2 = f2phase >= 0; k2 = np.clip(f2phase, 0, 5); ik2 = iph[rows, k2]
                a0 = fm2 & f2upper & (ik2 > 0); a1 = fm2 & (~f2upper) & (ik2 < 0)
                vpole[rows[a0], k2[a0]] = 0.0; vpole[rows[a1], k2[a1]] = Vdc
        did, diq, diz = deriv(vpole)
        u = None
        Te = p * (psi * idq[:, 1] + (Ld - Lq) * idq[:, 0] * idq[:, 1])
        idq = idq + dt * np.stack([did, diq], 1)
        iz = iz + dt * diz
        if not (speed_fixed is True or (speed_fixed == "pre" and t < t_pre)):
            wm = wm + dt * (Te - TL - P["B"] * wm) / P["J"]
        we = p * wm
        th = th + dt * we
    M = np.array(out).transpose(1, 0, 2)          # (B, Nsamples, 6) at 20 kHz
    if rec_fault_dv:
        return M, np.array(dv_rec).T
    if return_full:
        U = np.array(uout).transpose(1, 0, 2)
        return M, dict(uz=U[:, :, 0] + 1j * U[:, :, 1], uv=np.array(full["uv"]).transpose(1, 0, 2),
                       th=np.array(full["th"]).T, we=np.array(full["we"]).T)
    if rec_extra:
        ex = {k: np.array(v).T for k, v in ex.items() if len(v)}
        ex["iph"] = np.array([e for e in ex["iph"]]) if "iph" in ex else None
        return M, ex
    if return_u:
        U = np.array(uout).transpose(1, 0, 2)
        return M, U[:, :, 0] + 1j * U[:, :, 1]
    return M
