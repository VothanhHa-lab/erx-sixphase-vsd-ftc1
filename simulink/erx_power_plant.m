function [i6, th, we, Te, wm] = erx_power_plant(t, duty, off, Pp)
%ERX_POWER_PLANT  Power stage + machine (one block, because the voltage of an isolated or
% floating leg is set by the machine currents).  Two three-leg bridges with dead time, device
% drops, open-switch fault with exact discontinuous conduction, isolated legs (both gates off:
% diode rail while current flows, floating at zero current), six-phase IPMSM in VSD coordinates.
% Outputs are the state at the start of the step (sampled by the controller); the state is then
% advanced with the duty and gate-off commands of this step (they come through a unit delay).
% Pp: [p Rs Ld Lq Lz psi J B TL dt th0 wm0 id0 iq0 Vdc td fsw Vce0 rce Vf0 rd fault t_fault fault2 t_free speed_free ...
%      a5 a7 a11 a13 ph5 ph7 ph11 ph13 sat]   (harmonic back-EMF amplitudes/phases, sat = 1: first-order FE saturation)
persistent idq iz wmS thS
p = Pp(1); Rs = Pp(2); Ld = Pp(3); Lq = Pp(4); Lz = Pp(5); psi = Pp(6); J = Pp(7); B = Pp(8);
TL = Pp(9); dt = Pp(10); Vdc = Pp(15); td = Pp(16); fsw = Pp(17);
Vce0 = Pp(18); rce = Pp(19); Vf0 = Pp(20); rd = Pp(21); fid = Pp(22); tf = Pp(23); fid2 = Pp(24);
tfree = Pp(25); sfree = Pp(26);
HA = Pp(27:30); HP = Pp(31:34); HN = [5 7 11 13]; satOn = Pp(35) > 0.5;
thv = [0 -120 120 30 -90 150]*pi/180;
T = sqrt(1/3)*[cos(thv); sin(thv); cos(5*thv); sin(5*thv); [1 1 1 0 0 0]; [0 0 0 1 1 1]];
if isempty(idq) || t < 0.5*dt
    idq = [Pp(13); Pp(14)]; iz = [0; 0]; wmS = Pp(12); thS = Pp(11);
end
weS = p*wmS; cs = cos(thS); sn = sin(thS);
iab = [idq(1)*cs - idq(2)*sn; idq(1)*sn + idq(2)*cs];
iph = T.'*[iab; iz; 0; 0];
i6 = iph; th = thS; wm = wmS; we = weS;
ssat = 1;
if satOn   % factor from the FE/model torque ratio vs per-set peak current (sim_ftc.sat_fe)
    ssat = interp1([0 320 1000 2000 1e9], [1 1 0.4865/0.9765 0.2272/0.9765 0.2272/0.9765], max(max(abs(iph(1:3))), max(abs(iph(4:6)))));
end
Ld = Ld*ssat; Lq = Lq*ssat; Lz = Lz*ssat; psi = psi*ssat;
eh = zeros(6,1);
if any(HA)
    E1 = weS*psi/sqrt(3);
    for h = 1:4, eh = eh + HA(h)*E1*cos(HN(h)*(thS - thv(:)) + HP(h)); end
end
Te = p*(psi*idq(2) + (Ld - Lq)*idq(1)*idq(2));
% ---------------- inverter ----------------
nst = round(t/dt); npc = round(8/(fsw*dt));               % carrier sub-samples per PWM period (160)
cph = (mod(8*nst + (0:7), npc) + 0.5)/npc; car = 1 - abs(2*cph - 1);
s = zeros(6,1);
for k = 1:6, s(k) = mean(duty(k) > car); end
se = min(max(s - sign(iph)*td*fsw, 0), 1);
ai = abs(iph); Vsw = Vce0 + rce*ai; Vd = Vf0 + rd*ai;
vpole = se*Vdc - ((iph > 0).*(se.*Vsw + (1 - se).*Vd) - (iph <= 0).*(se.*Vd + (1 - se).*Vsw)).*(ai > 0);
offL = off(:) > 0.5;
if t >= tf - 1e-12
    if fid >= 1
        k = floor((fid - 1)/2) + 1; upper = mod(fid - 1, 2) == 0;
        if ~offL(k)
            ik = iph(k); vn = vpole(k);
            dph = to_ph(dphase(vpole, T, cs, sn, idq, iz, weS, Rs, Ld, Lq, Lz, psi, eh), T, cs, sn);
            inext = ik + dt*dph(k);
            w = zeros(6,1); w(k) = 1;
            if k <= 3, w(1:3) = w(1:3) - 1/3; else, w(4:6) = w(4:6) - 1/3; end
            wv = T*w; wd = wv(1)*cs + wv(2)*sn; wq = -wv(1)*sn + wv(2)*cs;
            lv = T.'*[(wd/Ld)*cs - (wq/Lq)*sn; (wd/Ld)*sn + (wq/Lq)*cs; wv(3)/Lz; wv(4)/Lz; 0; 0];
            gk = dt*lv(k); Vdf = Vf0 + rd*abs(ik); nv = vn;
            if upper && ik >= 0 && inext > 0
                if inext + gk*(-Vdf - vn) > 0, nv = -Vdf; else, nv = vn - inext/gk; end
            elseif ~upper && ik <= 0 && inext < 0
                if inext + gk*(Vdc + Vdf - vn) < 0, nv = Vdc + Vdf; else, nv = vn - inext/gk; end
            end
            vpole(k) = nv;
        end
    end
    if fid2 >= 1
        k2 = floor((fid2 - 1)/2) + 1; up2 = mod(fid2 - 1, 2) == 0;
        if ~offL(k2)
            if up2 && iph(k2) > 0, vpole(k2) = -(Vf0 + rd*iph(k2)); end
            if ~up2 && iph(k2) < 0, vpole(k2) = Vdc + Vf0 - rd*iph(k2); end
        end
    end
end
if any(offL)
    ep = 1e-6; vD = Vf0 + rd*ai;
    vpole(offL & iph > ep) = -vD(offL & iph > ep);
    vpole(offL & iph < -ep) = Vdc + vD(offL & iph < -ep);
    base = to_ph(dphase(vpole, T, cs, sn, idq, iz, weS, Rs, Ld, Lq, Lz, psi, eh), T, cs, sn); inext = iph + dt*base;
    fl = offL & ((abs(iph) <= ep) | ((iph > ep) & (inext < 0)) | ((iph < -ep) & (inext > 0)));
    if any(fl)
        S = zeros(6,6);
        for j = 1:6
            if fl(j)
                v2 = vpole; v2(j) = v2(j) + 1; S(:, j) = dt*(to_ph(dphase(v2, T, cs, sn, idq, iz, weS, Rs, Ld, Lq, Lz, psi, eh), T, cs, sn) - base);
            end
        end
        Sm = S.*double(fl*fl.'); rhs = -inext.*fl;
        sv = svd(Sm); dv = pinv(Sm, 1e-9*sv(1))*rhs; vp = vpole + dv.*fl;
        vpole(fl) = min(max(vp(fl), -vD(fl)), Vdc + vD(fl));
    end
end
% ---------------- machine ----------------
d = dphase(vpole, T, cs, sn, idq, iz, weS, Rs, Ld, Lq, Lz, psi, eh);
idq = idq + dt*d(1:2); iz = iz + dt*d(3:4);
if sfree > 0.5 && t >= tfree
    wmS = wmS + dt*(Te - TL - B*wmS)/J;
end
thS = thS + dt*p*wmS;

end

function dd = dphase(vp, T, cs, sn, idq, iz, weS, Rs, Ld, Lq, Lz, psi, eh)
va = vp; va(1:3) = va(1:3) - mean(va(1:3)); va(4:6) = va(4:6) - mean(va(4:6));
uu = T*va - T*eh; ud = uu(1)*cs + uu(2)*sn; uq = -uu(1)*sn + uu(2)*cs;
dd = [(ud - Rs*idq(1) + weS*Lq*idq(2))/Ld; (uq - Rs*idq(2) - weS*(Ld*idq(1) + psi))/Lq; (uu(3:4) - Rs*iz)/Lz];
end

function y = to_ph(dd, T, cs, sn)
y = T.'*[dd(1)*cs - dd(2)*sn; dd(1)*sn + dd(2)*cs; dd(3); dd(4); 0; 0];
end
