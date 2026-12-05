function [duty, meas, uzc] = erx_controller(t, i6, th, we, wm, Pc, NZ)
%ERX_CONTROLLER  Speed PI + fixed-angle current references + PI d-q and z loops (20 kHz),
% d-q priority voltage allocation with a z-plane reserve of 0.1*umax, field weakening limited to
% -psi/Ld, duty applied one control period later (identical to sim6.py with fw=True, zres=0.1).
% Pc: [kpdq kidq kpz kiz kpw kiw Ldc Lqc psic p Vdc Tmax Imax delta wref xd0 xq0 xw0 dt nctrl g1..g6]
% NZ: 6 x Nsamples sensor noise (A), one column per control sample.
% Outputs (held between control samples): duty (6x1, applied now), meas (6x1), uzc (2x1, applied command).
persistent dA dN xd xq xz xw k measS uzP uzS dfw
dt = Pc(19); nctrl = Pc(20);
if isempty(k) || t < 0.5*dt
    dA = 0.5*ones(6,1); dN = dA; xd = Pc(16); xq = Pc(17); xz = [0; 0]; xw = Pc(18);
    k = 0; measS = zeros(6,1); uzP = [0; 0]; uzS = [0; 0]; dfw = 0;
end
if mod(k, nctrl) == 0
    thv = [0 -120 120 30 -90 150]*pi/180;
    T = sqrt(1/3)*[cos(thv); sin(thv); cos(5*thv); sin(5*thv); [1 1 1 0 0 0]; [0 0 0 1 1 1]];
    ns = k/nctrl + 1;
    nz = zeros(6,1); if ns <= size(NZ, 2), nz = NZ(:, ns); end
    measS = i6(:).*Pc(21:26).' + nz;
    uzS = uzP;                         % command applied during the coming control period
    dA = dN;
    kpdq = Pc(1); kidq = Pc(2); kpz = Pc(3); kiz = Pc(4); kpw = Pc(5); kiw = Pc(6);
    Ldc = Pc(7); Lqc = Pc(8); psic = Pc(9); p = Pc(10); Vdc = Pc(11);
    Tmax = Pc(12); Imax = Pc(13); dl = Pc(14); wref = Pc(15);
    Ts = nctrl*dt; umax = 0.95*sqrt(3)*Vdc/2; zres = 0.1; kfw = 300; udqmax = umax*sqrt(1 - zres^2);
    mv = T*measS; cs = cos(th); sn = sin(th);
    idm = mv(1)*cs + mv(2)*sn; iqm = -mv(1)*sn + mv(2)*cs;
    ew = wref - wm;
    Tr0 = kpw*ew + xw; Tr = min(max(Tr0, -Tmax), Tmax);
    xw = xw + Ts*kiw*ew + (Tr - Tr0)*0.5;
    a = p*(Lqc - Ldc)*sin(dl)*cos(dl); b = p*psic*cos(dl);
    Is = min((-b + sqrt(b*b + 4*a*abs(Tr)))/(2*a), Imax);
    idr = -Is*sin(dl); iqr = sign(Tr)*Is*cos(dl);
    idr0 = idr; idmin = max(min(idr, -psic/Ldc), -Imax);      % no field weakening beyond -psi/Ld
    idr = max(idr + dfw, idmin);
    iqt = Tr/(p*(psic + (Ldc - Lqc)*idr));
    iqr = sign(iqt)*min(abs(iqt), sqrt(max(Imax^2 - idr^2, 0)));
    ed = idr - idm; eq = iqr - iqm;
    ud0 = kpdq*ed + xd - we*Lqc*iqm;
    uq0 = kpdq*eq + xq + we*(Ldc*idm + psic);
    mag = hypot(ud0, uq0);
    sc = min(1, udqmax/max(mag, 1e-9));
    ud = ud0*sc; uq = uq0*sc;
    dfw = min(max(dfw + Ts*kfw*(0.95*udqmax - mag), min(idmin - idr0, 0)), 0);
    Tt = kpdq/kidq;
    xd = xd + Ts*kidq*ed + (ud - ud0)*Ts/Tt;
    xq = xq + Ts*kidq*eq + (uq - uq0)*Ts/Tt;
    ez = -mv(3:4);
    uz0 = kpz*ez + xz;
    if sc < 1, rem = umax*zres; else, rem = sqrt(max(umax^2 - (ud^2 + uq^2), 0)); end
    scz = min(1, rem/max(hypot(uz0(1), uz0(2)), 1e-9));
    uz = uz0*scz;
    Ttz = kpz/kiz;
    xz = xz + Ts*kiz*ez + (uz - uz0)*Ts/Ttz;
    uzP = uz;
    ua = ud*cs - uq*sn; ub = ud*sn + uq*cs;
    vph6 = T.'*[ua; ub; uz; 0; 0];
    dN = min(max(0.5 + vph6/Vdc, 0), 1);
end
k = k + 1;
duty = dA; meas = measS; uzc = uzS;
end
