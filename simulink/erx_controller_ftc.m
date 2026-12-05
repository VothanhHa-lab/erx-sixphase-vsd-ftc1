function [dutyOut, offOut, meas, uzc, info] = erx_controller_ftc(t, i6, th, we, wm, Pc, NZ)
%ERX_CONTROLLER_FTC  20 kHz control with on-line diagnosis and diagnosis-triggered fault-tolerant
% operation.  Speed PI, fixed-angle current references with voltage-feedback field weakening,
% PI d-q loops, PI z loop (+ resonant term at the electrical frequency after reconfiguration),
% d-q priority voltage allocation.  On-line detector (sliding RMS of i_z, threshold, persistence),
% locator C (one-period current centroid) or V (2.5 ms fault-voltage vector with magnitude gate and
% fall-back to one period), optional plausibility test, isolation of the located leg (or set),
% post-fault z references ML / MT / SS with derated current limit.
% Outputs are the commands for the NEXT integration step (they pass through a unit delay):
%   dutyOut (6x1), offOut (6x1, 1 = both gates off), meas (6x1), uzc (2x1),
%   info = [stage decided_switch decision_sample post_leg flagged post_mode]
% Pc: see erx_case_params_ftc.m
persistent dA dN xd xq xz xw k measS uzP uzS dfw ra rb e2 runc n0 Nw stage dsw dn pk pm flg Imc offN zh uh sidx RHa RHb RDa RDb
dt = Pc(19); nctrl = Pc(20); FS = 1/(nctrl*dt);
if isempty(k) || t < 0.5*dt
    dA = 0.5*ones(6,1); dN = dA; xd = Pc(16); xq = Pc(17); xz = [0; 0]; xw = Pc(18);
    k = 0; measS = zeros(6,1); uzP = [0; 0]; uzS = [0; 0]; dfw = 0; ra = [0; 0]; rb = [0; 0];
    RHa = zeros(2,2); RHb = zeros(2,2); RDa = [0; 0]; RDb = [0; 0];   % resonant states at 5we, 7we (z) and 12we (d-q)
    e2 = zeros(20,1); runc = 0; n0 = -1; Nw = 0; stage = 0; dsw = 0; dn = -1; pk = 0; pm = 0; flg = 0;
    Imc = Pc(13); offN = zeros(6,1); zh = complex(zeros(1, size(NZ,2) + 2)); uh = zh; sidx = 0;
end
thv = [0 -120 120 30 -90 150]*pi/180;
T = sqrt(1/3)*[cos(thv); sin(thv); cos(5*thv); sin(5*thv); [1 1 1 0 0 0]; [0 0 0 1 1 1]];
kpdq = Pc(1); kidq = Pc(2); kpz = Pc(3); kiz = Pc(4); kpw = Pc(5); kiw = Pc(6);
Ldc = Pc(7); Lqc = Pc(8); psic = Pc(9); p = Pc(10); Vdc = Pc(11); Tmax = Pc(12); Imax = Pc(13);
dl = Pc(14); wref = Pc(15); fw = Pc(27); kfw = Pc(28); method = Pc(29); mode = Pc(30); gam = Pc(31);
tpre = Pc(32); tf = Pc(33); fid = Pc(34); wfast = Pc(35); mfast = Pc(36); rthr = Pc(37); mnrm = Pc(38);
pact = Pc(39); fleg = Pc(40); kr = Pc(41); wc = Pc(42); Rsn = Pc(43); Lzn = Pc(44); ramp = Pc(45);
kh = Pc(46:47); kd12 = Pc(48); lead = Pc(49); hz = [5 7];
DER = [0.5547 0.5774 0.5];
r5 = mod(5*thv, 2*pi); R2 = [r5 + pi; r5]; REF = reshape(R2, 1, 12);   % AU AL BU BL ... ZU ZL
% ideal diagnosis: reconfigure at the fault instant (command issued one step ahead)
if method == 1 && stage == 0 && t + dt >= tf - 1e-12
    stage = 2; dsw = fid; dn = sidx; kk = floor((fid - 1)/2) + 1; if fleg > 0, kk = fleg; end
    pk = kk; pm = mode; offN = legs_off(kk, mode); Imc = DER(mode)*Imax;
end
if mod(k, nctrl) == 0
    ns = k/nctrl + 1; nz = zeros(6,1); if ns <= size(NZ, 2), nz = NZ(:, ns); end
    measS = i6(:).*Pc(21:26).' + nz;
    mv = T*measS; zc = mv(3) + 1i*mv(4);
    zh(sidx + 1) = zc; uh(sidx + 1) = uzP(1) + 1i*uzP(2); uzS = uzP;
    % ---------------- on-line detection and location ----------------
    if (method == 2 || method == 3) && t >= tpre - 1e-12
        e2(mod(sidx, 20) + 1) = abs(zc)^2; J = sqrt(mean(e2));
        if stage == 0
            if J > gam, runc = runc + 1; else, runc = 0; end
            if runc >= 10
                n0 = sidx - 9; stage = 1;
                if method == 2, Nw = round(FS*2*pi/(p*abs(wm))); else, Nw = round(wfast*FS); end
            end
        end
        if stage == 1 && sidx >= n0 + Nw - 1
            Nper = round(FS*2*pi/(p*abs(wm)));
            x = fvec(zh, uh, n0, Nw, method, Rsn, Lzn, FS);
            if method == 3 && Nw < Nper && abs(x)/Vdc < mfast
                Nw = Nper;                                       % magnitude gate: extend to one period
            else
                [sw, ~] = nearest_ref(x, REF);
                go = true; md = mode;
                if rthr > 0
                    if sidx < n0 + Nper - 1
                        Nw = Nper; go = false;                     % plausibility needs one period
                    else
                        xv = fvec(zh, uh, n0, Nper, 3, Rsn, Lzn, FS); [~, r2] = nearest_ref(xv, REF);
                        if r2*180/pi > rthr || abs(xv)/Vdc < mnrm, flg = 1; md = pact; end
                    end
                end
                if go
                    stage = 2; dsw = sw; dn = sidx; kk = floor((sw - 1)/2) + 1; if fleg > 0, kk = fleg; end
                    pk = kk; pm = md; offN = legs_off(kk, md);
                    if md <= 3, Imc = DER(md)*Imax; else, Imc = 0; end
                end
            end
        end
    end
    % ---------------- control ----------------
    dA = dN; Ts = nctrl*dt; umax = 0.95*sqrt(3)*Vdc/2; cs = cos(th); sn = sin(th);
    idm = mv(1)*cs + mv(2)*sn; iqm = -mv(1)*sn + mv(2)*cs;
    ew = wref - wm; Tr0 = kpw*ew + xw; Tr = min(max(Tr0, -Tmax), Tmax); xw = xw + Ts*kiw*ew + (Tr - Tr0)*0.5;
    a = p*(Lqc - Ldc)*sin(dl)*cos(dl); b = p*psic*cos(dl);
    Is = min((-b + sqrt(b*b + 4*a*abs(Tr)))/(2*a), Imc);
    idr = -Is*sin(dl); iqr = sign(Tr)*Is*cos(dl); idr0 = idr; idmin = -Imc;
    if fw > 0.5
        idmin = max(min(idr, -psic/Ldc), -Imc);   % no field weakening beyond the characteristic current
        idr = max(idr + dfw, idmin);
        iqt = Tr/(p*(psic + (Ldc - Lqc)*idr));
        iqr = sign(iqt)*min(abs(iqt), sqrt(max(Imc^2 - idr^2, 0)));
    end
    ed = idr - idm; eq = iqr - iqm;
    pf = stage == 2 && pm >= 1 && pm <= 3;
    udh = [0; 0];
    if kd12 > 0                                   % d-q resonant term at 12 we (11th/13th harmonics)
        thh = 12*p*wm*Ts; ph = lead*thh; wh = (2/Ts)*sin(thh/2);
        if pf, udh = cos(ph)*RDa - sin(ph)*wh*RDb; end
        an = RDa + Ts*(kd12*[ed; eq] - wc*2*RDa - wh^2*RDb);
        if pf, RDb = RDb + Ts*an; RDa = an; else, RDa = [0; 0]; RDb = [0; 0]; end
    end
    ud0 = kpdq*ed + xd - we*Lqc*iqm + udh(1); uq0 = kpdq*eq + xq + we*(Ldc*idm + psic) + udh(2);
    zres = 0.1; udqmax = umax*sqrt(1 - zres^2);                 % z-plane voltage reserve
    mg = hypot(ud0, uq0); sc = min(1, udqmax/max(mg, 1e-9)); ud = ud0*sc; uq = uq0*sc;
    if fw > 0.5, dfw = min(max(dfw + Ts*kfw*(0.95*udqmax - mg), min(idmin - idr0, 0)), 0); end
    Tt = kpdq/kidq; xd = xd + Ts*kidq*ed + (ud - ud0)*Ts/Tt; xq = xq + Ts*kidq*eq + (uq - uq0)*Ts/Tt;
    izr = complex(0, 0);
    if pf
        iabr = (idr + 1i*iqr)*exp(1i*th);
        izr = zref_post(iabr, pk, pm, thv)*min(max((sidx - dn)/max(ramp*FS, 1), 0), 1);
    end
    ez = [real(izr); imag(izr)] - mv(3:4);
    uhr = [0; 0];
    for j = 1:2                                   % z resonant terms at 5 we and 7 we (prewarped, phase lead)
        if kh(j) > 0
            thh = hz(j)*p*wm*Ts; ph = lead*thh;
            uhr = uhr + cos(ph)*RHa(:, j) - sin(ph)*(2/Ts)*sin(thh/2)*RHb(:, j);
        end
    end
    uz0 = kpz*ez + xz; if pf, uz0 = uz0 + ra + uhr; end
    rem = sqrt(max(umax^2 - (ud^2 + uq^2), 0)); if sc < 1, rem = umax*zres; end
    scz = min(1, rem/max(hypot(uz0(1), uz0(2)), 1e-9));
    uz = uz0*scz; uzP = uz;
    Ttz = kpz/kiz; xz = xz + Ts*kiz*ez + (uz - uz0)*Ts/Ttz;
    wr = p*wm; ran = ra + Ts*(kr*ez - wc*2*ra - wr^2*rb); rb = rb + Ts*ran;
    if pf, ra = ran; else, ra = [0; 0]; rb = [0; 0]; end
    for j = 1:2
        if kh(j) > 0
            wh = (2/Ts)*sin(hz(j)*p*wm*Ts/2);
            an = RHa(:, j) + Ts*(kh(j)*ez - wc*2*RHa(:, j) - wh^2*RHb(:, j));
            if pf, RHb(:, j) = RHb(:, j) + Ts*an; RHa(:, j) = an; else, RHa(:, j) = 0; RHb(:, j) = 0; end
        end
    end
    ua = ud*cs - uq*sn; ub = ud*sn + uq*cs;
    dN = min(max(0.5 + (T.'*[ua; ub; uz; 0; 0])/Vdc, 0), 1);
    sidx = sidx + 1;
end
k = k + 1;
if mod(k, nctrl) == 0, dutyOut = dN; else, dutyOut = dA; end
offOut = offN; meas = measS; uzc = uzS;
info = [stage; dsw; dn; pk; flg; pm];
end

function off = legs_off(kk, md)
off = zeros(6,1);
if md == 3
    if kk <= 3, off(1:3) = 1; else, off(4:6) = 1; end
elseif md == 4
    off(:) = 1;
else
    off(kk) = 1;
end
end

function x = fvec(zh, uh, a0, N, method, Rsn, Lzn, FS)
zz = zh(a0 + 1:a0 + N);
if method == 2
    x = mean(zz);
else
    x = Rsn*mean(zz) + Lzn*(zz(end) - zz(1))/(N/FS) - mean(uh(a0 + 1:a0 + N));
end
end

function [sw, r] = nearest_ref(x, REF)
d = angle(exp(1i*(angle(x) - REF)));
[r, j] = min(abs(d)); sw = j;
end

function iz = zref_post(iab, k, md, thv)
if md == 3
    if k <= 3, iz = -conj(iab); else, iz = conj(iab); end
    return
end
u = exp(1i*5*thv(k)); a = iab*exp(-1i*thv(k));
if md == 1, iz = -real(a)*u; else, iz = -a*u; end
end
