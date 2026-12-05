function [i6, th, we, Te, wm] = erx_plant(t, vph, Pp)
%ERX_PLANT  Six-phase IPMSM in VSD coordinates (d-q + z planes) with mechanics.
% vph : phase voltages applied during the previous step (6x1, after common-mode removal)
% Pp  : [p Rs Ld Lq Lz psi J B TL dt th0 wm0 id0 iq0 h5 h7 h11 h13 ph5 ph7 ph11 ph13]
persistent idq iz wmS thS
p = Pp(1); Rs = Pp(2); Ld = Pp(3); Lq = Pp(4); Lz = Pp(5); psi = Pp(6);
J = Pp(7); B = Pp(8); TL = Pp(9); dt = Pp(10);
thv = [0 -120 120 30 -90 150]*pi/180;
T = sqrt(1/3)*[cos(thv); sin(thv); cos(5*thv); sin(5*thv); [1 1 1 0 0 0]; [0 0 0 1 1 1]];
if isempty(idq) || t < 0.5*dt
    idq = [Pp(13); Pp(14)]; iz = [0; 0]; wmS = Pp(12); thS = Pp(11);
else
    weS = p*wmS; cs = cos(thS); sn = sin(thS);
    u = T*vph(:);
    hs = [5 7 11 13];
    if any(Pp(15:18) ~= 0)
        E1 = weS*psi/sqrt(3); eh = zeros(6,1);
        for k = 1:4
            eh = eh + Pp(14+k)*E1*cos(hs(k)*(thS - thv(:)) + Pp(18+k));
        end
        u = u - T*eh;
    end
    ud = u(1)*cs + u(2)*sn;  uq = -u(1)*sn + u(2)*cs;
    did = (ud - Rs*idq(1) + weS*Lq*idq(2))/Ld;
    diq = (uq - Rs*idq(2) - weS*(Ld*idq(1) + psi))/Lq;
    diz = (u(3:4) - Rs*iz)/Lz;
    TeS = p*(psi*idq(2) + (Ld - Lq)*idq(1)*idq(2));
    idq = idq + dt*[did; diq];
    iz = iz + dt*diz;
    wmS = wmS + dt*(TeS - TL - B*wmS)/J;
    thS = thS + dt*p*wmS;   % uses updated speed, as the Python reference (we updated before th)
end
cs = cos(thS); sn = sin(thS);
iab = [idq(1)*cs - idq(2)*sn; idq(1)*sn + idq(2)*cs];
i6 = T.'*[iab; iz; 0; 0];
th = thS; wm = wmS; we = p*wmS;
Te = p*(psi*idq(2) + (Ld - Lq)*idq(1)*idq(2));
end
