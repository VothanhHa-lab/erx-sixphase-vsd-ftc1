function vph = erx_inverter(t, duty, i6, Pinv)
%ERX_INVERTER  Two three-leg bridges: switching function from 8 carrier sub-samples per step,
% averaged dead time, open-switch fault (diode-clamped leg), common-mode removal per set.
% Pinv: [Vdc td fsw dt fault_id t_fault fault2_id td_xyz]   fault_id 1..12 = AU AL BU BL CU CL XU XL YU YL ZU ZL
Vdc = Pinv(1); td = Pinv(2); fsw = Pinv(3); dt = Pinv(4);
fid = Pinv(5); tf = Pinv(6); fid2 = Pinv(7); tdx = Pinv(8);
Tc = 1/fsw;
sub = ((0:7) + 0.5)/8*dt;
cph = mod(t + sub, Tc)/Tc;
car = 1 - abs(2*cph - 1);
s = zeros(6,1);
for k = 1:6
    s(k) = mean(duty(k) > car);
end
tdk = td*ones(6,1); if tdx > 0, tdk(4:6) = tdx; end
vpole = s*Vdc - sign(i6(:)).*Vdc.*tdk*fsw;
if t >= tf - 1e-12
    vpole = force_leg(vpole, fid, i6, Vdc);
    vpole = force_leg(vpole, fid2, i6, Vdc);
end
vph = vpole;
vph(1:3) = vph(1:3) - mean(vph(1:3));
vph(4:6) = vph(4:6) - mean(vph(4:6));
end

function v = force_leg(v, fid, i6, Vdc)
if fid >= 1
    k = floor((fid - 1)/2) + 1;  upper = mod(fid - 1, 2) == 0;
    if upper && i6(k) > 0, v(k) = 0; end
    if ~upper && i6(k) < 0, v(k) = Vdc; end
end
end
