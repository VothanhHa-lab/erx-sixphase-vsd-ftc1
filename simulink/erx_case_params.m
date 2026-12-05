function C = erx_case_params(rpm, load, fault_id, noise, seed, opt)
%ERX_CASE_PARAMS  Parameter vectors for one simulation case (same model as the paper).
% opt fields (optional): gains 'GA'|'CONV', spread (0.05), gain_spread (0.005), th0 (random if NaN),
%   t_pre (0.010), t_fault (0.010 after t_pre), t_run (0.035), fem (false = JMAG plant; true = provisional plant), harm (false), td_xyz (0), fault2 (0)
if nargin < 6, opt = struct(); end
d = struct('gains','GA','spread',0.05,'gain_spread',0.005,'th0',NaN,'t_pre',0.010,'t_fault',0.010, ...
           't_run',0.035,'fem',false,'harm',false,'td_xyz',0,'fault2',0);
fn = fieldnames(d);
for k = 1:numel(fn), if ~isfield(opt, fn{k}), opt.(fn{k}) = d.(fn{k}); end, end
rand('state', seed); randn('state', seed + 1);       % reproducible in MATLAB and Octave
p = 4; dt = 5e-6; Vdc = 360; fsw = 10e3; td = 2e-6; Imax = sqrt(3)*320; dl = 40*pi/180;
Rs0 = 0.018; Ld0 = 0.512e-3; Lq0 = 0.652e-3; Lz0 = 0.30e-3; psi0 = 0.1352; J = 0.10; B = 0.005;   % psi, Ld0, Lq0 calibrated from JMAG (paper section 2.3)
Tmax = p*(psi0*Imax*cos(dl) + (Ld0 - Lq0)*(-Imax*sin(dl))*Imax*cos(dl));   % rated torque of the model, 314.3 N m
psic = psi0; Ldc = Ld0; Lqc = Lq0; psip = psi0; Ldp = Ld0; Lqp = Lq0;
if opt.fem, psip = 0.1169; Ldp = 0.45e-3; Lqp = 0.65e-3; end   % provisional (pre-calibration) plant parameters
sp = @() 1 + opt.spread*(2*rand - 1);
Rs = Rs0*sp(); Ld = Ldp*sp(); Lq = Lqp*sp(); Lz = Lz0*sp();
g = 1 + opt.gain_spread*(2*rand(6,1) - 1);
if isnan(opt.th0), th0 = 2*pi*rand; else, th0 = opt.th0; end
if strcmpi(opt.gains, 'GA'), G = [4.262 7230 1.399 2947 20.56 1933];
else, G = [1.728 56.55 0.9425 56.55 6.283 98.7]; end
wm = rpm*2*pi/60; we = p*wm; TL = load*Tmax;
a = p*(Lqc - Ldc)*sin(dl)*cos(dl); b = p*psic*cos(dl);
Is = (-b + sqrt(b*b + 4*a*TL))/(2*a);
id0 = -Is*sin(dl); iq0 = Is*cos(dl);
xd0 = Rs*id0 + we*(Lqc - Lq)*iq0;
xq0 = Rs*iq0 + we*(Ld*id0 + psip - Ldc*id0 - psic);
xw0 = TL + B*wm;
hm = [0 0 0 0]; hp = [0 0 0 0];
if opt.harm, hm = [0.117 0.118 0.133 0.094]; hp = 2*pi*rand(1,4); end
C.Pp = [p Rs Ld Lq Lz psip J B TL dt th0 wm id0 iq0 hm hp];
C.Pinv = [Vdc td fsw dt fault_id opt.t_pre + opt.t_fault opt.fault2 opt.td_xyz];
C.Pc = [G Ldc Lqc psic p Vdc Tmax Imax dl wm xd0 xq0 xw0 dt 10 g.'];
C.Tstop = opt.t_pre + opt.t_run;
C.Nsamp = round(C.Tstop/(10*dt)) + 2;
C.NZ = noise*randn(6, C.Nsamp);
C.npre = round(opt.t_pre/(10*dt));        % control samples discarded (pre-roll)
C.rpm = rpm; C.load = load; C.fault = fault_id; C.noise = noise; C.dt = dt;
end
