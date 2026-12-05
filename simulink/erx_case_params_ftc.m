function C = erx_case_params_ftc(rpm, load, fault_id, noise, seed, opt)
%ERX_CASE_PARAMS_FTC  Parameters of one fault-tolerant-operation case (360 V, JMAG-calibrated parameters,
% extended inverter model), identical to sim_ftc.py of the paper.
% opt fields: method 'none'|'ideal'|'C'|'V', mode 'ML'|'MT'|'SS', Vdc (360), fw (true), gamma (4.884, JMAG-calibrated, 360 V),
%   t_pre (0.08), t_fault (0.010), t_run (0.12), speed_free (true), plaus (false), r_thr (6.14),
%   mnorm (0.0389 = 14.0 V / 360 V), plaus_action 'SS'|'STOP', force_leg (0 = located leg), fault2 (0),
%   spread (0.05), gain_spread (0.005), th0 (NaN = random), kr (1500), wc (5), ramp (2e-3),
%   harm ([0 0 0 0] = amplitudes of 5th 7th 11th 13th back-EMF; JMAG: [0.117 0.118 0.133 0.094]), harm_ph (NaN = random),
%   sat (false: first-order FE saturation), Lz (0.30e-3 plant and locator), zscale (1: scale of kpz, kiz),
%   res_h ([0 0]: resonant gains at 5we, 7we in z), res_dq (0: resonant gain at 12we in d-q), lead (1.5)
if nargin < 6, opt = struct(); end
d = struct('method','V','mode','ML','Vdc',360,'fw',true,'gamma',4.8843311,'t_pre',0.08,'t_fault',0.010, ...
    't_run',0.12,'speed_free',true,'plaus',false,'r_thr',6.1382283,'mnorm',0.038874882,'plaus_action','STOP', ...
    'force_leg',0,'fault2',0,'spread',0.05,'gain_spread',0.005,'th0',NaN,'kr',1500,'wc',5,'ramp',2e-3, ...
    'w_fast',2.5e-3,'m_fast',0.025,'kfw',300,'harm',[0 0 0 0],'harm_ph',NaN(1,4),'sat',false, ...
    'Lz',0.30e-3,'zscale',1,'res_h',[0 0],'res_dq',0,'lead',1.5);
fn = fieldnames(d);
for k = 1:numel(fn), if ~isfield(opt, fn{k}), opt.(fn{k}) = d.(fn{k}); end, end
rand('state', seed); randn('state', seed + 1);
p = 4; dt = 5e-6; fsw = 10e3; td = 2e-6; Imax = sqrt(3)*320; dl = 40*pi/180;
Rs0 = 0.018; Ld0 = 0.512e-3; Lq0 = 0.652e-3; Lz0 = opt.Lz; psi = 0.1352; J = 0.10; B = 0.005;   % psi, Ld0, Lq0 calibrated from JMAG (paper section 2.3)
Tmax = p*(psi*Imax*cos(dl) + (Ld0 - Lq0)*(-Imax*sin(dl))*Imax*cos(dl));   % rated torque of the model, 314.3 N m
sp = @() 1 + opt.spread*(2*rand - 1);
Rs = Rs0*sp(); Ld = Ld0*sp(); Lq = Lq0*sp(); Lz = Lz0*sp();
g = 1 + opt.gain_spread*(2*rand(6,1) - 1);
if isnan(opt.th0), th0 = 2*pi*rand; else, th0 = opt.th0; end
hph = opt.harm_ph; if any(isnan(hph)), hph = zeros(1,4); if any(opt.harm), hph = 2*pi*rand(1,4); end, end
G = [4.262 7230 1.399*opt.zscale 2947*opt.zscale 20.56 1933];
wm = rpm*2*pi/60; we = p*wm; TL = load*Tmax;
a = p*(Lq0 - Ld0)*sin(dl)*cos(dl); b = p*psi*cos(dl);
Is = (-b + sqrt(b*b + 4*a*TL))/(2*a); id0 = -Is*sin(dl); iq0 = Is*cos(dl);
xd0 = Rs*id0 + we*(Lq0 - Lq)*iq0; xq0 = Rs*iq0 + we*(Ld*id0 + psi - Ld0*id0 - psi);
xw0 = TL + B*wm;
methods = {'none','ideal','C','V'}; modes = {'ML','MT','SS','STOP'};
mi = find(strcmpi(methods, opt.method)) - 1; mo = find(strcmpi(modes, opt.mode));
pa = find(strcmpi(modes, opt.plaus_action));
tf = opt.t_pre + opt.t_fault;
C.Pp = [p Rs Ld Lq Lz psi J B TL dt th0 wm id0 iq0 opt.Vdc td fsw 1.0 2.0e-3 1.0 1.5e-3 ...
        fault_id tf opt.fault2 opt.t_pre double(opt.speed_free) opt.harm(:).' hph(:).' double(opt.sat)];
rthr = 0; if opt.plaus, rthr = opt.r_thr; end
C.Pc = [G Ld0 Lq0 psi p opt.Vdc Tmax Imax dl wm xd0 xq0 xw0 dt 10 g.' ...
        double(opt.fw) opt.kfw mi mo opt.gamma opt.t_pre tf fault_id opt.w_fast opt.m_fast rthr opt.mnorm pa ...
        opt.force_leg opt.kr opt.wc Rs0 Lz0 opt.ramp opt.res_h(:).' opt.res_dq opt.lead];
C.Tstop = opt.t_pre + opt.t_fault + opt.t_run;
C.Nsamp = round(C.Tstop/(10*dt)) + 2;
C.NZ = noise*randn(6, C.Nsamp);
C.rpm = rpm; C.load = load; C.fault = fault_id; C.noise = noise; C.dt = dt; C.TL = TL; C.Rs = Rs;
C.s_fault = round(tf/(10*dt)); C.opt = opt;
end
