%COMPARE_FTC_WITH_PYTHON  Noise-free check of the fault-tolerant model against sim_ftc.py.
% Runs seven reference cases (main model; harmonic EMF + resonant terms; saturation; FE z-plane inductance) (in Simulink if available, else the MATLAB loop) and compares the
% torque trace, the decided switch, the decision sample and the isolated leg.
ref = jsondecode(fileread('python_ftc_reference.json')); E = ref.exact_cases;
useSL = exist('sim', 'file') == 2 || exist('sim', 'builtin') == 5;
if useSL && ~exist('erx_sixphase_ftc.slx', 'file'), build_erx_ftc_model; end
if useSL, load_system('erx_sixphase_ftc'); end
fprintf('%-28s %8s %8s %6s %12s\n', 'case', 'switch', 'sample', 'leg', 'max|dTe| Nm');
for i = 1:numel(E)
    if iscell(E), e = E{i}; else, e = E(i); end
    o = e.opt; o.spread = 0; o.gain_spread = 0; o.t_run = 0.03;
    if isfield(o, 'plaus') && o.plaus, o.plaus = true; end
    C = erx_case_params_ftc(e.rpm, e.load, e.fault, 0, 1, o);
    R = erx_run_case_ftc(C, useSL);
    n = min(numel(R.Te), numel(e.Te));
    isStop = isfield(o, 'plaus_action') && strcmpi(o.plaus_action, 'STOP') && e.flagged;
    if isStop
        % After a safe stop all twelve gates are off: the phase currents are near zero and the legs switch
        % between diode conduction and floating every few samples. This state is sensitive to round-off
        % (a 1e-12 A perturbation of the MATLAB model alone changes the torque by about 0.4 N m), so the
        % trace is compared exactly up to the stop and by its mean and RMS afterwards.
        ns = min(n, e.dec_n + 5);
        d = max(abs(R.Te(1:ns) - e.Te(1:ns)));
        a = R.Te(ns+1:n); b = e.Te(ns+1:n);
        fprintf('%-28s %3d/%-3d %4d/%-4d %2d/%-2d %12.3g   after stop: mean %.3f/%.3f, RMS %.3f/%.3f N m\n', ...
            sprintf('%d rpm %.2f %s %s', e.rpm, e.load, o.method, 'STOP'), R.info(end,2), e.dec_switch, ...
            R.info(end,3), e.dec_n, R.info(end,4), e.leg, d, mean(a), mean(b), sqrt(mean(a.^2)), sqrt(mean(b.^2)));
    else
        d = max(abs(R.Te(1:n) - e.Te(1:n)));
        fprintf('%-28s %3d/%-3d %4d/%-4d %2d/%-2d %12.3g\n', sprintf('%d rpm %.2f %s %s', e.rpm, e.load, o.method, o.mode), ...
            R.info(end,2), e.dec_switch, R.info(end,3), e.dec_n, R.info(end,4), e.leg, d);
    end
end
