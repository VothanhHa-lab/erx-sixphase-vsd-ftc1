function [meas, uzc, Te, wm] = erx_run_case(C, use_simulink, mdl)
%ERX_RUN_CASE  Run one case in Simulink (default) or in the equivalent MATLAB loop.
if nargin < 2, use_simulink = true; end
if nargin < 3, mdl = 'erx_sixphase_fault'; end
if use_simulink
    erx_set_workspace(C);
    out = sim(mdl, 'ReturnWorkspaceOutputs', 'on');
    M = squeeze(out.get('meas_log')); U = squeeze(out.get('uzc_log'));
    Tq = squeeze(out.get('Te_log')); W = squeeze(out.get('wm_log'));
    if size(M,1) == 6 && size(M,2) ~= 6, M = M.'; end
    if size(U,1) == 2 && size(U,2) ~= 2, U = U.'; end
    meas = M(C.npre+1:end, :); uzc = U(C.npre+1:end, 1) + 1i*U(C.npre+1:end, 2);
    Te = Tq(C.npre+1:end); wm = W(C.npre+1:end);
else
    [meas, U, Te, wm] = erx_run_loop(C); uzc = U(:,1) + 1i*U(:,2);
end
n = round(0.035/(10*C.dt));                       % 700 samples after the pre-roll (35 ms)
if C.Tstop - 0.010 > 0.035 + 1e-9, n = size(meas,1); end
meas = meas(1:min(n,end), :); uzc = uzc(1:min(n,end)); Te = Te(1:min(n,end)); wm = wm(1:min(n,end));
end
