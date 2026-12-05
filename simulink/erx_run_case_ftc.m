function R = erx_run_case_ftc(C, use_simulink, mdl)
%ERX_RUN_CASE_FTC  Run one fault-tolerant case in Simulink (default) or in the equivalent loop.
if nargin < 2, use_simulink = true; end
if nargin < 3, mdl = 'erx_sixphase_ftc'; end
if ~use_simulink, R = erx_run_loop_ftc(C); return; end
erx_set_workspace_ftc(C);
clear erx_power_plant erx_controller_ftc
out = sim(mdl, 'ReturnWorkspaceOutputs', 'on');
g = @(n, c) orient(squeeze(out.get(n)), c);
R.meas = g('meas_log', 6); R.i6 = g('i6_log', 6); R.info = g('info_log', 6);
R.Te = squeeze(out.get('Te_log')); R.Te = R.Te(:); R.wm = squeeze(out.get('wm_log')); R.wm = R.wm(:);
n = min([size(R.i6,1) numel(R.Te)]); R.i6 = R.i6(1:n,:); R.Te = R.Te(1:n); R.wm = R.wm(1:n); R.info = R.info(1:n,:); R.meas = R.meas(1:n,:);
end

function X = orient(X, c)
if size(X,1) == c && size(X,2) ~= c, X = X.'; end
end
