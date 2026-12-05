function build_erx_ftc_model(mdl)
%BUILD_ERX_FTC_MODEL  Create the Simulink model (R2024a, no Simscape) of the diagnosis-triggered
% fault-tolerant drive: power stage + six-phase IPMSM block, controller with on-line diagnosis and
% reconfiguration, unit delays for the duty and gate-off commands.   >> build_erx_ftc_model
if nargin < 1, mdl = 'erx_sixphase_ftc'; end
here = fileparts(mfilename('fullpath'));
if bdIsLoaded(mdl), close_system(mdl, 0); end
f = fullfile(here, [mdl '.slx']); if exist(f, 'file'), delete(f); end
new_system(mdl);
set_param(mdl, 'Solver', 'FixedStepDiscrete', 'FixedStep', 'dt', 'StopTime', 'Tstop', ...
    'SaveTime', 'off', 'SaveOutput', 'off', 'SaveState', 'off', 'ReturnWorkspaceOutputs', 'on', 'AlgebraicLoopMsg', 'error');
add_block('simulink/Sources/Digital Clock', [mdl '/Clock'], 'Position', [30 30 70 60], 'SampleTime', 'dt');
cn = {'Pp','Pc','NZ'};
for k = 1:numel(cn)
    add_block('simulink/Sources/Constant', [mdl '/' cn{k}], 'Position', [30 80+60*k 90 110+60*k], 'Value', cn{k}, 'SampleTime', 'inf');
end
mfun(mdl, here, 'PowerStage_IPMSM6', 'erx_power_plant.m', [560 60 720 240]);
mfun(mdl, here, 'Controller_Diag_FTC', 'erx_controller_ftc.m', [200 280 380 480]);
add_block('simulink/Discrete/Unit Delay', [mdl '/duty_delay'], 'Position', [440 300 480 340], 'InitialCondition', '0.5*ones(6,1)', 'SampleTime', 'dt');
add_block('simulink/Discrete/Unit Delay', [mdl '/off_delay'], 'Position', [440 360 480 400], 'InitialCondition', 'zeros(6,1)', 'SampleTime', 'dt');
logs = {'log_meas','meas_log'; 'log_Te','Te_log'; 'log_wm','wm_log'; 'log_i6','i6_log'; 'log_info','info_log'};
for k = 1:size(logs,1)
    add_block('simulink/Sinks/To Workspace', [mdl '/' logs{k,1}], 'Position', [820 20+60*k 900 45+60*k], ...
        'VariableName', logs{k,2}, 'SaveFormat', 'Array', 'Decimation', '10', 'MaxDataPoints', 'inf', 'SampleTime', '-1');
end
add_block('simulink/Sinks/Scope', [mdl '/Scope_i6'], 'Position', [960 80 1000 120]);
add_block('simulink/Sinks/Scope', [mdl '/Scope_Te'], 'Position', [960 160 1000 200]);
add_block('simulink/Sinks/Terminator', [mdl '/Term_uz'], 'Position', [440 440 460 460]);
% power(t, duty, off, Pp) -> [i6, th, we, Te, wm]
ln(mdl, 'Clock/1', 'PowerStage_IPMSM6/1'); ln(mdl, 'duty_delay/1', 'PowerStage_IPMSM6/2');
ln(mdl, 'off_delay/1', 'PowerStage_IPMSM6/3'); ln(mdl, 'Pp/1', 'PowerStage_IPMSM6/4');
% controller(t, i6, th, we, wm, Pc, NZ) -> [duty, off, meas, uzc, info]
ln(mdl, 'Clock/1', 'Controller_Diag_FTC/1');
for j = 1:4, ln(mdl, sprintf('PowerStage_IPMSM6/%d', j + (j > 3)), sprintf('Controller_Diag_FTC/%d', j + 1)); end
ln(mdl, 'Pc/1', 'Controller_Diag_FTC/6'); ln(mdl, 'NZ/1', 'Controller_Diag_FTC/7');
ln(mdl, 'Controller_Diag_FTC/1', 'duty_delay/1'); ln(mdl, 'Controller_Diag_FTC/2', 'off_delay/1');
ln(mdl, 'Controller_Diag_FTC/3', 'log_meas/1'); ln(mdl, 'Controller_Diag_FTC/4', 'Term_uz/1');
ln(mdl, 'Controller_Diag_FTC/5', 'log_info/1');
ln(mdl, 'PowerStage_IPMSM6/4', 'log_Te/1'); ln(mdl, 'PowerStage_IPMSM6/5', 'log_wm/1');
ln(mdl, 'PowerStage_IPMSM6/1', 'log_i6/1'); ln(mdl, 'PowerStage_IPMSM6/1', 'Scope_i6/1'); ln(mdl, 'PowerStage_IPMSM6/4', 'Scope_Te/1');
try
    add_block('built-in/Note', [mdl '/Note'], 'Position', [200 520 900 560]);
    set_param([mdl '/Note'], 'Text', sprintf(['Diagnosis-triggered fault-tolerant six-phase IPMSM drive (ERX paper, 360 V + FW).\n' ...
        'C = erx_case_params_ftc(rpm, load, fault_id, noise, seed, struct(''method'',''V'',''mode'',''ML'')); erx_set_workspace_ftc(C); then Run.']));
catch
end
save_system(mdl, f); fprintf('Created %s\n', f);
end

function mfun(mdl, here, name, file, pos)
b = [mdl '/' name];
add_block('simulink/User-Defined Functions/MATLAB Function', b, 'Position', pos);
code = fileread(fullfile(here, file)); ok = false;
try
    cfg = get_param(b, 'MATLABFunctionConfiguration'); cfg.FunctionScript = code; ok = true;
catch
end
if ~ok
    rt = sfroot; ch = rt.find('-isa', 'Stateflow.EMChart', 'Path', b); ch.Script = code;
end
end

function ln(mdl, src, dst)
add_line(mdl, src, dst, 'autorouting', 'smart');
end
