function build_erx_model(mdl)
%BUILD_ERX_MODEL  Create the Simulink model (MATLAB R2024a, no Simscape needed) of the paper:
% six-phase IPMSM (VSD) + two three-leg inverters with open-switch faults + PI-GA control.
% The diagnosis (detector, current centroid, fault-voltage vector) is applied to the logged
% signals by erx_locate.m, exactly as in the paper.     >> build_erx_model
if nargin < 1, mdl = 'erx_sixphase_fault'; end
here = fileparts(mfilename('fullpath'));
if bdIsLoaded(mdl), close_system(mdl, 0); end
f = fullfile(here, [mdl '.slx']);
if exist(f, 'file'), delete(f); end
new_system(mdl);
set_param(mdl, 'Solver', 'FixedStepDiscrete', 'FixedStep', 'dt', 'StopTime', 'Tstop', ...
    'SaveTime', 'off', 'SaveOutput', 'off', 'SaveState', 'off', 'ReturnWorkspaceOutputs', 'on', ...
    'AlgebraicLoopMsg', 'error');
add_block('simulink/Sources/Digital Clock', [mdl '/Clock'], 'Position', [30 30 70 60], 'SampleTime', 'dt');
cn = {'Pp','Pinv','Pc','NZ'};
for k = 1:numel(cn)
    add_block('simulink/Sources/Constant', [mdl '/' cn{k}], 'Position', [30 80+60*k 90 110+60*k], ...
        'Value', cn{k}, 'SampleTime', 'inf');
end
mfun(mdl, here, 'IPMSM_6phase_VSD', 'erx_plant.m',      [560 60 720 220]);
mfun(mdl, here, 'Controller_PI_GA', 'erx_controller.m', [200 260 360 440]);
mfun(mdl, here, 'Inverter_OpenSwitch', 'erx_inverter.m', [420 260 560 400]);
add_block('simulink/Discrete/Unit Delay', [mdl '/vph_delay'], 'Position', [600 300 640 340], ...
    'InitialCondition', 'zeros(6,1)', 'SampleTime', 'dt');
logs = {'log_meas','meas_log'; 'log_uzc','uzc_log'; 'log_Te','Te_log'; 'log_wm','wm_log'; 'log_i6','i6_log'};
for k = 1:size(logs,1)
    add_block('simulink/Sinks/To Workspace', [mdl '/' logs{k,1}], 'Position', [820 20+60*k 900 45+60*k], ...
        'VariableName', logs{k,2}, 'SaveFormat', 'Array', 'Decimation', '10', 'MaxDataPoints', 'inf', 'SampleTime', '-1');
end
add_block('simulink/Sinks/Scope', [mdl '/Scope_i6'], 'Position', [960 80 1000 120]);
add_block('simulink/Sinks/Scope', [mdl '/Scope_Te'], 'Position', [960 160 1000 200]);
% plant(t, vph, Pp) -> [i6, th, we, Te, wm]
ln(mdl, 'Clock/1', 'IPMSM_6phase_VSD/1'); ln(mdl, 'vph_delay/1', 'IPMSM_6phase_VSD/2'); ln(mdl, 'Pp/1', 'IPMSM_6phase_VSD/3');
% controller(t, i6, th, we, wm, Pc, NZ) -> [duty, meas, uzc]
ln(mdl, 'Clock/1', 'Controller_PI_GA/1'); ln(mdl, 'IPMSM_6phase_VSD/1', 'Controller_PI_GA/2');
ln(mdl, 'IPMSM_6phase_VSD/2', 'Controller_PI_GA/3'); ln(mdl, 'IPMSM_6phase_VSD/3', 'Controller_PI_GA/4');
ln(mdl, 'IPMSM_6phase_VSD/5', 'Controller_PI_GA/5'); ln(mdl, 'Pc/1', 'Controller_PI_GA/6'); ln(mdl, 'NZ/1', 'Controller_PI_GA/7');
% inverter(t, duty, i6, Pinv) -> vph
ln(mdl, 'Clock/1', 'Inverter_OpenSwitch/1'); ln(mdl, 'Controller_PI_GA/1', 'Inverter_OpenSwitch/2');
ln(mdl, 'IPMSM_6phase_VSD/1', 'Inverter_OpenSwitch/3'); ln(mdl, 'Pinv/1', 'Inverter_OpenSwitch/4');
ln(mdl, 'Inverter_OpenSwitch/1', 'vph_delay/1');
% logging
ln(mdl, 'Controller_PI_GA/2', 'log_meas/1'); ln(mdl, 'Controller_PI_GA/3', 'log_uzc/1');
ln(mdl, 'IPMSM_6phase_VSD/4', 'log_Te/1');   ln(mdl, 'IPMSM_6phase_VSD/5', 'log_wm/1');
ln(mdl, 'IPMSM_6phase_VSD/1', 'log_i6/1');   ln(mdl, 'IPMSM_6phase_VSD/1', 'Scope_i6/1');
ln(mdl, 'IPMSM_6phase_VSD/4', 'Scope_Te/1');
try
    add_block('built-in/Note', [mdl '/Note'], 'Position', [200 480 900 520]);
    set_param([mdl '/Note'], 'Text', sprintf(['Six-phase IPMSM open-switch fault model (ERX paper). Set workspace variables with\n' ...
        'C = erx_case_params(rpm, load, fault_id, noise, seed); erx_set_workspace(C); then Run. fault_id 1..12 = AU AL BU BL CU CL XU XL YU YL ZU ZL']));
catch
end
save_system(mdl, f);
fprintf('Created %s\n', f);
end

function mfun(mdl, here, name, file, pos)
b = [mdl '/' name];
add_block('simulink/User-Defined Functions/MATLAB Function', b, 'Position', pos);
code = fileread(fullfile(here, file));
ok = false;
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
