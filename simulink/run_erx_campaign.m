%RUN_ERX_CAMPAIGN  Simulink campaign for the ERX paper (MATLAB R2024a, Simulink only).
%  1) builds erx_sixphase_fault.slx, 2) calibrates the detector threshold on healthy cases,
%  3) runs the test, off-grid, light-load and low-speed sets, 4) applies the detector and the two
%  training-free locators (erx_locate), 5) saves results and compares them with the Python results.
%  Settings:
if ~exist('use_simulink', 'var'), use_simulink = true; end  % false: same block functions in a MATLAB loop
if ~exist('per', 'var'),       per = 8;        end          % cases per class and point (paper: 8)
if ~exist('per_sweep', 'var'), per_sweep = 16; end          % light-load / low-speed sets (paper: 16)
mdl = 'erx_sixphase_fault';
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
cd(here); addpath(here);
if use_simulink && ~exist(fullfile(here, [mdl '.slx']), 'file'), build_erx_model(mdl); end
if use_simulink, load_system(mdl); end
TEST  = [1500 .6; 2500 .3; 2500 .9; 3000 .6];
VAL   = [1000 .3; 2000 .6];
GRID  = [kron([1000 1500 2000 2500 3000]', [1;1;1]) repmat([.3;.6;.9], 5, 1)];
TRAIN = GRID(~ismember(GRID, [TEST; VAL; 3000 .9], 'rows'), :);   % 3000 rpm/0.9 lies above the 360 V voltage limit
OFF   = [1750 .75; 2750 .75];
wins  = {200, 100, 50, 0};  wname = {'10ms','5ms','2.5ms','sync'};
seed  = 1000;  R = struct();  tic
% ---- 1. threshold from healthy training cases (1 A noise)
Jall = [];
for p = 1:size(TRAIN,1)
    for r = 1:per
        seed = seed + 1; C = erx_case_params(TRAIN(p,1), TRAIN(p,2), 0, 1.0, seed);
        [M, U] = erx_run_case(C, use_simulink, mdl);
        T6 = erx_T(); v = M*T6.'; J = erx_jz(v(:,3) + 1i*v(:,4), 20); Jall = [Jall; J(21:end)]; %#ok<AGROW>
    end
end
Jall = Jall(~isnan(Jall)); R.gamma = mean(Jall) + 6*std(Jall, 1); R.muJ = mean(Jall);
fprintf('threshold gamma = %.2f A (mu_J = %.2f A)   [%.0f s]\n', R.gamma, R.muJ, toc);
% ---- 2. evaluation sets
sets = {'test', TEST, per, 0.035, []; 'offgrid', OFF, per, 0.035, []; ...
        'light_3000_0.05', [3000 .05], per_sweep, 0.035, 'cal'; 'low_300_0.6', [300 .6], per_sweep, 0.120, 'cal'};
for s = 1:size(sets,1)
    name = sets{s,1}; pts = sets{s,2}; np = sets{s,3}; trun = sets{s,4};
    g = R.gamma; opt = struct('t_run', trun);
    if strcmp(sets{s,5}, 'cal')                          % own healthy calibration (as in the paper)
        Jc = [];
        for r = 1:np
            seed = seed + 1; C = erx_case_params(pts(1,1), pts(1,2), 0, 1.0, seed, opt);
            [M, U] = erx_run_case(C, use_simulink, mdl);
            v = M*erx_T().'; J = erx_jz(v(:,3) + 1i*v(:,4), 20); Jc = [Jc; J(21:end)]; %#ok<AGROW>
        end
        Jc = Jc(~isnan(Jc)); g = mean(Jc) + 6*std(Jc, 1);
    end
    rows = [];
    for p = 1:size(pts,1)
        for f = 0:12
            for r = 1:np
                seed = seed + 1; C = erx_case_params(pts(p,1), pts(p,2), f, 1.0, seed, opt);
                [M, U] = erx_run_case(C, use_simulink, mdl);
                row = [pts(p,1) pts(p,2) f];
                for w = 1:numel(wins)
                    L = erx_locate(M, U, g, wins{w}, pts(p,1));
                    ok = erx_correct(L, f);
                    row = [row L.n0 L.kC L.kV ok]; %#ok<AGROW>
                end
                rows = [rows; row]; %#ok<AGROW>
            end
        end
    end
    S = erx_summary(rows, wname); S.gamma = g; R.(strrep(strrep(name, '.', 'p'), '-', '_')) = S;
    fprintf('%-16s gamma %.2f  FA %d/%d  missed %d/%d  delay mean %.2f max %.2f ms\n', name, g, S.FA, S.Nh, S.miss, S.Nf, S.dmean, S.dmax);
    for w = 1:numel(wname)
        fprintf('    %-6s  C %6.1f %%   V %6.1f %%\n', wname{w}, S.(['accC_' strrep(wname{w}, '.', 'p')]), S.(['accV_' strrep(wname{w}, '.', 'p')]));
    end
    fprintf('    [%.0f s]\n', toc);
    dlmwrite(fullfile(here, ['simulink_' name '.csv']), rows, 'precision', 8);
end
R.use_simulink = use_simulink; R.matlab = version;
save(fullfile(here, 'simulink_results.mat'), 'R');
compare_with_python(R);
