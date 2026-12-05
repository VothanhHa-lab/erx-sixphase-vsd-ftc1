function erx_fig_ftc(use_simulink, fault_id, seed)
%ERX_FIG_FTC  Redraws the figure of the diagnosis-triggered fault-tolerant operation of the paper.
%   (a) torque (1 ms mean) and (b) 2 ms running maximum of the phase currents at 2500 rpm and 0.75 of
%       rated torque with the speed held by a dynamometer (scenario B), dotted lines at the decisions;
%   (c) torque at 1500 rpm and 0.4 of rated torque with speed control (scenario A).
% Four methods are run on the same case: no FTC, FTC with ideal diagnosis, FTC triggered by the
% current centroid (C) and FTC triggered by the fault-voltage vector (V).
% fault_id: 1 = A_U (default), ..., 12 = Z_L. seed: random draws (rotor angle, parameter spread, noise).
% The paper shows the case of each scenario in which V decides earliest relative to C (Python random
% draws), so the decision times printed here differ from the caption, while the behaviour is the same.
if nargin < 1, use_simulink = exist('sim', 'file') == 2 || exist('sim', 'builtin') == 5; end
if nargin < 2, fault_id = 1; end
if nargin < 3, seed = 3150; end
if use_simulink && ~exist('erx_sixphase_ftc.slx', 'file'), build_erx_ftc_model; end
fs = 20e3; sf = round((0.08 + 0.010)*fs);                  % fault sample (pre-roll 80 ms + 10 ms)
meth = {'none', 'ideal', 'C', 'V'}; lab = {'no FTC', 'FTC, ideal diagnosis', 'FTC, triggered by C', 'FTC, triggered by V'};
col = {[0.55 0.55 0.55], [0 0 0], [0.12 0.47 0.71], [0.84 0.15 0.16]}; sty = {'--', '-', '-', '-'};
sc = struct('B', struct('rpm', 2500, 'load', 0.75, 'free', false), 'A', struct('rpm', 1500, 'load', 0.4, 'free', true));
D = struct();
for s = {'B', 'A'}
    p = sc.(s{1});
    for m = 1:4
        o = struct('method', meth{m}, 'mode', 'ML', 'speed_free', p.free);
        R = erx_run_case_ftc(erx_case_params_ftc(p.rpm, p.load, fault_id, 1, seed, o), use_simulink);
        D.(s{1}){m} = R;
        dn = R.info(end, 3);
        if m >= 3
            fprintf('scenario %s, %s: decision after %.2f ms, switch %d, isolated leg %d\n', s{1}, meth{m}, (dn - sf)/fs*1e3, R.info(end,2), R.info(end,4));
        end
    end
end
save('fig_ftc_matlab.mat', 'D', 'sf', 'fs');
if exist('OCTAVE_VERSION', 'builtin') && isempty(available_graphics_toolkits())
    fprintf('no graphics toolkit: data saved in fig_ftc_matlab.mat, figure skipped\n'); return
end
ker = ones(20,1)/20;
f = figure('Units', 'centimeters', 'Position', [2 2 19 7]);
for m = 1:4
    R = D.B{m}; n = numel(R.Te); tt = ((1:n)' - sf)/fs*1e3; k = (sf-200):min(sf+900, n);
    tm = conv(R.Te, ker, 'same'); subplot(1,3,1); plot(tt(k), tm(k), sty{m}, 'Color', col{m}); hold on
    ii = max(abs(R.i6), [], 2)/320; env = zeros(n,1);
    for j = 1:n, env(j) = max(ii(max(j-40,1):j)); end
    subplot(1,3,2); plot(tt(k), env(k), sty{m}, 'Color', col{m}); hold on
    if m >= 2
        d = (R.info(end,3) - sf)/fs*1e3; plot([d d], [0 1.8], ':', 'Color', col{m});
    end
    R = D.A{m}; n = numel(R.Te); tt = ((1:n)' - sf)/fs*1e3; k = (sf-200):min(sf+2390, n);
    tm = conv(R.Te, ker, 'same'); subplot(1,3,3); plot(tt(k), tm(k), sty{m}, 'Color', col{m}); hold on
end
subplot(1,3,1); xlabel('time after fault (ms)'); ylabel('torque, 1 ms mean (N m)'); title('(a) 2500 rpm, 0.75 load, dynamometer'); legend(lab, 'Location', 'southwest'); grid on
subplot(1,3,2); plot(xlim, [1 1], 'k:'); xlabel('time after fault (ms)'); ylabel('peak phase current, 2 ms max (pu)'); title('(b) same case, dotted lines: decision'); grid on
subplot(1,3,3); xlabel('time after fault (ms)'); ylabel('torque, 1 ms mean (N m)'); title('(c) 1500 rpm, 0.4 load, speed control'); grid on
print(f, '-dpng', '-r200', 'fig_ftc_matlab.png');
fprintf('saved fig_ftc_matlab.png and fig_ftc_matlab.mat\n');
end
