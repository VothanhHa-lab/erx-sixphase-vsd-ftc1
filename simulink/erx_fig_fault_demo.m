function erx_fig_fault_demo(use_simulink)
%ERX_FIG_FAULT_DEMO  Redraws the figure of the open-switch fault without fault-tolerant action
% (figure 6 of the paper): open upper switch of phase A at 40 ms, 3000 rpm, 1 A sensor noise.
%   Left column : PI-GA at 0.6 of rated torque (set ABC currents, z currents, detection index, torque).
%   Right column: PI-GA and conventional PI at 0.05 of rated torque (i_z1, one-period mean z current,
%                 one-period mean z voltage command, torque).
% use_simulink (default: true if Simulink is installed) selects the Simulink model or the MATLAB loop.
% The random draws of MATLAB differ from those of the Python simulator, so the waveforms agree in
% shape and level with the paper, not sample by sample. The printed means are those quoted in the text
% (Python: 0.05 load, mean |z current| 1.3 A PI-GA / 5.2 A PI, mean |u_z*| 47 V / 12.6 V).
if nargin < 1, use_simulink = exist('sim', 'file') == 2 || exist('sim', 'builtin') == 5; end
if use_simulink && ~exist('erx_sixphase_fault.slx', 'file'), build_erx_model; end
gamma = 4.88; fs = 20e3; Nper = round(fs/(3000/60*4));       % one electrical period at 3000 rpm (100 samples)
T = erx_T();
run = @(load, gains) erx_run_case(erx_case_params(3000, load, 1, 1, 9, ...
    struct('gains', gains, 't_pre', 0.03, 't_fault', 0.04, 't_run', 0.08, 'th0', 0.7)), use_simulink);
S = struct();
cfg = {'GA06', 0.6, 'GA'; 'CV06', 0.6, 'CONV'; 'GA005', 0.05, 'GA'; 'CV005', 0.05, 'CONV'};
for k = 1:size(cfg, 1)
    [meas, uzc, Te] = run(cfg{k, 2}, cfg{k, 3});
    v = (T*meas.').'; z = v(:,3) + 1i*v(:,4);
    S.(cfg{k,1}) = struct('meas', meas, 'z', z, 'uz', uzc, 'Te', Te, 'J', erx_jz(z, 20));
end
t = (0:numel(S.GA06.Te)-1)/fs*1e3;
rm = @(x) abs(filter(ones(Nper,1)/Nper, 1, x));
post = t >= 45 & t < 80;
for k = 1:size(cfg, 1)
    s = S.(cfg{k,1}); mz = rm(s.z); mu = rm(s.uz);
    fprintf('%-6s load %.2f: z RMS %.1f A, mean |z| %.1f A, mean |u_z*| %.1f V, torque ripple %.1f N m\n', cfg{k,1}, cfg{k,2}, ...
        sqrt(mean(abs(s.z(post)).^2)), mean(mz(post)), mean(mu(post)), max(s.Te(post)) - min(s.Te(post)));
end
save('fig_fault_demo_matlab.mat', 'S', 't', 'gamma');
if exist('OCTAVE_VERSION', 'builtin') && isempty(available_graphics_toolkits())
    fprintf('no graphics toolkit: data saved in fig_fault_demo_matlab.mat, figure skipped\n'); return
end
cg = [0.12 0.37 0.66]; cc = [0.55 0.55 0.55];
f = figure('Units', 'centimeters', 'Position', [2 2 18 19]);
a = subplot(4,2,1); plot(t, S.GA06.meas(:,1:3)); ylabel('set ABC (A)'); title('PI-GA, 0.6 of rated torque'); legend('i_a','i_b','i_c'); grid on
a(2) = subplot(4,2,3); plot(t, real(S.GA06.z), t, imag(S.GA06.z)); ylabel('z current (A)'); legend('i_{z1}','i_{z2}'); grid on
a(3) = subplot(4,2,5); plot(t, S.GA06.J, 'k', t, gamma*ones(size(t)), 'r--'); ylabel('J_z (A)'); legend('J_z','\gamma'); grid on
a(4) = subplot(4,2,7); plot(t, S.CV06.Te, 'Color', cc); hold on; plot(t, S.GA06.Te, 'Color', cg);
ylabel('T_e (N m)'); xlabel('time (ms)'); legend('conventional PI','PI-GA'); grid on
a(5) = subplot(4,2,2); plot(t, real(S.CV005.z), 'Color', cc); hold on; plot(t, real(S.GA005.z), 'Color', cg);
ylabel('i_{z1} (A)'); title('both controllers, 0.05 of rated torque'); grid on
a(6) = subplot(4,2,4); plot(t, rm(S.CV005.z), 'Color', cc); hold on; plot(t, rm(S.GA005.z), 'Color', cg);
ylabel('|mean i_z| (A)'); legend('conventional PI','PI-GA'); grid on
a(7) = subplot(4,2,6); plot(t, rm(S.CV005.uz), 'Color', cc); hold on; plot(t, rm(S.GA005.uz), 'Color', cg);
ylabel('|mean u_z^*| (V)'); grid on
a(8) = subplot(4,2,8); plot(t, S.CV005.Te, 'Color', cc); hold on; plot(t, S.GA005.Te, 'Color', cg);
ylabel('T_e (N m)'); xlabel('time (ms)'); grid on
for k = 1:8, axes(a(k)); hold on; yl = ylim; plot([40 40], yl, ':', 'Color', [0.4 0.4 0.4]); xlim([0 80]); end
print(f, '-dpng', '-r200', 'fig_fault_demo_matlab.png');
fprintf('saved fig_fault_demo_matlab.png\n');
end
