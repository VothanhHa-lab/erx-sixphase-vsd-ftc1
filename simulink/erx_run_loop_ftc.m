function R = erx_run_loop_ftc(C)
%ERX_RUN_LOOP_FTC  The two block functions of erx_sixphase_ftc.slx executed in a MATLAB loop
% (no Simulink; also runs in Octave).  Logged at 20 kHz from t = 0.
clear erx_power_plant erx_controller_ftc
dt = C.dt; N = round(C.Tstop/dt); M = ceil(N/10);
R.i6 = zeros(M, 6); R.Te = zeros(M, 1); R.wm = zeros(M, 1); R.meas = zeros(M, 6); R.info = zeros(M, 6);
duty = 0.5*ones(6,1); off = zeros(6,1); j = 0;
for n = 0:N-1
    t = n*dt;
    [i6, th, we, te, wm] = erx_power_plant(t, duty, off, C.Pp);
    [duty, off, m6, ~, info] = erx_controller_ftc(t, i6, th, we, wm, C.Pc, C.NZ);
    if mod(n, 10) == 0
        j = j + 1; R.i6(j,:) = i6.'; R.Te(j) = te; R.wm(j) = wm; R.meas(j,:) = m6.'; R.info(j,:) = info.';
    end
end
R.i6 = R.i6(1:j,:); R.Te = R.Te(1:j); R.wm = R.wm(1:j); R.meas = R.meas(1:j,:); R.info = R.info(1:j,:);
end
