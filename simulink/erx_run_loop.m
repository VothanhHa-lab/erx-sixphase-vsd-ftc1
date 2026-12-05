function [meas, uzc, Te, wmL] = erx_run_loop(C)
%ERX_RUN_LOOP  Same block functions executed in a MATLAB loop (no Simulink); used for checking.
clear erx_plant erx_controller
dt = C.dt; N = round(C.Tstop/dt);
vph = zeros(6,1); M = zeros(6, ceil(N/10)); U = zeros(2, ceil(N/10)); Te = zeros(1, ceil(N/10)); wmL = Te; j = 0;
for n = 0:N-1
    t = n*dt;
    [i6, th, we, te, wm] = erx_plant(t, vph, C.Pp);
    [duty, m6, uz] = erx_controller(t, i6, th, we, wm, C.Pc, C.NZ);
    if mod(n, 10) == 0, j = j + 1; M(:, j) = m6; U(:, j) = uz; Te(j) = te; wmL(j) = wm; end
    vph = erx_inverter(t, duty, i6, C.Pinv);
end
meas = M(:, C.npre+1:j).'; uzc = U(:, C.npre+1:j).'; Te = Te(C.npre+1:j); wmL = wmL(C.npre+1:j);
end
