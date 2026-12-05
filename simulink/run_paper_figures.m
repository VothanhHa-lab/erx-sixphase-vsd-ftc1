%RUN_PAPER_FIGURES  Redraws the two main simulation figures of the paper with this kit.
%   fig_fault_demo_matlab.png : open switch without fault-tolerant action (paper figure 6)
%   fig_ftc_matlab.png        : diagnosis-triggered fault-tolerant operation (paper figure of section 6)
% Uses Simulink if it is installed, otherwise the equivalent MATLAB loop (about 10 min in total).
% The data are also saved in fig_fault_demo_matlab.mat and fig_ftc_matlab.mat.
use_sl = exist('sim', 'file') == 2 || exist('sim', 'builtin') == 5;
erx_fig_fault_demo(use_sl);
erx_fig_ftc(use_sl);
