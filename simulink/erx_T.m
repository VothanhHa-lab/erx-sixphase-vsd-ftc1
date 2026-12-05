function T = erx_T()
%ERX_T  Power-invariant VSD matrix of the asymmetrical six-phase machine (rows: a b z1 z2 o1 o2).
th = [0 -120 120 30 -90 150]*pi/180;
T = sqrt(1/3)*[cos(th); sin(th); cos(5*th); sin(5*th); [1 1 1 0 0 0]; [0 0 0 1 1 1]];
end
