function erx_set_workspace_ftc(C)
%ERX_SET_WORKSPACE_FTC  Put case C into the base workspace for erx_sixphase_ftc.slx.
assignin('base', 'Pp', C.Pp); assignin('base', 'Pc', C.Pc); assignin('base', 'NZ', C.NZ);
assignin('base', 'dt', C.dt); assignin('base', 'Tstop', C.Tstop);
end
