function erx_set_workspace(C)
%ERX_SET_WORKSPACE  Put the parameters of case C into the base workspace for the Simulink model.
assignin('base', 'Pp', C.Pp); assignin('base', 'Pinv', C.Pinv); assignin('base', 'Pc', C.Pc);
assignin('base', 'NZ', C.NZ); assignin('base', 'dt', C.dt); assignin('base', 'Tstop', C.Tstop);
end
