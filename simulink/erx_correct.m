function ok = erx_correct(L, f)
%ERX_CORRECT  End-to-end score of one case: [current centroid, fault-voltage vector].
% healthy (f=0): correct if no alarm; fault: alarm at or after the fault (sample 201) and right switch.
fault_idx = 201;
if f == 0
    ok = [L.n0 == 0, L.n0 == 0];
else
    alarm_ok = L.n0 > 0 && (L.n0 + 9) >= fault_idx && L.complete;
    ok = [alarm_ok && L.kC == f, alarm_ok && L.kV == f];
end
end
