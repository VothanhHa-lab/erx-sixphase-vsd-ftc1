function R = erx_locate(meas, uzc, gamma, N, rpm)
%ERX_LOCATE  Detector and the two training-free locators of the paper, applied offline.
% meas : Ns x 6 measured phase currents at 20 kHz (first sample = start of record)
% uzc  : Ns x 1 complex commanded z voltage (applied command)
% N    : window length in samples, or 0 for one electrical period (from rpm)
FS = 20e3; Rs = 0.018; Lz = 0.30e-3; Nw = 20; persist = 10;
T = erx_T(); v = meas*T.'; z = v(:,3) + 1i*v(:,4);
J = erx_jz(z, Nw);
n0 = 0; run = 0;
for n = 1:numel(J)
    if ~isnan(J(n)) && J(n) > gamma, run = run + 1; else, run = 0; end
    if run >= persist, n0 = n - persist + 1; break; end
end
if N == 0, N = round(FS*60/(4*rpm)); end
R.n0 = n0; R.kC = 0; R.kV = 0; R.c = NaN; R.e = NaN; R.complete = false;
if n0 > 0 && n0 + N - 1 <= numel(z)
    s = n0:n0+N-1;
    R.c = mean(z(s));
    R.e = Rs*mean(z(s)) + Lz*(z(s(end)) - z(s(1)))/(N/FS) - mean(uzc(s));
    R.kC = erx_rule(R.c); R.kV = erx_rule(R.e); R.complete = true;
end
end

function k = erx_rule(x)
th = [0 -120 120 30 -90 150]*pi/180; ref = zeros(1,12);
for p = 1:6, ref(2*p-1) = 5*th(p) + pi; ref(2*p) = 5*th(p); end   % odd: upper, even: lower
d = abs(angle(exp(1i*(angle(x) - ref))));
[~, k] = min(d);
end
