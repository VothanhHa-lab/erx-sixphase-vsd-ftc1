function J = erx_jz(z, Nw)
%ERX_JZ  Sliding RMS of the complex z current over Nw samples (NaN for the first Nw-1 samples).
e = abs(z(:)).^2; c = cumsum([0; e]);
J = nan(size(e));
J(Nw:end) = sqrt((c(Nw+1:end) - c(1:end-Nw))/Nw);
end
