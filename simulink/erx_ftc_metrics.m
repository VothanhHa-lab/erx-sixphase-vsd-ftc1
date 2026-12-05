function m = erx_ftc_metrics(R, C)
%ERX_FTC_METRICS  Metrics of section 6.10 of the paper (same definitions as ftc_metrics.py).
FS = 20e3; sf = C.s_fault + 1; Te = R.Te(:); i = R.i6; N = numel(Te); TL = C.TL;
k = round(FS*1e-3); Tav = conv(Te, ones(k,1)/k, 'same');
tr = sf:sf + 20*20 - 1; ss = N - 40*20 + 1:N; pr = sf - 20*20:sf - 1;
loss = @(s) mean(C.Rs*sum(i(s,:).^2, 2));
m.dip = 100*max(TL - Tav(sf:N - k))/TL;
m.terr = 100*sqrt(mean((Te(tr) - TL).^2))/TL;
wref = C.rpm*2*pi/60; m.sdip = (wref - min(R.wm(sf:end)))*60/(2*pi);
m.ripple = 100*std(Te(ss), 1)/TL;
m.tmean = 100*mean(Te(ss))/TL;
m.ipk = max(max(abs(i(sf:end,:))))/320;
m.loss = loss(ss)/loss(pr);
m.toc = sum(max(abs(i(sf:end,:)), [], 2) > 1.05*320)/FS*1e3;
dn = R.info(end,3); if R.info(end,1) == 2, m.tdec = (dn - (sf - 1))/FS*1e3; else, m.tdec = NaN; end
m.leg = R.info(end,4); m.flag = R.info(end,5);
end
