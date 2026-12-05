function S = erx_summary(rows, wname)
%ERX_SUMMARY  Accuracy and detection statistics from the result rows of one set.
f = rows(:,3); h = f == 0; n0 = rows(:,4);
S.Nh = sum(h); S.Nf = sum(~h);
S.FA = sum(n0(h) > 0); S.miss = sum(n0(~h) == 0);
d = (n0(~h) + 9 - 201)/20;  d = d(n0(~h) > 0);           % ms
S.dmean = mean(d); S.dmax = max(d);
for w = 1:numel(wname)
    base = 3 + 5*(w-1);
    okC = rows(:, base+4); okV = rows(:, base+5);
    S.(['accC_' strrep(wname{w}, '.', 'p')]) = 100*mean(okC);
    S.(['accV_' strrep(wname{w}, '.', 'p')]) = 100*mean(okV);
end
end
