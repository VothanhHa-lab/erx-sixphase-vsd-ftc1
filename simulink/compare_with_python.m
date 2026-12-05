function compare_with_python(R)
%COMPARE_WITH_PYTHON  Side-by-side table and figure: Simulink results versus the Python results of the paper.
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
P = jsondecode(fileread(fullfile(here, 'python_reference.json')));
sets = {'test','offgrid','light_3000_0p05','low_300_0p6'};
lab  = {'Test (4 points)','Off-grid','3000 rpm, 0.05 pu','300 rpm, 0.6 pu'};
keys = {'accC_10ms','accV_10ms','accC_2p5ms','accV_2p5ms','accC_sync','accV_sync'};
fid = fopen(fullfile(here, 'simulink_vs_python.csv'), 'w');
fprintf(fid, 'set,quantity,simulink,python\n');
fprintf('\n%-18s %-12s %10s %10s\n', 'Set', 'Quantity', 'Simulink', 'Python');
fprintf('%-18s %-12s %10.2f %10.2f\n', 'train', 'gamma (A)', R.gamma, P.gamma_train);
fprintf(fid, 'train,gamma,%.4f,%.4f\n', R.gamma, P.gamma_train);
bars = [];
for s = 1:numel(sets)
    S = R.(sets{s}); Q = P.(sets{s});
    q = {'dmean', 'dmax'}; 
    for k = 1:2
        if isfield(Q, q{k}), fprintf('%-18s %-12s %10.2f %10.2f\n', lab{s}, [q{k} ' (ms)'], S.(q{k}), Q.(q{k}));
            fprintf(fid, '%s,%s,%.4f,%.4f\n', sets{s}, q{k}, S.(q{k}), Q.(q{k})); end
    end
    for k = 1:numel(keys)
        if isfield(Q, keys{k})
            fprintf('%-18s %-12s %10.1f %10.1f\n', lab{s}, keys{k}, S.(keys{k}), Q.(keys{k}));
            fprintf(fid, '%s,%s,%.4f,%.4f\n', sets{s}, keys{k}, S.(keys{k}), Q.(keys{k}));
            bars = [bars; S.(keys{k}) Q.(keys{k})]; %#ok<AGROW>
        end
    end
end
fclose(fid);
try
    figure('Color', 'w', 'Position', [100 100 900 320]);
    bar(bars); grid on; ylim([0 105]); ylabel('end-to-end accuracy (%)');
    legend({'Simulink (R2024a)', 'Python'}, 'Location', 'southoutside', 'Orientation', 'horizontal');
    title('Locator accuracy: Simulink versus Python, same model and protocol');
    exportgraphics(gcf, fullfile(here, 'fig_simulink_vs_python.pdf'), 'ContentType', 'vector');
catch
end
fprintf('\nSaved simulink_vs_python.csv and fig_simulink_vs_python.pdf\n');
end
