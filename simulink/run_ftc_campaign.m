%RUN_FTC_CAMPAIGN  Diagnosis-triggered fault-tolerant operation at 360 V with field weakening
% (section 4.12 of the paper): four methods (no FTC, ideal diagnosis, current centroid C,
% fault-voltage vector V), scenario A (load within the post-fault capability, speed control)
% and scenario B (heavy load, dynamometer).  Results: simulink_ftc_results.mat, simulink_ftc_summary.csv,
% fig_simulink_ftc.pdf, and comparison with the Python means in simulink_ftc_vs_python.csv.
% Quick run:  per = 1; scen = {'A'}; run_ftc_campaign
if ~exist('per', 'var'), per = 1; end                 % cases per fault class and point (paper: 2)
if ~exist('scen', 'var'), scen = {'A', 'B'}; end
useSL = exist('sim', 'file') == 2 || exist('sim', 'builtin') == 5;
if useSL
    if ~exist('erx_sixphase_ftc.slx', 'file'), build_erx_ftc_model; end
    load_system('erx_sixphase_ftc');
end
pts.A = [1500 0.40; 2500 0.40; 3000 0.35]; pts.B = [1500 0.80; 2500 0.75; 3000 0.70];
if exist('pointsA', 'var'), pts.A = pointsA; end
if exist('pointsB', 'var'), pts.B = pointsB; end
if ~exist('faults', 'var'), faults = 1:12; end
meths = {'none', 'ideal', 'C', 'V'};
names = {'dip','terr','sdip','ripple','tmean','ipk','loss','toc','tdec'};
S = struct(); rows = {}; seed = 0;
for si = 1:numel(scen)
    sc = scen{si}; P = pts.(sc);
    for mi = 1:numel(meths)
        M = [];
        for pi_ = 1:size(P,1)
            for f = faults
                for r = 1:per
                    seed = 1000*pi_ + 10*f + r;            % same seed for all methods -> same angle, noise
                    opt = struct('method', meths{mi}, 'mode', 'ML', 'speed_free', strcmp(sc, 'A'));
                    C = erx_case_params_ftc(P(pi_,1), P(pi_,2), f, 1.0, seed, opt);
                    R = erx_run_case_ftc(C, useSL); m = erx_ftc_metrics(R, C);
                    M(end+1, :) = [P(pi_,1) P(pi_,2) f cellfun(@(n) m.(n), names) m.leg == floor((f-1)/2)+1]; %#ok<SAGROW>
                end
            end
            fprintf('%s %-5s %4d rpm done\n', sc, meths{mi}, P(pi_,1));
        end
        S.(sc).(meths{mi}) = M;
        mu = mean(M(:, 4:end), 1, 'omitnan');
        rows(end+1, :) = [{sc, meths{mi}}, num2cell(mu)]; %#ok<SAGROW>
    end
end
save('simulink_ftc_results.mat', 'S', 'names');
hdr = [{'scenario', 'method'}, names, {'leg_ok_frac'}];
fid = fopen('simulink_ftc_summary.csv', 'w'); fprintf(fid, '%s,', hdr{1:end-1}); fprintf(fid, '%s\n', hdr{end});
for i = 1:size(rows, 1)
    fprintf(fid, '%s,%s', rows{i, 1:2}); fprintf(fid, ',%.4g', rows{i, 3:end}); fprintf(fid, '\n');
end
fclose(fid);
% comparison with the Python campaign (means over the same points; different noise realisations)
ref = jsondecode(fileread('python_ftc_reference.json')); pc = ref.campaign;
key = {'dip','dip'; 'terr','terr'; 'ripple','ripple'; 'tmean','tmean'; 'ipk','ipk'; 'loss','loss'; 'toc','t_oc'; 'tdec','tdec'};
fid = fopen('simulink_ftc_vs_python.csv', 'w'); fprintf(fid, 'scenario,method,metric,simulink,python\n');
for i = 1:size(rows, 1)
    sc = rows{i,1}; me = rows{i,2};
    if ~isfield(pc, sc) || ~isfield(pc.(sc), me), continue; end
    for k = 1:size(key, 1)
        j = find(strcmp(names, key{k,1}));
        pv = pc.(sc).(me).(key{k,2}).mean; if isempty(pv), pv = NaN; end
        fprintf(fid, '%s,%s,%s,%.4g,%.4g\n', sc, me, key{k,1}, rows{i, 2 + j}, pv);
    end
end
fclose(fid);
try
% figure: peak current and decision time per method
figure('Position', [100 100 760 300]);
for si = 1:numel(scen)
    sc = scen{si}; subplot(1, numel(scen), si);
    v = cellfun(@(m) mean(S.(sc).(m)(:, 4 + find(strcmp(names, 'ipk')))), meths);
    bar(v); set(gca, 'XTickLabel', meths); ylabel('peak phase current (pu)'); title(['scenario ' sc]); grid on;
end
try, exportgraphics(gcf, 'fig_simulink_ftc.pdf'); catch, print('-dpdf', 'fig_simulink_ftc.pdf'); end
catch err
    fprintf('figure skipped: %s\n', err.message);
end
try, disp(cell2table(rows, 'VariableNames', matlab.lang.makeValidName(hdr(1:end)))); catch, disp(rows); end
