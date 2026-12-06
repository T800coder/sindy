function makeTrueRandomFigures()
%MAKETRUERANDOMFIGURES  Figures and summary table for the trueRandom study.
%
% Written 2026-09-24. Reads only what runAllExperiments.m already saved;
% nothing is re-solved here.
%
% Seeds, in reporting order, with 30303 as the reference realisation:
%     30303, 101, 202, 303, 404
%
% Step 1, individual realisations. For each seed, two standalone figures
% written into its own folder, together with a self-contained copy of that
% run's data:
%     Results/trueRandom/seed_<N>/flux_vs_tau.png  (+ .pdf)
%     Results/trueRandom/seed_<N>/Cs_vs_tau.png    (+ .pdf)
%     Results/trueRandom/seed_<N>/data.mat         taupoints, rpoints,
%                                                  C_PDEPE, Cs_PDEPE,
%                                                  Cavg_PDEPE, flux_profile,
%                                                  pStruct (seed recorded)
%     Results/trueRandom/seed_<N>/timeseries.csv
%
% Step 2, only after the individual figures exist, the combined comparisons:
%     Results/comparisons/trueRandom_all_seeds_flux.png
%     Results/comparisons/trueRandom_all_seeds_Cs.png
%
% Step 3, the numerical summary:
%     Results/tables/trueRandom_summary.csv
%
% Deliberately NOT produced here: Cs against delta, Cavg figures, radial
% profile figures, or any amplitude or depth metric. This experiment is kept
% simpler than Experiments 1 to 3.

close all;

here   = fileparts(mfilename('fullpath'));
root   = fullfile(here,'Results');
trDir  = fullfile(root,'trueRandom');
cmpDir = fullfile(root,'comparisons');
tabDir = fullfile(root,'tables');
for d = {cmpDir, tabDir}
    if ~exist(d{1},'dir'); mkdir(d{1}); end
end

Seeds = [30303 101 202 303 404];

% One colour per seed, used identically in the individual and combined
% figures. The reference realisation is first and drawn most heavily.
Col = [0.00 0.35 0.60;
       0.85 0.33 0.10;
       0.25 0.55 0.20;
       0.58 0.20 0.65;
       0.52 0.42 0.12];

fontname = 'Cambria Math';
interp   = 'latex';
lw       = 1.5;
tick_fs  = 11;
label_fs = 14;
title_fs = 14;

%% ---------- STEP 1: individual realisations ----------------------------
D = cell(1,numel(Seeds));
rows = {};

for i = 1:numel(Seeds)
    s   = Seeds(i);
    src = fullfile(trDir, sprintf('trueRandom_seed_%d.mat', s));
    if ~exist(src,'file')
        fprintf(2,'  missing run for seed %d\n', s);
        continue
    end
    L = load(src);

    sd = fullfile(trDir, sprintf('seed_%d', s));
    if ~exist(sd,'dir'); mkdir(sd); end

    % self-contained copy of this run's data, seed included in pStruct
    taupoints    = L.taupoints;    rpoints      = L.rpoints;
    C_PDEPE      = L.C_PDEPE;      Cs_PDEPE     = L.Cs_PDEPE;
    Cavg_PDEPE   = L.Cavg_PDEPE;   flux_profile = L.flux_profile;
    pStruct      = L.pStruct;
    save(fullfile(sd,'data.mat'),'taupoints','rpoints','C_PDEPE', ...
         'Cs_PDEPE','Cavg_PDEPE','flux_profile','pStruct','-v7.3');
    writetable(table(taupoints(:), flux_profile(:), Cs_PDEPE(:), Cavg_PDEPE(:), ...
        'VariableNames',{'tau','delta','Cs','Cavg'}), ...
        fullfile(sd,'timeseries.csv'));

    % Figure 1 for this seed: the random excitation itself
    fh = newFig(20,11);
    plot(taupoints, flux_profile, '-', 'Color',Col(i,:), 'LineWidth',lw);
    yline(0,'-','Color',[0.6 0.6 0.6],'LineWidth',0.6);
    dressIt('$\tau$','$\delta(\tau)$', sprintf('Applied Flux, seed %d', s));
    xlim([0 10]);
    saveIt(fh, fullfile(sd,'flux_vs_tau'));

    % Figure 2 for this seed: the surface response
    fh = newFig(20,11);
    plot(taupoints, Cs_PDEPE, '-', 'Color',Col(i,:), 'LineWidth',lw);
    yline(1,'-','Color',[0.6 0.6 0.6],'LineWidth',0.6);
    dressIt('$\tau$','$C_s$', sprintf('Surface Concentration, seed %d', s));
    xlim([0 10]);
    saveIt(fh, fullfile(sd,'Cs_vs_tau'));

    D{i} = struct('tau',taupoints(:), 'delta',flux_profile(:), ...
                  'Cs',Cs_PDEPE(:), 'Cavg',Cavg_PDEPE(:));

    % row for the numerical summary
    gap = Cavg_PDEPE(:) - Cs_PDEPE(:);
    CavgPred = Cavg_PDEPE(1) - 3*cumtrapz(taupoints(:), flux_profile(:));
    rows{end+1} = struct( ...
        'seed',           s, ...
        'Cs_min',         min(Cs_PDEPE), ...
        'Cs_max',         max(Cs_PDEPE), ...
        'Cs_final',       Cs_PDEPE(end), ...
        'Cavg_min',       min(Cavg_PDEPE), ...
        'Cavg_max',       max(Cavg_PDEPE), ...
        'Cavg_final',     Cavg_PDEPE(end), ...
        'maxGap',         max(gap), ...
        'chargeRemoved',  3*trapz(taupoints, flux_profile), ...
        'C_min',          min(C_PDEPE(:)), ...
        'C_max',          max(C_PDEPE(:)), ...
        'massErr_max',    max(abs(Cavg_PDEPE(:) - CavgPred))); %#ok<AGROW>

    fprintf('seed %6d  Cs in [%.4f, %.4f]  maxGap %.5f  charge %+.6f\n', ...
        s, min(Cs_PDEPE), max(Cs_PDEPE), max(gap), 3*trapz(taupoints,flux_profile));
    clear L C_PDEPE
end

ok = ~cellfun(@isempty, D);
if ~any(ok)
    error('No trueRandom runs found.');
end

%% ---------- STEP 2: combined comparisons -------------------------------
labs = arrayfun(@(s) sprintf('seed %d', s), Seeds, 'UniformOutput',false);
labs{1} = sprintf('seed %d (reference)', Seeds(1));

% all five flux realisations
fh = newFig(22,12); hold on;
for i = find(ok)
    plot(D{i}.tau, D{i}.delta, '-', 'Color',Col(i,:), ...
         'LineWidth', widthFor(i), 'DisplayName',labs{i});
end
yline(0,'-','Color',[0.6 0.6 0.6],'LineWidth',0.6,'HandleVisibility','off');
dressIt('$\tau$','$\delta(\tau)$','Applied Flux, All Five Realisations');
xlim([0 10]);
legend('Location','eastoutside','Interpreter','none','FontName',fontname,'FontSize',10);
saveIt(fh, fullfile(cmpDir,'trueRandom_all_seeds_flux'));

% all five surface responses, with mean and one standard deviation
idx = find(ok);
Y = zeros(numel(D{idx(1)}.tau), numel(idx));
for k = 1:numel(idx)
    Y(:,k) = D{idx(k)}.Cs;
end
mu = mean(Y,2);  sd = std(Y,0,2);  tt = D{idx(1)}.tau;

fh = newFig(22,12); hold on;
fill([tt; flipud(tt)], [mu-sd; flipud(mu+sd)], [0.45 0.55 0.65], ...
     'FaceAlpha',0.16,'EdgeColor','none','DisplayName','mean $\pm$ 1 s.d.');
for k = 1:numel(idx)
    i = idx(k);
    plot(D{i}.tau, D{i}.Cs, '-', 'Color',Col(i,:), ...
         'LineWidth', widthFor(i), 'DisplayName',labs{i});
end
plot(tt, mu, '-', 'Color',[0.10 0.10 0.10], 'LineWidth',2.0, 'DisplayName','mean');
yline(1,'-','Color',[0.6 0.6 0.6],'LineWidth',0.6,'HandleVisibility','off');
dressIt('$\tau$','$C_s$','Surface Concentration, All Five Realisations');
xlim([0 10]);
legend('Location','eastoutside','Interpreter','none','FontName',fontname,'FontSize',10);
saveIt(fh, fullfile(cmpDir,'trueRandom_all_seeds_Cs'));

%% ---------- STEP 3: numerical summary ----------------------------------
T = struct2table([rows{:}]);
writetable(T, fullfile(tabDir,'trueRandom_summary.csv'));
fprintf('\nSummary table written. Rows: %d\n', height(T));
disp(T);

% =====================================================================
    function w = widthFor(i)
        if i == 1, w = lw + 0.9; else, w = lw; end   % reference seed heavier
    end

    function fh = newFig(wcm,hcm)
        w = wcm/2.54; h = hcm/2.54;
        fh = figure('Units','inches','Position',[1 1 w h],'Color','w','Visible','off');
        set(fh,'PaperUnits','inches','PaperPosition',[0 0 w h],'PaperSize',[w h]);
    end

    function dressIt(xl,yl,ttl)
        xlabel(xl,'Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        ylabel(yl,'Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        title(ttl,'Interpreter',interp,'FontName',fontname,'FontSize',title_fs);
        set(gca,'FontName',fontname,'FontSize',tick_fs); grid on; box on;
    end

    function saveIt(fh,name)
        exportgraphics(fh,[name '.png'],'Resolution',300);
        exportgraphics(fh,[name '.pdf'],'ContentType','vector');
        close(fh);
    end
end
