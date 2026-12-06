% plotVsDelta.m
% -------------------------------------------------------------------------
% Three comparison plots, built from the timeseries.csv files already saved
% in Results/ by runSweep.m. No solving is done here.
%
%   Comparison/Cs_vs_delta.png        surface concentration against flux
%   Comparison/Cavg_vs_delta.png      average concentration against flux
%   Comparison/Cs_Cavg_vs_delta.png   both together (solid Cs, dashed Cavg)
%
% Time is not an axis. Each curve is traced out as tau runs from 0 to 10.
% The filled circle marks tau = 0, the open square marks tau = 10.
%
% Profiles included: six analytic shapes, listed as matched pairs --
%   const / stepUp        steady current  vs  a step up halfway
%   linear / linearDown   rising ramp     vs  falling ramp
%   sin / cos             oscillation starting at zero vs at full flux
%
% The drive-cycle runs (testCrate, mixed4, mixed5) and thiagConstLike are
% left out; add their names back into the two lists below to include them.
% -------------------------------------------------------------------------

clear;
clc;

profiles = { 'const', 'stepUp', ...
             'linear', 'linearDown', ...
             'sin', 'cos' };

cols = [ 0.00 0.45 0.74      % const
         0.00 0.00 0.00      % stepUp
         0.85 0.33 0.10      % linear
         0.80 0.30 0.70      % linearDown
         0.47 0.67 0.19      % sin
         0.50 0.50 0.50 ];   % cos

resRoot = fullfile(fileparts(mfilename('fullpath')), 'Results');
outDir  = fullfile(resRoot, 'Comparison');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% Load the saved time series
n = numel(profiles);
D = struct('tau', {}, 'delta', {}, 'Cs', {}, 'Cavg', {});
for ii = 1:n
    T = readtable(fullfile(resRoot, profiles{ii}, 'timeseries.csv'));
    D(ii).tau   = T.tau;
    D(ii).delta = T.delta;
    D(ii).Cs    = T.Cs;
    D(ii).Cavg  = T.Cavg;
    fprintf('loaded %-16s %d points\n', profiles{ii}, height(T));
end

%% Style, matching plotPDEPEPages.m
fontname = 'Cambria Math';
interp   = 'latex';
lw       = 1.5;
tick_fs  = 11;
label_fs = 14;
title_fs = 15;
figW     = 22/2.54;
figH     = 14/2.54;

close all;

%% ---------------- Figure 1: Cs vs delta ----------------
f1 = figure('Units','inches','Position',[1 1 figW figH],'Color','w');
set(f1,'PaperUnits','inches','PaperPosition',[0 0 figW figH],'PaperSize',[figW figH]);
hold on;
for ii = 1:n
    plot(D(ii).delta, D(ii).Cs, '-', 'Color',cols(ii,:), ...
        'LineWidth',lw, 'DisplayName',profiles{ii});
end
for ii = 1:n
    plot(D(ii).delta(1), D(ii).Cs(1), 'o', 'MarkerSize',6, ...
        'MarkerFaceColor',cols(ii,:), 'MarkerEdgeColor','k', ...
        'LineWidth',0.6, 'HandleVisibility','off');
    plot(D(ii).delta(end), D(ii).Cs(end), 's', 'MarkerSize',7, ...
        'MarkerFaceColor','w', 'MarkerEdgeColor',cols(ii,:), ...
        'LineWidth',1.4, 'HandleVisibility','off');
end
xline(0,'k-','LineWidth',0.5,'HandleVisibility','off');
xlabel('$\delta$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
ylabel('$C_s$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
title('Surface Concentration vs Flux','Interpreter',interp, ...
    'FontName',fontname,'FontSize',title_fs);
set(gca,'FontName',fontname,'FontSize',tick_fs); grid on; box on;
legend('Location','eastoutside','Interpreter','none', ...
    'FontName',fontname,'FontSize',10);
exportgraphics(f1, fullfile(outDir,'Cs_vs_delta.png'), 'Resolution',200);

%% ---------------- Figure 2: Cavg vs delta ----------------
f2 = figure('Units','inches','Position',[1 1 figW figH],'Color','w');
set(f2,'PaperUnits','inches','PaperPosition',[0 0 figW figH],'PaperSize',[figW figH]);
hold on;
for ii = 1:n
    plot(D(ii).delta, D(ii).Cavg, '-', 'Color',cols(ii,:), ...
        'LineWidth',lw, 'DisplayName',profiles{ii});
end
for ii = 1:n
    plot(D(ii).delta(1), D(ii).Cavg(1), 'o', 'MarkerSize',6, ...
        'MarkerFaceColor',cols(ii,:), 'MarkerEdgeColor','k', ...
        'LineWidth',0.6, 'HandleVisibility','off');
    plot(D(ii).delta(end), D(ii).Cavg(end), 's', 'MarkerSize',7, ...
        'MarkerFaceColor','w', 'MarkerEdgeColor',cols(ii,:), ...
        'LineWidth',1.4, 'HandleVisibility','off');
end
xline(0,'k-','LineWidth',0.5,'HandleVisibility','off');
xlabel('$\delta$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
ylabel('$C_{\mathrm{avg}}$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
title('Average Concentration vs Flux','Interpreter',interp, ...
    'FontName',fontname,'FontSize',title_fs);
set(gca,'FontName',fontname,'FontSize',tick_fs); grid on; box on;
legend('Location','eastoutside','Interpreter','none', ...
    'FontName',fontname,'FontSize',10);
exportgraphics(f2, fullfile(outDir,'Cavg_vs_delta.png'), 'Resolution',200);

%% ---------------- Figure 3: both on one axis ----------------
f3 = figure('Units','inches','Position',[1 1 figW figH],'Color','w');
set(f3,'PaperUnits','inches','PaperPosition',[0 0 figW figH],'PaperSize',[figW figH]);
hold on;
for ii = 1:n
    plot(D(ii).delta, D(ii).Cs, '-', 'Color',cols(ii,:), ...
        'LineWidth',lw, 'DisplayName',profiles{ii});
end
for ii = 1:n
    plot(D(ii).delta, D(ii).Cavg, '--', 'Color',cols(ii,:), ...
        'LineWidth',lw, 'HandleVisibility','off');
end
% Dummy lines so the legend explains the two line styles.
plot(NaN,NaN,'-', 'Color','k','LineWidth',lw,'DisplayName','solid = Cs');
plot(NaN,NaN,'--','Color','k','LineWidth',lw,'DisplayName','dashed = Cavg');
xline(0,'k-','LineWidth',0.5,'HandleVisibility','off');
xlabel('$\delta$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
ylabel('$C_s$ and $C_{\mathrm{avg}}$','Interpreter',interp, ...
    'FontSize',label_fs,'FontName',fontname);
title('Surface and Average Concentration vs Flux','Interpreter',interp, ...
    'FontName',fontname,'FontSize',title_fs);
set(gca,'FontName',fontname,'FontSize',tick_fs); grid on; box on;
legend('Location','eastoutside','Interpreter','none', ...
    'FontName',fontname,'FontSize',10);
exportgraphics(f3, fullfile(outDir,'Cs_Cavg_vs_delta.png'), 'Resolution',200);

fprintf('\nSaved 3 figures to %s\n', outDir);
