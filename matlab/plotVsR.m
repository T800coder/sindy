% plotVsR.m
% -------------------------------------------------------------------------
% Internal concentration profiles: C plotted against radius r.
%
% Reads the full concentration field C_PDEPE saved in each profile's
% data.mat by runSweep.m, picks the time step closest to a target tau,
% and overlays all six profiles on one axis.
%
%   Comparison/C_vs_r_tau2.png     snapshot at tau = 2
%   Comparison/C_vs_r_tau6.png     snapshot at tau = 6
%   Comparison/C_vs_r_tau10.png    snapshot at tau = 10  (end of run)
%
% r = 0 is the particle centre, r = 1 is the surface, so the right-hand
% end of each curve is C_s.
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

tauTargets = [2 6 10];

resRoot = fullfile(fileparts(mfilename('fullpath')), 'Results');
outDir  = fullfile(resRoot, 'Comparison');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% Load only the rows we need from each data.mat
n = numel(profiles);
nT = numel(tauTargets);
Cprof   = cell(n, nT);      % C(r) for each profile at each target time
tauUsed = zeros(n, nT);     % the tau actually available in the grid
rgrid   = [];

for ii = 1:n
    f = fullfile(resRoot, profiles{ii}, 'data.mat');
    S = load(f, 'taupoints', 'rpoints', 'C_PDEPE');
    rgrid = S.rpoints;
    for kk = 1:nT
        [~, idx] = min(abs(S.taupoints - tauTargets(kk)));
        Cprof{ii,kk}   = S.C_PDEPE(idx, :);
        tauUsed(ii,kk) = S.taupoints(idx);
    end
    fprintf('loaded %-12s\n', profiles{ii});
    clear S
end

%% Style, matching the other comparison figures
fontname = 'Cambria Math';
interp   = 'latex';
lw       = 1.5;
tick_fs  = 11;
label_fs = 14;
title_fs = 15;
figW     = 22/2.54;
figH     = 14/2.54;

close all;

for kk = 1:nT

    fh = figure('Units','inches','Position',[1 1 figW figH],'Color','w');
    set(fh,'PaperUnits','inches','PaperPosition',[0 0 figW figH], ...
        'PaperSize',[figW figH]);
    hold on;

    for ii = 1:n
        plot(rgrid, Cprof{ii,kk}, '-', 'Color',cols(ii,:), ...
            'LineWidth',lw, 'DisplayName',profiles{ii});
    end

    xlabel('$r$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    ylabel('$C(r)$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    title(sprintf('Concentration Profile Inside the Particle at $\\tau = %g$', ...
        tauTargets(kk)), 'Interpreter',interp, ...
        'FontName',fontname,'FontSize',title_fs);
    set(gca,'FontName',fontname,'FontSize',tick_fs); grid on; box on;
    xlim([0 1]);
    legend('Location','eastoutside','Interpreter','none', ...
        'FontName',fontname,'FontSize',10);

    fname = sprintf('C_vs_r_tau%g.png', tauTargets(kk));
    exportgraphics(fh, fullfile(outDir, fname), 'Resolution',200);
    fprintf('saved %s   (nearest tau used: %.4f)\n', fname, tauUsed(1,kk));

end

fprintf('\nDone.\n');
