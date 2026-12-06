function makeCaseFigures(tag, outDir, taupoints, rpoints, C_PDEPE, ...
                         Cs, Cavg, flux, p)
%MAKECASEFIGURES  The six standard per-run figures.
%
% Written 2026-09-24. Saves each figure as a 300 dpi .png and a vector .pdf.
% Formatting constants are shared with plotPDEPEPages.m so that figures from
% the two routines sit together in one report.
%
%   1  <tag>_delta_vs_tau     flux input
%   2  <tag>_fC               diffusivity model, with the operated range
%   3  <tag>_Cs_vs_tau        surface concentration
%   4  <tag>_Cavg_vs_tau      average concentration
%   5  <tag>_Cs_Cavg_vs_tau   both together
%   6  <tag>_C_vs_r           internal profiles at tau = 2, 4, 6, 8

fontname = 'Cambria Math';
interp   = 'latex';
lw       = 1.6;
tick_fs  = 11;
label_fs = 14;
title_fs = 14;
figW     = 20/2.54;
figH     = 12/2.54;

tauSnap = [2 4 6 8];
snapCol = [0.00 0.45 0.74;
           0.85 0.33 0.10;
           0.47 0.67 0.19;
           0.60 0.20 0.70];

%% 1 -- flux input
f = newFig(figW,figH);
plot(taupoints, flux, 'k-', 'LineWidth', lw);
yline(0,'-','Color',[.6 .6 .6],'LineWidth',0.6,'HandleVisibility','off');
dress('$\tau$','$\delta(\tau)$','Input Flux Profile');
saveFig(f, outDir, [tag '_delta_vs_tau']);

%% 2 -- diffusivity model
f = newFig(figW,figH);
Cop_min = min(C_PDEPE(:));  Cop_max = max(C_PDEPE(:));
Cgrid = linspace(min(0,floor(Cop_min*10)/10), max(1,ceil(Cop_max*10)/10), 600);
Fgrid = zeros(size(Cgrid));
for k = 1:numel(Cgrid)
    [Fgrid(k),~] = giveFforC(Cgrid(k), p.FvsCprofile, p);
end
Cope = linspace(Cop_min, Cop_max, 400);
Fope = zeros(size(Cope));
for k = 1:numel(Cope)
    [Fope(k),~] = giveFforC(Cope(k), p.FvsCprofile, p);
end
plot(Cgrid, Fgrid, '-', 'Color',[0.15 0.45 0.20], 'LineWidth', lw, 'DisplayName','$f(C)$');
hold on;
plot(Cope, Fope, '-', 'Color',[0.85 0.20 0.10], 'LineWidth', lw+0.4, ...
     'DisplayName','operated range');
dress('$C$','$f(C)$', sprintf('Diffusivity Model: %s', strrep(p.FvsCprofile,'_','\_')));
legend('Location','best','Interpreter',interp,'FontName',fontname,'FontSize',10);
saveFig(f, outDir, [tag '_fC']);

%% 3 -- surface concentration
f = newFig(figW,figH);
plot(taupoints, Cs, '-', 'Color',[0.00 0.45 0.74], 'LineWidth', lw);
dress('$\tau$','$C_s$','Surface Concentration');
saveFig(f, outDir, [tag '_Cs_vs_tau']);

%% 4 -- average concentration
f = newFig(figW,figH);
plot(taupoints, Cavg, '-', 'Color',[0.55 0.10 0.75], 'LineWidth', lw);
dress('$\tau$','$C_{\mathrm{avg}}$','Average Concentration');
saveFig(f, outDir, [tag '_Cavg_vs_tau']);

%% 5 -- both together
f = newFig(figW,figH);
plot(taupoints, Cs,   '-',  'Color',[0.00 0.45 0.74], 'LineWidth', lw, 'DisplayName','$C_s$');
hold on;
plot(taupoints, Cavg, '--', 'Color',[0.55 0.10 0.75], 'LineWidth', lw, 'DisplayName','$C_{\mathrm{avg}}$');
dress('$\tau$','$C$','Surface and Average Concentration');
legend('Location','best','Interpreter',interp,'FontName',fontname,'FontSize',11);
saveFig(f, outDir, [tag '_Cs_Cavg_vs_tau']);

%% 6 -- internal profiles
f = newFig(figW,figH);
hold on;
for k = 1:numel(tauSnap)
    [~,idx] = min(abs(taupoints - tauSnap(k)));
    plot(rpoints, C_PDEPE(idx,:), '-', 'Color', snapCol(k,:), 'LineWidth', lw, ...
        'DisplayName', sprintf('$\\tau = %.4g$', taupoints(idx)));
end
dress('$r$','$C(r)$','Internal Concentration Profiles');
xlim([0 1]);
legend('Location','best','Interpreter',interp,'FontName',fontname,'FontSize',10);
saveFig(f, outDir, [tag '_C_vs_r']);

% -------------------------------------------------------------------------
    function fh = newFig(w,h)
        fh = figure('Units','inches','Position',[1 1 w h],'Color','w','Visible','off');
        set(fh,'PaperUnits','inches','PaperPosition',[0 0 w h],'PaperSize',[w h]);
    end

    function dress(xl, yl, ttl)
        xlabel(xl,'Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        ylabel(yl,'Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        title(ttl,'Interpreter',interp,'FontName',fontname,'FontSize',title_fs);
        set(gca,'FontName',fontname,'FontSize',tick_fs);
        grid on; box on;
    end
end
% =========================================================================
function saveFig(fh, outDir, name)
    exportgraphics(fh, fullfile(outDir,[name '.png']), 'Resolution', 300);
    exportgraphics(fh, fullfile(outDir,[name '.pdf']), 'ContentType','vector');
    close(fh);
end
