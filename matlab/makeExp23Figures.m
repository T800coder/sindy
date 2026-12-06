function makeExp23Figures()
%MAKEEXP23FIGURES  Figure sets for Experiments 2 and 3.
%
% Written 2026-09-24, revised to put every frequency (Experiment 2) and
% every diffusivity level (Experiment 3) on ONE set of axes rather than in
% separate panels.
%
% Readability is handled by plotting a one-unit window of tau rather than
% the full run, so that individual oscillations are resolved even at the
% highest frequency. The complete solution over 0 <= tau <= 10 stays in the
% saved .mat and .csv files for every run.
%
% Experiment 2 (omega = 2 5 10 20 40 80):
%   exp2r_delta_vs_tau    applied flux
%   exp2r_Cs_vs_tau       surface concentration
%   exp2r_Cavg_vs_tau     average concentration
%   exp2r_Cs_vs_delta     surface concentration against flux
%   exp2r_Cavg_vs_delta   average concentration against flux
%   exp2r_C_vs_r_panels   C(r) at tau = 2, 6, 10 (all frequencies in each)
%   exp2r_gap_vs_tau      supplementary
%
% Experiment 3 (f = 0.01 0.1 1 10 100): the same seven, prefixed exp3r_,
% plus exp3r_fC_levels.

close all;

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'Results');
out  = fullfile(root,'comparisons');
if ~exist(out,'dir'); mkdir(out); end

fontname = 'Cambria Math';
interp   = 'latex';
lw       = 1.6;
tick_fs  = 11;
label_fs = 14;
title_fs = 14;

WIN     = [5 6];        % one unit of tau = 200 s, used by every time plot
tauSnap = [2 6 10];

%% ===================== EXPERIMENT 2 ====================================
OmegaValues = [2 5 10 20 40 80];
E2tag = arrayfun(@(w) sprintf('sin_Omega_%g',w), OmegaValues, 'UniformOutput',false);
E2lab = arrayfun(@(w) sprintf('$\\omega = %g$',w), OmegaValues, 'UniformOutput',false);
E2col = seqColors(numel(OmegaValues));
D2    = loadSet(fullfile(root,'frequencySweep'), E2tag);

if ~isempty(D2)
    overlay(D2,E2lab,E2col,'delta',WIN,'$\delta(\tau)$', ...
        'Applied Flux', fullfile(out,'exp2r_delta_vs_tau'));
    overlay(D2,E2lab,E2col,'Cs',WIN,'$C_s$', ...
        'Surface Concentration', fullfile(out,'exp2r_Cs_vs_tau'));
    overlay(D2,E2lab,E2col,'Cavg',WIN,'$C_{\mathrm{avg}}$', ...
        'Average Concentration', fullfile(out,'exp2r_Cavg_vs_tau'));
    overlay(D2,E2lab,E2col,'gap',WIN,'$C_{\mathrm{avg}}-C_s$', ...
        'Difference Between Average and Surface Concentration', ...
        fullfile(out,'exp2r_gap_vs_tau'));

    % Phase loops use the last two periods of each run so that every
    % frequency closes into one readable loop.
    lastTwo2 = arrayfun(@(w) [10 - 2*(2*pi/w), 10], OmegaValues, 'UniformOutput',false);
    loopPlot(D2,E2lab,E2col,'Cs',lastTwo2,'$C_s$', ...
        'Surface Concentration against Applied Flux', ...
        fullfile(out,'exp2r_Cs_vs_delta'));
    loopPlot(D2,E2lab,E2col,'Cavg',lastTwo2,'$C_{\mathrm{avg}}$', ...
        'Average Concentration against Applied Flux', ...
        fullfile(out,'exp2r_Cavg_vs_delta'));

    radialPanels(fullfile(root,'frequencySweep'),E2tag,E2lab,E2col,tauSnap, ...
        'Internal Concentration Profiles across Frequency', ...
        fullfile(out,'exp2r_C_vs_r_panels'));
end

%% ===================== EXPERIMENT 3 ====================================
DV    = [0.01 0.1 1 10 100];
E3tag = arrayfun(@(d) sprintf('constDiff_%s',strrep(strtrim(num2str(d)),'.','p')), DV, 'UniformOutput',false);
E3lab = arrayfun(@(d) sprintf('$f = %g$',d), DV, 'UniformOutput',false);
E3col = seqColors(numel(DV));
D3    = loadSet(fullfile(root,'diffusivitySweep'), E3tag);

if ~isempty(D3)
    overlay(D3,E3lab,E3col,'Cs',WIN,'$C_s$', ...
        'Surface Concentration', fullfile(out,'exp3r_Cs_vs_tau'));
    overlay(D3,E3lab,E3col,'Cavg',WIN,'$C_{\mathrm{avg}}$', ...
        'Average Concentration', fullfile(out,'exp3r_Cavg_vs_tau'));
    overlay(D3,E3lab,E3col,'gap',WIN,'$C_{\mathrm{avg}}-C_s$', ...
        'Difference Between Average and Surface Concentration', ...
        fullfile(out,'exp3r_gap_vs_tau'));

    Tp = 2*pi/20;
    lastTwo3 = repmat({[10-2*Tp, 10]}, 1, numel(DV));
    loopPlot(D3,E3lab,E3col,'Cs',lastTwo3,'$C_s$', ...
        'Surface Concentration against Applied Flux', ...
        fullfile(out,'exp3r_Cs_vs_delta'));
    loopPlot(D3,E3lab,E3col,'Cavg',lastTwo3,'$C_{\mathrm{avg}}$', ...
        'Average Concentration against Applied Flux', ...
        fullfile(out,'exp3r_Cavg_vs_delta'));

    radialPanels(fullfile(root,'diffusivitySweep'),E3tag,E3lab,E3col,tauSnap, ...
        'Internal Concentration Profiles across Diffusivity', ...
        fullfile(out,'exp3r_C_vs_r_panels'));

    fh = newFig(20,11); hold on;
    for i = 1:numel(DV)
        plot([0 1], [DV(i) DV(i)], '-', 'Color',E3col(i,:), ...
             'LineWidth', widthFor(i,numel(DV)), 'DisplayName',E3lab{i});
    end
    set(gca,'YScale','log');
    dressIt('$C$','$f(C)$','Constant Diffusivity Levels Used in Experiment 3');
    xlim([0 1]); ylim([5e-3 300]);
    legend('Location','eastoutside','Interpreter',interp,'FontName',fontname,'FontSize',11);
    saveIt(fh, fullfile(out,'exp3r_fC_levels'));
end

fprintf('\nFigures written to %s\n', out);

% =====================================================================
    function S = loadSet(folder, tags)
        S = {};
        for i = 1:numel(tags)
            fcsv = fullfile(folder,[tags{i} '_timeseries.csv']);
            if ~exist(fcsv,'file')
                fprintf(2,'  missing: %s\n', fcsv); continue
            end
            T = readtable(fcsv);
            S{end+1} = struct('tau',T.tau,'delta',T.delta,'Cs',T.Cs, ...
                              'Cavg',T.Cavg,'gap',T.gap_Cavg_minus_Cs); %#ok<AGROW>
        end
    end

    function overlay(S, labs, cols, fld, win, yl, ttl, fname)
        % All cases on one axis, over a common window of tau. Line width
        % decreases down the list so that curves lying on top of one another
        % remain individually visible.
        if isempty(S); return; end
        fh = newFig(22,13); hold on;
        n = numel(S);
        for i = 1:n
            m = S{i}.tau >= win(1) & S{i}.tau <= win(2);
            plot(S{i}.tau(m), S{i}.(fld)(m), '-', 'Color',cols(i,:), ...
                 'LineWidth', widthFor(i,n), 'DisplayName',labs{i});
        end
        dressIt('$\tau$', yl, ttl);
        xlim(win);
        legend('Location','eastoutside','Interpreter',interp, ...
               'FontName',fontname,'FontSize',11);
        saveIt(fh,fname);
    end

    function loopPlot(S, labs, cols, fld, wins, yl, ttl, fname)
        fh = newFig(20,13); hold on;
        n = numel(S);
        for i = 1:n
            m = S{i}.tau >= wins{i}(1) & S{i}.tau <= wins{i}(2);
            plot(S{i}.delta(m), S{i}.(fld)(m), '-', 'Color',cols(i,:), ...
                 'LineWidth', widthFor(i,n), 'DisplayName',labs{i});
        end
        xline(0,'k-','LineWidth',0.5,'HandleVisibility','off');
        dressIt('$\delta(\tau)$', yl, ttl);
        legend('Location','eastoutside','Interpreter',interp, ...
               'FontName',fontname,'FontSize',11);
        saveIt(fh,fname);
    end

    function radialPanels(folder, tags, labs, cols, snaps, ttl, fname)
        % One panel per snapshot time; every case appears in every panel.
        fh = newFig(20,17);
        t = tiledlayout(numel(snaps),1,'TileSpacing','compact','Padding','compact');
        R = cell(numel(tags), numel(snaps));
        rg = [];
        for i = 1:numel(tags)
            fm = fullfile(folder,[tags{i} '.mat']);
            if ~exist(fm,'file'); continue; end
            L = load(fm,'taupoints','rpoints','C_PDEPE');
            rg = L.rpoints;
            for k = 1:numel(snaps)
                [~,idx] = min(abs(L.taupoints - snaps(k)));
                R{i,k} = L.C_PDEPE(idx,:);
            end
            clear L
        end
        for k = 1:numel(snaps)
            nexttile; hold on;
            for i = 1:numel(tags)
                if isempty(R{i,k}); continue; end
                plot(rg, R{i,k}, '-', 'Color',cols(i,:), ...
                     'LineWidth', widthFor(i,numel(tags)), 'DisplayName',labs{i});
            end
            title(sprintf('$\\tau = %g$',snaps(k)),'Interpreter',interp, ...
                  'FontName',fontname,'FontSize',title_fs-1);
            set(gca,'FontName',fontname,'FontSize',tick_fs-1); grid on; box on; xlim([0 1]);
            if k == 1
                legend('Location','eastoutside','Interpreter',interp, ...
                       'FontName',fontname,'FontSize',10);
            end
        end
        xlabel(t,'$r$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        ylabel(t,'$C(r)$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        title(t,ttl,'Interpreter',interp,'FontName',fontname,'FontSize',title_fs+1);
        saveIt(fh,fname);
    end

    function w = widthFor(i,n)
        w = lw + 0.9*(n-i)/max(n-1,1);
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

    function c = seqColors(n)
        base = [0.03 0.19 0.42; 0.03 0.32 0.61; 0.13 0.44 0.71;
                0.26 0.57 0.78; 0.42 0.68 0.84; 0.62 0.79 0.88];
        idx = round(linspace(1,size(base,1),n));
        c = base(idx,:);
    end
end
