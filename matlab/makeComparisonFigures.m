function makeComparisonFigures()
%MAKECOMPARISONFIGURES  Cross-run comparison figures for Experiments 1 to 5.
%
% Written 2026-09-24. Reads only what runAllExperiments.m already saved;
% no solving happens here. Output goes to Results/comparisons/.
%
% This is a function file rather than a script so that the helper routines
% at the bottom can see the shared style constants.

close all;

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'Results');
out  = fullfile(root,'comparisons');
if ~exist(out,'dir'); mkdir(out); end

fontname = 'Cambria Math';
interp   = 'latex';
lw       = 1.5;
tick_fs  = 11;
label_fs = 14;
title_fs = 14;
figW     = 22/2.54;
figH     = 13/2.54;

%% ============ EXPERIMENT 1 : deterministic flux shapes =================
E1    = {'const','stepUp','linear','linearDown','sin','cos'};
E1tag = strcat('exp1_',E1);
E1col = [0.00 0.45 0.74; 0.00 0.00 0.00; 0.85 0.33 0.10;
         0.80 0.30 0.70; 0.47 0.67 0.19; 0.50 0.50 0.50];
D1 = loadSet(fullfile(root,'baseline'), E1tag);

panel(D1,E1,E1col,'delta','$\tau$','$\delta(\tau)$','Flux Input, All Shapes',                       fullfile(out,'exp1_delta_vs_tau'));
panel(D1,E1,E1col,'Cs',   '$\tau$','$C_s$','Surface Concentration, All Shapes',                     fullfile(out,'exp1_Cs_vs_tau'));
panel(D1,E1,E1col,'Cavg', '$\tau$','$C_{\mathrm{avg}}$','Average Concentration, All Shapes',        fullfile(out,'exp1_Cavg_vs_tau'));
panel(D1,E1,E1col,'gap',  '$\tau$','$C_{\mathrm{avg}}-C_s$','Nonuniformity, All Shapes',            fullfile(out,'exp1_gap_vs_tau'));
dualPanel(D1,E1,E1col,'Surface (solid) and Average (dashed), All Shapes', fullfile(out,'exp1_Cs_Cavg_vs_tau'));
for tsnap = [2 6 10]
    radialPanel(fullfile(root,'baseline'),E1tag,E1,E1col,tsnap, ...
        sprintf('Internal Profiles at $\\tau = %g$, All Shapes',tsnap), ...
        fullfile(out,sprintf('exp1_C_vs_r_tau%g',tsnap)));
end

%% ============ EXPERIMENT 2 : frequency sweep ===========================
OmegaValues = [2 5 10 20 40 80];
E2tag = arrayfun(@(w) sprintf('sin_Omega_%g',w), OmegaValues, 'UniformOutput',false);
E2lab = arrayfun(@(w) sprintf('omega = %g',w),  OmegaValues, 'UniformOutput',false);
E2col = seqColors(numel(OmegaValues));
D2 = loadSet(fullfile(root,'frequencySweep'), E2tag);

panel(D2,E2lab,E2col,'Cs',   '$\tau$','$C_s$','Surface Concentration vs Frequency',                 fullfile(out,'exp2_Cs_vs_tau'));
panel(D2,E2lab,E2col,'Cavg', '$\tau$','$C_{\mathrm{avg}}$','Average Concentration vs Frequency',    fullfile(out,'exp2_Cavg_vs_tau'));
panel(D2,E2lab,E2col,'gap',  '$\tau$','$C_{\mathrm{avg}}-C_s$','Nonuniformity vs Frequency',        fullfile(out,'exp2_gap_vs_tau'));
dualPanel(D2,E2lab,E2col,'Surface (solid) and Average (dashed) vs Frequency', fullfile(out,'exp2_Cs_Cavg_vs_tau'));
panelWindow(D2,E2lab,E2col,'Cs','$\tau$','$C_s$', ...
    'Surface Concentration, First Unit of $\tau$',[0 1], fullfile(out,'exp2_Cs_vs_tau_zoom'));
for tsnap = [2 10]
    radialPanel(fullfile(root,'frequencySweep'),E2tag,E2lab,E2col,tsnap, ...
        sprintf('Internal Profiles at $\\tau = %g$ vs Frequency',tsnap), ...
        fullfile(out,sprintf('exp2_C_vs_r_tau%g',tsnap)));
end

%% ============ EXPERIMENT 3 : constant diffusivity sweep ================
DV = [0.01 0.03 0.1 0.3 1 3];
E3tag = arrayfun(@(d) sprintf('constDiff_%s',strrep(strtrim(num2str(d)),'.','p')), DV, 'UniformOutput',false);
E3lab = arrayfun(@(d) sprintf('f = %g',d), DV, 'UniformOutput',false);
E3col = seqColors(numel(DV));
D3 = loadSet(fullfile(root,'diffusivitySweep'), E3tag);

panel(D3,E3lab,E3col,'Cs',   '$\tau$','$C_s$','Surface Concentration vs Constant $f$',              fullfile(out,'exp3_Cs_vs_tau'));
panel(D3,E3lab,E3col,'Cavg', '$\tau$','$C_{\mathrm{avg}}$','Average Concentration vs Constant $f$', fullfile(out,'exp3_Cavg_vs_tau'));
panel(D3,E3lab,E3col,'gap',  '$\tau$','$C_{\mathrm{avg}}-C_s$','Nonuniformity vs Constant $f$',     fullfile(out,'exp3_gap_vs_tau'));
dualPanel(D3,E3lab,E3col,'Surface (solid) and Average (dashed) vs Constant $f$', fullfile(out,'exp3_Cs_Cavg_vs_tau'));
for tsnap = [2 10]
    radialPanel(fullfile(root,'diffusivitySweep'),E3tag,E3lab,E3col,tsnap, ...
        sprintf('Internal Profiles at $\\tau = %g$ vs Constant $f$',tsnap), ...
        fullfile(out,sprintf('exp3_C_vs_r_tau%g',tsnap)));
end

%% ============ EXPERIMENT 4 : NMC811 vs constant f(C) ===================
T4  = {'exp4_constFlux_NMC','exp4_constFlux_constDiff_0p1'};
L4  = {'NMC811 f(C)','constant f = 0.1'};
C4  = [0.85 0.33 0.10; 0.00 0.45 0.74];
P4  = loadSet(fullfile(root,'comparisons'), T4);
if numel(P4) == 2
    panel(P4,L4,C4,'Cs',  '$\tau$','$C_s$','Steady Flux: NMC811 vs Constant $f$',                fullfile(out,'exp4_Cs_vs_tau'));
    panel(P4,L4,C4,'Cavg','$\tau$','$C_{\mathrm{avg}}$','Steady Flux: NMC811 vs Constant $f$',   fullfile(out,'exp4_Cavg_vs_tau'));
    panel(P4,L4,C4,'gap', '$\tau$','$C_{\mathrm{avg}}-C_s$','Steady Flux: Nonuniformity',        fullfile(out,'exp4_gap_vs_tau'));

    fh = newFig(); hold on;
    plot(P4{1}.tau, P4{1}.Cs   - P4{2}.Cs,   '-','Color',[0.85 0.33 0.10],'LineWidth',lw,'DisplayName','$C_s$ difference');
    plot(P4{1}.tau, P4{1}.Cavg - P4{2}.Cavg, '-','Color',[0.55 0.10 0.75],'LineWidth',lw,'DisplayName','$C_{\mathrm{avg}}$ difference');
    yline(0,'k-','LineWidth',0.6,'HandleVisibility','off');
    dressIt('$\tau$','NMC811 $-$ constant','Effect of Concentration-Dependent Diffusivity');
    legend('Location','best','Interpreter',interp,'FontName',fontname,'FontSize',11);
    saveIt(fh, fullfile(out,'exp4_difference_vs_tau'));

    for tsnap = [2 10]
        radialPanel(fullfile(root,'comparisons'),T4,L4,C4,tsnap, ...
            sprintf('Steady Flux, Internal Profiles at $\\tau = %g$',tsnap), ...
            fullfile(out,sprintf('exp4_C_vs_r_tau%g',tsnap)));
    end
end

%% ============ EXPERIMENT 5 : trueRandom realisations ===================
Seeds = [30303 101 202 303 404 505];
E5tag = arrayfun(@(s) sprintf('trueRandom_seed_%d',s), Seeds, 'UniformOutput',false);
E5lab = arrayfun(@(s) sprintf('seed %d',s), Seeds, 'UniformOutput',false);
E5col = repmat([0.62 0.66 0.70], numel(Seeds), 1);
D5 = loadSet(fullfile(root,'trueRandom'), E5tag);
if ~isempty(D5)
    bandPlot(D5,'Cs',  '$C_s$','trueRandom: Surface Concentration Across Seeds',            fullfile(out,'exp5_Cs_band'));
    bandPlot(D5,'Cavg','$C_{\mathrm{avg}}$','trueRandom: Average Concentration Across Seeds', fullfile(out,'exp5_Cavg_band'));
    panel(D5,E5lab,E5col,'delta','$\tau$','$\delta(\tau)$','trueRandom: Flux Realisations',  fullfile(out,'exp5_delta_vs_tau'));
end

%% ============ SUMMARY CURVES FROM THE MASTER TABLE =====================
mf = fullfile(root,'tables','master_results.csv');
if exist(mf,'file')
    Tm = readtable(mf);
    expcol = string(Tm.experiment);

    sel = expcol == "2_frequency";
    if any(sel)
        [w,ix] = sort(Tm.Omega(sel));
        pp = Tm.Cs_pp_tail(sel);  pp = pp(ix);
        mg = Tm.maxGap(sel);      mg = mg(ix);
        dp = Tm.depth_max(sel);   dp = dp(ix);

        fh = newFig();
        loglog(w, pp, 'o-','Color',[0.00 0.45 0.74],'LineWidth',lw,'MarkerSize',7, ...
               'MarkerFaceColor',[0.00 0.45 0.74],'DisplayName','$C_s$ peak-to-peak');
        hold on;
        loglog(w, mg, 's--','Color',[0.85 0.33 0.10],'LineWidth',lw,'MarkerSize',7, ...
               'DisplayName','max $C_{\mathrm{avg}}-C_s$');
        dressIt('$\omega$','amplitude','Frequency Response: Amplitude');
        legend('Location','best','Interpreter',interp,'FontName',fontname,'FontSize',11);
        saveIt(fh, fullfile(out,'exp2_frequency_amplitude'));

        fh = newFig();
        semilogx(w, dp, '^-','Color',[0.30 0.55 0.25],'LineWidth',lw,'MarkerSize',8, ...
                 'MarkerFaceColor',[0.30 0.55 0.25],'DisplayName','disturbance depth');
        dressIt('$\omega$','depth (fraction of radius)','Frequency Response: Penetration Depth');
        legend('Location','best','Interpreter',interp,'FontName',fontname,'FontSize',11);
        saveIt(fh, fullfile(out,'exp2_frequency_depth'));
    end

    sel = expcol == "3_constDiffusivity";
    if any(sel)
        [fv,ix] = sort(Tm.D0multiplier(sel));
        mg = Tm.maxGap(sel); mg = mg(ix);
        A  = 0.025022;
        fh = newFig();
        loglog(fv, mg, 'o-','Color',[0.00 0.45 0.74],'LineWidth',lw,'MarkerSize',7, ...
               'MarkerFaceColor',[0.00 0.45 0.74],'DisplayName','measured max gap');
        hold on;
        loglog(fv, A./(5*fv), 's--','Color',[0.85 0.33 0.10],'LineWidth',lw,'MarkerSize',7, ...
               'DisplayName','quasi-steady $A/(5f)$');
        dressIt('$f$ (constant)','$C_{\mathrm{avg}}-C_s$','Nonuniformity vs Constant Diffusivity');
        legend('Location','best','Interpreter',interp,'FontName',fontname,'FontSize',11);
        saveIt(fh, fullfile(out,'exp3_gap_vs_f_summary'));
    end
end

fprintf('\nComparison figures written to %s\n', out);

% =====================================================================
% Helpers (nested, so they can see the style constants above)
% =====================================================================
    function S = loadSet(folder, tags)
        S = {};
        for i = 1:numel(tags)
            fcsv = fullfile(folder,[tags{i} '_timeseries.csv']);
            if ~exist(fcsv,'file')
                fprintf(2,'  missing: %s\n', fcsv);
                continue
            end
            T = readtable(fcsv);
            e = struct('tau',T.tau,'delta',T.delta,'Cs',T.Cs,'Cavg',T.Cavg, ...
                       'gap',T.gap_Cavg_minus_Cs);
            S{end+1} = e; %#ok<AGROW>
        end
    end

    function panel(S, labs, cols, yf, xl, yl, ttl, fname)
        if isempty(S); return; end
        fh = newFig(); hold on;
        for i = 1:numel(S)
            plot(S{i}.tau, S{i}.(yf), '-','Color',cols(i,:),'LineWidth',lw,'DisplayName',labs{i});
        end
        dressIt(xl,yl,ttl);
        legend('Location','eastoutside','Interpreter','none','FontName',fontname,'FontSize',10);
        saveIt(fh,fname);
    end

    function panelWindow(S, labs, cols, yf, xl, yl, ttl, xr, fname)
        if isempty(S); return; end
        fh = newFig(); hold on;
        for i = 1:numel(S)
            plot(S{i}.tau, S{i}.(yf), '-','Color',cols(i,:),'LineWidth',lw,'DisplayName',labs{i});
        end
        dressIt(xl,yl,ttl); xlim(xr);
        legend('Location','eastoutside','Interpreter','none','FontName',fontname,'FontSize',10);
        saveIt(fh,fname);
    end

    function dualPanel(S, labs, cols, ttl, fname)
        if isempty(S); return; end
        fh = newFig(); hold on;
        for i = 1:numel(S)
            plot(S{i}.tau, S{i}.Cs, '-','Color',cols(i,:),'LineWidth',lw,'DisplayName',labs{i});
        end
        for i = 1:numel(S)
            plot(S{i}.tau, S{i}.Cavg, '--','Color',cols(i,:),'LineWidth',lw,'HandleVisibility','off');
        end
        plot(NaN,NaN,'-', 'Color','k','LineWidth',lw,'DisplayName','solid = Cs');
        plot(NaN,NaN,'--','Color','k','LineWidth',lw,'DisplayName','dashed = Cavg');
        dressIt('$\tau$','$C$',ttl);
        legend('Location','eastoutside','Interpreter','none','FontName',fontname,'FontSize',10);
        saveIt(fh,fname);
    end

    function radialPanel(folder, tags, labs, cols, tsnap, ttl, fname)
        fh = newFig(); hold on;
        any_ok = false;
        for i = 1:numel(tags)
            fm = fullfile(folder,[tags{i} '.mat']);
            if ~exist(fm,'file'); continue; end
            L = load(fm,'taupoints','rpoints','C_PDEPE');
            [~,idx] = min(abs(L.taupoints - tsnap));
            plot(L.rpoints, L.C_PDEPE(idx,:), '-','Color',cols(i,:),'LineWidth',lw, ...
                 'DisplayName',labs{i});
            any_ok = true;
            clear L
        end
        if ~any_ok; close(fh); return; end
        dressIt('$r$','$C(r)$',ttl); xlim([0 1]);
        legend('Location','eastoutside','Interpreter','none','FontName',fontname,'FontSize',10);
        saveIt(fh,fname);
    end

    function bandPlot(S, fld, yl, ttl, fname)
        fh = newFig(); hold on;
        n = numel(S);
        Y = zeros(numel(S{1}.tau), n);
        for i = 1:n
            Y(:,i) = S{i}.(fld);
            plot(S{i}.tau, Y(:,i), '-','Color',[0.62 0.66 0.70],'LineWidth',0.9, ...
                 'HandleVisibility','off');
        end
        mu = mean(Y,2); sd = std(Y,0,2);
        tt = S{1}.tau(:);
        fill([tt; flipud(tt)], [mu-sd; flipud(mu+sd)], [0.00 0.45 0.74], ...
             'FaceAlpha',0.18,'EdgeColor','none','DisplayName','mean $\pm$ 1 s.d.');
        plot(tt, mu, '-','Color',[0.00 0.35 0.60],'LineWidth',2.0,'DisplayName','mean');
        dressIt('$\tau$',yl,ttl);
        legend('Location','best','Interpreter',interp,'FontName',fontname,'FontSize',11);
        saveIt(fh,fname);
    end

    function fh = newFig()
        fh = figure('Units','inches','Position',[1 1 figW figH],'Color','w','Visible','off');
        set(fh,'PaperUnits','inches','PaperPosition',[0 0 figW figH],'PaperSize',[figW figH]);
    end

    function dressIt(xl,yl,ttl)
        xlabel(xl,'Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        ylabel(yl,'Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        title(ttl,'Interpreter',interp,'FontName',fontname,'FontSize',title_fs);
        set(gca,'FontName',fontname,'FontSize',tick_fs);
        grid on; box on;
    end

    function saveIt(fh,name)
        exportgraphics(fh,[name '.png'],'Resolution',300);
        exportgraphics(fh,[name '.pdf'],'ContentType','vector');
        close(fh);
    end

    function c = seqColors(n)
        % ordered variable -> sequential palette, dark (low) to light (high)
        base = [0.03 0.19 0.42; 0.03 0.32 0.61; 0.13 0.44 0.71;
                0.26 0.57 0.78; 0.42 0.68 0.84; 0.62 0.79 0.88];
        idx = round(linspace(1,size(base,1),n));
        c = base(idx,:);
    end
end
