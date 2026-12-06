function plotPDEPEPages(taupoints, rpoints, flux_profile, ...
    C_PDEPE, Cavg_PDEPE, Cs_PDEPE, tau_idx, actual_tau, main_title, pStruct)
%PLOTPDEPEPAGES PDEPE-only two-page plotting layout.
%
% Page 1:
%   Row 1: flux profile and diffusivity curve
%   Row 2: surface concentration
%   Row 3: average concentration
%
% Page 2:
%   Row 1: surface concentration with dotted flux background and timestamps
%   Rows 2-3: four PDEPE internal concentration snapshots

    fontname = 'Cambria Math';
    interp = 'latex';
    lnWdt = 2.0;
    tick_fs = 11;
    label_fs = 12;
    title_fs = 13;

    h_gap = 0.08; v_gap = 0.08;
    lf = 0.09; rt = 0.03; bt = 0.07; tp = 0.11;
    fig_w = 18/2.54;

    %% PAGE 1: TIME HISTORIES
    fig_h1 = 20/2.54;
    f1 = figure('Units','inches','Position',[1 1 fig_w fig_h1], 'Color','w');
    set(f1,'PaperUnits','inches','PaperPosition',[0 0 fig_w fig_h1], ...
        'PaperSize',[fig_w fig_h1]);

    subtightplot(3,2,1,[v_gap h_gap],[bt tp],[lf rt]);
    plot(taupoints, flux_profile, 'k-', 'LineWidth', lnWdt-0.5);
    xlabel('$\tau$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    ylabel('$\delta(\tau)$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    title('Flux Profile','Interpreter',interp,'FontName',fontname,'FontSize',title_fs);
    set(gca,'FontName',fontname,'FontSize',tick_fs); grid on;

    subtightplot(3,2,2,[v_gap h_gap],[bt tp],[lf rt]);
    C_operating_min = min(C_PDEPE(:));
    C_operating_max = max(C_PDEPE(:));
    C_plot_min = min(0, floor(C_operating_min*10)/10);
    C_plot_max = max(1, ceil(C_operating_max*10)/10);
    C_grid = linspace(C_plot_min, C_plot_max, 600);
    F_grid = zeros(size(C_grid));
    for kk = 1:length(C_grid)
        [F_grid(kk), ~] = giveFforC(C_grid(kk), pStruct.FvsCprofile, pStruct);
    end

    C_operating_grid = linspace(C_operating_min, C_operating_max, 500);
    F_operating_grid = zeros(size(C_operating_grid));
    for kk = 1:length(C_operating_grid)
        [F_operating_grid(kk), ~] = giveFforC(C_operating_grid(kk), pStruct.FvsCprofile, pStruct);
    end

    plot(C_grid, F_grid, 'Color',[0.15 0.45 0.20], 'LineWidth', lnWdt, ...
        'DisplayName','$f(C)$');
    hold on;
    if C_operating_max > C_operating_min
        plot(C_operating_grid, F_operating_grid, 'Color',[0.85 0.20 0.10], ...
            'LineWidth', lnWdt-0.4, 'DisplayName','PDEPE operated range');
        xline(C_operating_min, '--', 'Color',[0.65 0.45 0.00], ...
            'LineWidth',0.9, 'HandleVisibility','off');
        xline(C_operating_max, '--', 'Color',[0.65 0.45 0.00], ...
            'LineWidth',0.9, 'HandleVisibility','off');
    end
    xlabel('$C$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    ylabel('$f(C)$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    title(sprintf('Diffusivity Profile, $C \\in [%.3g, %.3g]$', ...
        C_operating_min, C_operating_max), ...
        'Interpreter',interp,'FontName',fontname,'FontSize',title_fs);
    legend('Location','best','FontName',fontname,'FontSize',tick_fs,'Interpreter',interp);
    set(gca,'FontName',fontname,'FontSize',tick_fs); grid on;

    subtightplot(3,2,[3 4],[v_gap h_gap],[bt tp],[lf rt]);
    plot(taupoints, Cs_PDEPE, 'b-', 'LineWidth', lnWdt, 'DisplayName','PDEPE');
    xlabel('$\tau$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    ylabel('$C_s$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    title('Surface Concentration','Interpreter',interp,'FontName',fontname,'FontSize',title_fs);
    legend('Location','best','FontName',fontname,'FontSize',tick_fs,'Interpreter','none');
    set(gca,'FontName',fontname,'FontSize',tick_fs); grid on;

    subtightplot(3,2,[5 6],[v_gap h_gap],[bt tp],[lf rt]);
    plot(taupoints, Cavg_PDEPE, 'Color',[0.55 0.10 0.75], ...
        'LineWidth', lnWdt, 'DisplayName','PDEPE');
    xlabel('$\tau$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    ylabel('$C_{\mathrm{avg}}$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    title('Average Concentration','Interpreter',interp,'FontName',fontname,'FontSize',title_fs);
    legend('Location','best','FontName',fontname,'FontSize',tick_fs,'Interpreter','none');
    set(gca,'FontName',fontname,'FontSize',tick_fs); grid on;

    sgtitle(main_title,'FontName',fontname,'FontSize',title_fs);

    %% PAGE 2: TIMESTAMPED SURFACE HISTORY AND INTERNAL PROFILES
    fig_h2 = 28/2.54;
    f2 = figure('Units','inches','Position',[2 1 fig_w fig_h2], 'Color','w');
    set(f2,'PaperUnits','inches','PaperPosition',[0 0 fig_w fig_h2], ...
        'PaperSize',[fig_w fig_h2]);

    nSnapshots = min(numel(tau_idx), 4);

    subtightplot(3,2,[1 2],[v_gap h_gap],[bt tp],[lf rt]);
    yyaxis left;
    plot(taupoints, Cs_PDEPE, 'b-', 'LineWidth', lnWdt, 'DisplayName','PDEPE');
    hold on;
    ylabel('$C_s$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    for pp = 1:nSnapshots
        xline(actual_tau(pp),'--r','LineWidth',1, ...
            'DisplayName',sprintf('tau=%.2f',actual_tau(pp)));
    end
    yyaxis right;
    plot(taupoints, flux_profile, ':', 'Color',[0.45 0.45 0.45], ...
        'LineWidth',1.1,'HandleVisibility','off');
    ylabel('$\delta(\tau)$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname, ...
        'Color',[0.35 0.35 0.35]);
    yyaxis left;
    xlabel('$\tau$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
    title('Surface Concentration with Flux Background','Interpreter',interp, ...
        'FontName',fontname,'FontSize',title_fs);
    legend('Location','best','FontName',fontname,'FontSize',tick_fs,'Interpreter','none');
    set(gca,'FontName',fontname,'FontSize',tick_fs); grid on;

    for pp = 1:nSnapshots
        subtightplot(3,2,pp+2,[v_gap h_gap],[bt tp],[lf rt]);
        plot(rpoints, C_PDEPE(tau_idx(pp),:), 'b-', ...
            'LineWidth', lnWdt, 'DisplayName','PDEPE');
        xlabel('$r$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        ylabel('$C(r)$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        title(sprintf('$C(r)$ at $\\tau=%.4f$',actual_tau(pp)), ...
            'Interpreter',interp,'FontName',fontname,'FontSize',title_fs);
        legend('Location','best','FontName',fontname,'FontSize',tick_fs,'Interpreter','none');
        set(gca,'FontName',fontname,'FontSize',tick_fs); grid on;
    end

    sgtitle([main_title ' | Internal Profiles'],'FontName',fontname,'FontSize',title_fs);
end
