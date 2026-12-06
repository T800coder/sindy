function makeFig2()
%MAKEFIG2  Figure 2 of the report (Experiment 1), redrawn with one colour
% per flux shape, the same in every panel, and a single shared key.
% Reads the saved Experiment 1 runs in ../Results/baseline; nothing is solved.

here = fileparts(mfilename('fullpath'));
src  = fullfile(here,'..','Results','baseline');
out  = fullfile(here,'Results','report_figs');
if ~exist(out,'dir'); mkdir(out); end

fontname = 'Cambria Math'; interp = 'latex';
lw = 1.6; tick_fs = 11; label_fs = 14;

names = {'const','stepUp','linear','linearDown','sin','cos'};
cols  = [0.00 0.45 0.74;    % const       blue
         0.85 0.33 0.10;    % stepUp      orange
         0.47 0.67 0.19;    % linear      green
         0.49 0.18 0.56;    % linearDown  purple
         0.96 0.66 0.66;    % sin         light red
         0.72 0.72 0.72];   % cos         light grey

% sin and cos are drawn first and thinner, so that their fast oscillations
% do not hide the other four curves
order = [5 6 1 2 3 4];
lwOf  = @(j) lw - 0.6*(j >= 5);

% ---- time series --------------------------------------------------------
S = cell(1,numel(names));
for i = 1:numel(names)
    T = readtable(fullfile(src,['exp1_' names{i} '_timeseries.csv']));
    S{i} = struct('tau',T.tau,'delta',T.delta,'Cs',T.Cs,'Cavg',T.Cavg);
end
timePanel('delta','$\delta(\tau)$', fullfile(out,'fig2a_delta'));
timePanel('Cs',   '$C_s$',          fullfile(out,'fig2b_Cs'));
timePanel('Cavg', '$C_{\mathrm{avg}}$', fullfile(out,'fig2c_Cavg'));

% ---- radial profiles ----------------------------------------------------
snaps = [2 6 10]; lett = 'def';
R = cell(numel(names),numel(snaps));
for i = 1:numel(names)
    L = load(fullfile(src,['exp1_' names{i} '.mat']),'taupoints','rpoints','C_PDEPE');
    rg = L.rpoints;
    for k = 1:numel(snaps)
        [~,idx] = min(abs(L.taupoints - snaps(k)));
        R{i,k} = L.C_PDEPE(idx,:);
        fprintf('%-10s tau=%5.2f  C(0)=%.4f  C(1)=%.4f\n', names{i}, L.taupoints(idx), R{i,k}(1), R{i,k}(end));
    end
end
% same y-range in d, e, f so the three times can be compared
yl = [min(cellfun(@min,R(:))) max(cellfun(@max,R(:)))];
yl = yl + [-0.03 0.03]*diff(yl);
for k = 1:numel(snaps)
    fh = newFig(); hold on;
    for i = order
        plot(rg, R{i,k}, '-','Color',cols(i,:),'LineWidth',lwOf(i));
    end
    dressIt('$r$','$C(r)$'); xlim([0 1]); ylim(yl);
    saveIt(fh, fullfile(out,sprintf('fig2%s_C_vs_r_tau%g',lett(k),snaps(k))));
end

% ---- the single key -----------------------------------------------------
fh = figure('Units','centimeters','Position',[2 2 8 8],'Color','w','Visible','off');
ax = axes(fh); hold(ax,'on');
for i = 1:numel(names)
    plot(ax, NaN, NaN, '-','Color',cols(i,:),'LineWidth',2.4,'DisplayName',names{i});
end
axis(ax,'off');
lg = legend(ax,'Location','west','Interpreter','none','FontName',fontname,'FontSize',13);
lg.Box = 'on';
saveIt(fh, fullfile(out,'fig2_key'));

% ---- slide version: flux and C_s stacked, one small key on top ---------
fh = figure('Units','centimeters','Position',[2 2 14 13],'Color','w','Visible','off');
tl = tiledlayout(fh,2,1,'TileSpacing','compact','Padding','compact');
fl = {'delta','Cs'};  yl2 = {'$\delta(\tau)$','$C_s$'};
for p = 1:2
    ax = nexttile(tl); hold(ax,'on');
    h = gobjects(1,numel(names));
    for j = order
        h(j) = plot(ax, S{j}.tau, S{j}.(fl{p}), '-','Color',cols(j,:),'LineWidth',lwOf(j),'DisplayName',names{j});
    end
    ylabel(ax, yl2{p},'Interpreter',interp,'FontSize',label_fs);
    set(ax,'FontName',fontname,'FontSize',tick_fs); grid(ax,'on'); box(ax,'on'); xlim(ax,[0 10]);
    if p == 1
        lg = legend(ax, h, 'Interpreter','none','FontName',fontname,'FontSize',9,'NumColumns',6,'Box','off');
        lg.Layout.Tile = 'north';
        set(ax,'XTickLabel',[]);
    end
end
xlabel(tl,'$\tau$','Interpreter',interp,'FontSize',label_fs);
saveIt(fh, fullfile(out,'fig2_slide'));

fprintf('Figure 2 panels written to %s\n', out);

    function timePanel(fld, ylab, fname)
        fh = newFig(); hold on;
        for j = order
            plot(S{j}.tau, S{j}.(fld), '-','Color',cols(j,:),'LineWidth',lwOf(j));
        end
        dressIt('$\tau$', ylab); xlim([0 10]);
        saveIt(fh, fname);
    end
    function fh = newFig()
        fh = figure('Units','centimeters','Position',[2 2 9 7],'Color','w','Visible','off');
    end
    function dressIt(xl, ylab)
        xlabel(xl,'Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        ylabel(ylab,'Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        set(gca,'FontName',fontname,'FontSize',tick_fs); grid on; box on;
    end
    function saveIt(fh, name)
        exportgraphics(fh,[name '.png'],'Resolution',300);
        close(fh);
    end
end
