function makeFig4()
%MAKEFIG4  Figure 4 of the report (Experiment 2): C(r) at tau = 2, 6, 10,
% redrawn taller so that it fills the column beside the inferences.
% Reads the saved runs in ../Results/frequencySweep; nothing is solved.

here = fileparts(mfilename('fullpath'));
src  = fullfile(here,'..','Results','frequencySweep');
out  = fullfile(here,'Results','report_figs');
if ~exist(out,'dir'); mkdir(out); end

fontname = 'Cambria Math'; interp = 'latex';
lw = 1.6; tick_fs = 11; label_fs = 14;

W     = [2 5 10 20 40 80];
snaps = [2 6 10];
base  = [0.03 0.19 0.42; 0.03 0.32 0.61; 0.13 0.44 0.71;
         0.26 0.57 0.78; 0.42 0.68 0.84; 0.62 0.79 0.88];   % darker = lower omega

R = cell(numel(W),numel(snaps));
for i = 1:numel(W)
    L = load(fullfile(src,sprintf('sin_Omega_%g.mat',W(i))),'taupoints','rpoints','C_PDEPE');
    rg = L.rpoints;
    for k = 1:numel(snaps)
        [~,idx] = min(abs(L.taupoints - snaps(k)));
        R{i,k} = L.C_PDEPE(idx,:);
    end
end

fh = figure('Units','centimeters','Position',[2 2 13 15],'Color','w','Visible','off');
t  = tiledlayout(fh,numel(snaps),1,'TileSpacing','compact','Padding','compact');
for k = 1:numel(snaps)
    ax = nexttile(t); hold(ax,'on');
    for i = 1:numel(W)
        plot(ax, rg, R{i,k}, '-','Color',base(i,:), ...
             'LineWidth', lw + 0.9*(numel(W)-i)/(numel(W)-1), ...
             'DisplayName', sprintf('$\\omega = %g$',W(i)));
    end
    title(ax, sprintf('$\\tau = %g$',snaps(k)),'Interpreter',interp, ...
          'FontName',fontname,'FontSize',label_fs-1);
    set(ax,'FontName',fontname,'FontSize',tick_fs); grid(ax,'on'); box(ax,'on'); xlim(ax,[0 1]);
    if k == 1
        lg = legend(ax,'Interpreter',interp,'FontName',fontname,'FontSize',11,'NumColumns',3);
        lg.Layout.Tile = 'north';
    end
end
xlabel(t,'$r$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
ylabel(t,'$C(r)$','Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
exportgraphics(fh, fullfile(out,'fig4_exp2_C_vs_r.png'),'Resolution',300);
close(fh);
fprintf('Figure 4 written to %s\n', out);
end
