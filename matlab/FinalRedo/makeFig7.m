%% Figure 7 (compact layout for the report), from Results/exp5_lorenz/exp5_lorenz.mat
S = load(fullfile('Results', 'exp5_lorenz', 'exp5_lorenz.mat'));
L = S.L;  lam = S.lam;  cn = {'A', 'C2', 'C4'};
titles = {'A: exact', 'C2: 2nd order', 'C4: 4th order'};
fig = figure('Color', 'w', 'Position', [100 100 760 430], 'Visible', 'off');
for c = 1:3
    D = L.(cn{c});  M = D.M;  mo = D.modelOfLam;
    Etr = [M(mo).Etrain];  Edv = [M(mo).Edv];
    Es1 = arrayfun(@(m) m.Esim(2), M(mo));  Es1(~isfinite(Es1)) = NaN;  nT = [M(mo).nTerms];
    x0 = 0.09 + (c-1)*0.305;
    ax1 = axes('Position', [x0 0.42 0.26 0.46]);
    loglog(lam, Etr, '-', 'Color', [0 0 0], 'LineWidth', 1.3); hold on;
    loglog(lam, Edv, '-', 'Color', [0.20 0.45 0.80], 'LineWidth', 1.3);
    loglog(lam, Es1, '-', 'Color', [0.90 0.40 0.15], 'LineWidth', 1.3);
    set(ax1, 'XDir', 'reverse', 'XTickLabel', [], 'FontSize', 9); grid on;
    xline(10^(-1/4), ':', 'LineWidth', 1.2);  xlim([min(lam) max(lam)]);  ylim([1e-16 10]);
    set(ax1, 'YTick', 10.^(-15:5:0));
    title(titles{c}, 'FontSize', 10);  if c == 1; ylabel('relative error (fraction)'); end
    ax2 = axes('Position', [x0 0.13 0.26 0.20]);
    semilogx(lam, nT, 'k-', 'LineWidth', 1.2); hold on; set(ax2, 'XDir', 'reverse', 'FontSize', 9); grid on;
    xline(10^(-1/4), ':', 'LineWidth', 1.2);  xlim([min(lam) max(lam)]);  ylim([0 60]);
    set(ax2, 'XTick', [1e-10 1e-5 1]);
    xlabel('\lambda (decreasing \rightarrow)');  if c == 1; ylabel('terms'); end
end
lg = legend(ax1, {'E_{train}', 'E_{dv}', 'E_{sim}(T=1)'}, 'Orientation', 'horizontal', 'FontSize', 9);
lg.Position = [0.30 0.935 0.42 0.06];  lg.Box = 'off';
saveFig(fig, fullfile('Results', 'exp5_lorenz', 'fig7_lorenz_errors_compact'));
close(fig);
disp('Figure 7 compact done');
