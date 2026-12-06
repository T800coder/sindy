%% Figure 6 (report layout), from Results/exp4/exp4_galerkin.mat
S = load(fullfile('Results', 'exp4', 'exp4_galerkin.mat'));  G = S.G;  om = [G.omega];
ws = [3 30];
for p = 1:2
    k = find(om == ws(p));  tau = G(k).tau;  m = tau >= tau(end) - 2*G(k).P;
    fig = figure('Color', 'w', 'Position', [100 100 560 300], 'Visible', 'off'); hold on; box on; grid on;
    plot(tau(m), G(k).CsPDE(m), '-',  'Color', [0.12 0.23 0.45], 'LineWidth', 2.2, 'DisplayName', 'PDE');
    plot(tau(m), G(k).CsGal(m), '--', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.8, 'DisplayName', 'Galerkin model');
    xlabel('\tau'); ylabel('C_s'); xlim([tau(find(m, 1)) tau(end)]); set(gca, 'FontSize', 10);
    title(sprintf('Cosine flux, \\omega = %g, f = 1 (last two periods)', ws(p)), 'FontSize', 10);
    legend('Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
    saveFig(fig, fullfile('Results', 'exp4', sprintf('fig6_galerkin_w%d', ws(p))));
    close(fig);
end
disp('Figure 6 done');
