%% Experiment 4: Galerkin model against the PDE (report Section 7)
% G1 (Table 6), G2 (periodicity check) and G-F1 (Figure 6).
% delta = A cos(omega tau), f = 1, tau_max = max(10, 5 periods),
% time step min(0.005, period/100), PDE by pdepe (1000 radial points).
outDir = fullfile('Results', 'exp4');  if ~exist(outDir, 'dir'); mkdir(outDir); end
A  = 3 * 4.3e-6 * 2e-6 / (2e-14 * 51554);           % 0.025022
om = [0.5 1 2 3 5 10 20 30 50 100 200];
G  = struct([]);
for k = 1:numel(om)
    w = om(k);  P = 2*pi/w;
    tauMax = max(10, 5*P);  dt = min(0.005, P/100);
    N = ceil(tauMax/dt) + 1;  tau = linspace(0, tauMax, N)';
    ms = min(1e-2, P/20);
    dfun = @(t) A*cos(w*t);
    t0 = tic;
    R = pdeRun(dfun, tau, ms);
    [CsG, CavgG] = modelRun([-35 35 -10], dfun, tau, 1, 1, ms);
    last  = tau >= tau(end) - P;
    last2 = tau >= tau(end) - 2*P;
    G(k).omega   = w;  G(k).P = P;  G(k).tau = tau;  G(k).CsPDE = R.Cs;  G(k).CavgPDE = R.Cavg;
    G(k).CsGal   = CsG;  G(k).CavgGal = CavgG;
    G(k).rangePDE   = [min(R.Cs) max(R.Cs)];
    G(k).rangeGal   = [min(CsG) max(CsG)];
    G(k).band       = max(R.Cs(last)) - min(R.Cs(last));
    G(k).rmsAbs     = sqrt(mean((CsG(last) - R.Cs(last)).^2));
    G(k).relWhole   = 100*relErr(CsG, R.Cs);
    G(k).relLast    = 100*relErr(CsG(last), R.Cs(last));
    G(k).relLast2   = 100*relErr(CsG(last2), R.Cs(last2));
    % periodicity: max |Cs(tau) - Cs(tau - P)| over the last period
    CsShift = interp1(tau, R.Cs, tau(last) - P, 'spline');
    G(k).periodDiff = max(abs(R.Cs(last) - CsShift));
    fprintf('Exp4 omega %6.1f  N %6d  Rel last %.4f %%  (%.0f s)\n', w, N, G(k).relLast, toc(t0));
end
saveData(fullfile(outDir, 'exp4_galerkin.mat'), 'G', G, 'A', A);

% ---- Table 6 -----------------------------------------------------------
fid = fopen(fullfile(outDir, 'table6_galerkin.csv'), 'w');
fprintf(fid, 'omega,CsPDE_min_whole,CsPDE_max_whole,CsGal_min_whole,CsGal_max_whole,band_last,rmsAbs_last,Rel_whole_pct,Rel_last_pct\n');
for k = 1:numel(G)
    fprintf(fid, '%g,%.5f,%.5f,%.5f,%.5f,%.4f,%.3e,%.3f,%.4f\n', G(k).omega, G(k).rangePDE, G(k).rangeGal, ...
        G(k).band, G(k).rmsAbs, G(k).relWhole, G(k).relLast);
end
fclose(fid);
% ---- G2: periodicity -----------------------------------------------------
fid = fopen(fullfile(outDir, 'G2_periodicity.csv'), 'w');
fprintf(fid, 'omega,maxPeriodDiff,Rel_last2_pct,Rel_last_pct\n');
for w = [0.5 3 30 200]
    k = find(om == w);
    fprintf(fid, '%g,%.2e,%.4f,%.4f\n', w, G(k).periodDiff, G(k).relLast2, G(k).relLast);
end
fclose(fid);

% ---- Figure 6 (G-F1) ----------------------------------------------------
fig = figure('Color', 'w', 'Position', [100 100 1000 360], 'Visible', 'off');
ws = [3 30];
for p = 1:2
    k = find(om == ws(p));  tau = G(k).tau;  m = tau >= tau(end) - 2*G(k).P;
    subplot(1, 2, p); hold on; box on; grid on;
    plot(tau(m), G(k).CsPDE(m), '-',  'Color', [0.12 0.23 0.45], 'LineWidth', 2.2, 'DisplayName', 'PDE');
    plot(tau(m), G(k).CsGal(m), '--', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.8, 'DisplayName', 'Galerkin model');
    xlabel('\tau'); ylabel('C_s'); xlim([tau(find(m, 1)) tau(end)]);
    title(sprintf('Cosine flux, \\omega = %g, f = 1 (last two periods)', ws(p)));
    legend('Location', 'best');
end
saveFig(fig, fullfile(outDir, 'fig6_galerkin_w3_w30'));
close(fig);
fprintf('Experiment 4 done.\n');
