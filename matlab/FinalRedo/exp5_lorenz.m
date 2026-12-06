%% Experiment 5, part 1: SINDy check on the Lorenz system (report Section 8.2)
% S1 (Table 7 and text) and S-F1 (Figure 7).
outDir = fullfile('Results', 'exp5_lorenz');  if ~exist(outDir, 'dir'); mkdir(outDir); end
sig = 10; rho = 28; bet = 8/3;
flor = @(t, x) [sig*(x(2) - x(1)); x(1)*(rho - x(3)) - x(2); x(1)*x(2) - bet*x(3)];
fvec = @(X) [sig*(X(:,2) - X(:,1)), X(:,1).*(rho - X(:,3)) - X(:,2), X(:,1).*X(:,2) - bet*X(:,3)];
oTrue = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
dt = 0.001;
fprintf('Lorenz: training run ...\n');
[~, Xtr] = ode45(flor, 0:dt:100, [-8; 7; 27], oTrue);
valStart  = [5 -5 20; -3 4 30; 8 8 15];
testStart = [1 -1 25; -6 6 18; 10 3 32];
tv = (0:dt:20)';
Xval = cell(3, 1);  Xtest = cell(3, 1);
for v = 1:3
    [~, Xval{v}]  = ode45(flor, tv, valStart(v, :)',  oTrue);
    [~, Xtest{v}] = ode45(flor, tv, testStart(v, :)', oTrue);
end
[ThTr, E, names] = poolPolyE(Xtr, 5, {'x', 'y', 'z'});
p = size(E, 1);                                   % 56
XiTrue = zeros(p, 3);
row = @(e) find(all(E == e, 2));
XiTrue(row([1 0 0]), 1) = -sig;  XiTrue(row([0 1 0]), 1) = sig;
XiTrue(row([1 0 0]), 2) = rho;   XiTrue(row([0 1 0]), 2) = -1;  XiTrue(row([1 0 1]), 2) = -1;
XiTrue(row([0 0 1]), 3) = -bet;  XiTrue(row([1 1 0]), 3) = 1;
trueSupp = XiTrue ~= 0;

lam = 10.^((6:-1:-48)/4);                         % 10^1.5 down to 1e-12
Tsim = [0.5 1 2];
caseNames = {'A', 'C2', 'C4'};
L = struct();
for c = 1:3
    t0 = tic;
    % ---- derivatives (training, validation, test) by the case's method ----
    [Th, dX] = libAndDeriv(Xtr, E, dt, c, fvec);
    ThV = cell(3,1); dXV = cell(3,1); ThT = cell(3,1); dXT = cell(3,1);
    for v = 1:3
        [ThV{v}, dXV{v}] = libAndDeriv(Xval{v},  E, dt, c, fvec);
        [ThT{v}, dXT{v}] = libAndDeriv(Xtest{v}, E, dt, c, fvec);
    end
    % ---- sweep -----------------------------------------------------------
    keys = {};  M = struct('Xi', {}, 'lams', {});
    modelOfLam = zeros(size(lam));
    for i = 1:numel(lam)
        Xi = stlsq10(Th, dX, lam(i), 10);
        key = sprintf('%d', Xi(:) ~= 0);
        j = find(strcmp(keys, key));
        if isempty(j)
            keys{end+1} = key; %#ok<SAGROW>
            j = numel(keys);  M(j).Xi = Xi;  M(j).lams = lam(i);
        else
            M(j).lams(end+1) = lam(i);
        end
        modelOfLam(i) = j;
    end
    % ---- score every distinct model ----------------------------------------
    nM = numel(M);
    for j = 1:nM
        Xi = M(j).Xi;  S = Xi ~= 0;
        M(j).lamMax = max(M(j).lams);  M(j).lamMin = min(M(j).lams);
        M(j).nTerms = nnz(S);  M(j).nWrong = nnz(S & ~trueSupp);  M(j).nMissing = nnz(~S & trueSupp);
        M(j).isTrue = isequal(S, trueSupp);
        M(j).Etrain = varErr(Th*Xi, dX);
        e = zeros(3,1);
        for v = 1:3; e(v) = varErr(ThV{v}*Xi, dXV{v}); end
        M(j).Edv = mean(e);
        M(j).Esim = simErr(Xi, E, valStart, Xval, tv, Tsim);
        M(j).maxCoefErr = max(abs(Xi(:) - XiTrue(:)));
    end
    % ---- rules ----------------------------------------------------------------
    [~, ord] = sort([M.lamMax], 'descend');  M = M(ord);
    stable = arrayfun(@(m) isfinite(m.Esim(end)), M);
    R = struct();
    errNames = {'Edv', 'Esim1'};
    for q = 1:2
        if q == 1; err = [M.Edv]; else; err = arrayfun(@(m) m.Esim(2), M); end
        lamM = [M.lamMax];  fin = isfinite(err);  Emin = min(err(fin));
        pick = @(mask) find(mask & fin, 1, 'first');      % models ordered by largest lambda
        R.(errNames{q}).R1 = pick(err <= 1.1*Emin);
        R.(errNames{q}).R2 = pick(err <= 10*Emin);
        R.(errNames{q}).R3 = pick(err < 1e-3);
        R.(errNames{q}).R4 = ruleR4(err, stable);
        %#ok<*NASGU>
    end
    iR4 = R.Edv.R4;
    % ---- test runs: R4 model and the true equations ------------------------
    et = zeros(3,2);
    for v = 1:3
        et(v,1) = varErr(ThT{v}*M(iR4).Xi, dXT{v});
        et(v,2) = varErr(ThT{v}*XiTrue,    dXT{v});
    end
    EsimTestR4   = simErr(M(iR4).Xi, E, testStart, Xtest, tv, 1);
    EsimTestTrue = simErr(XiTrue,    E, testStart, Xtest, tv, 1);
    L.(caseNames{c}) = struct('M', M, 'R', R, 'modelOfLam', modelOfLam(:)', 'iR4', iR4, ...
        'EdvTestR4', mean(et(:,1)), 'EdvTestTrue', mean(et(:,2)), 'EsimTestR4', EsimTestR4, 'EsimTestTrue', EsimTestTrue);
    % lambda-by-lambda record (for the figure) in the sorted model numbering
    [~, invOrd] = sort(ord);  L.(caseNames{c}).modelOfLam = invOrd(modelOfLam);
    fprintf('Lorenz case %s: %d distinct models, R4 -> %d terms (%d wrong), lambda %.3g  (%.0f s)\n', ...
        caseNames{c}, nM, M(iR4).nTerms, M(iR4).nWrong, M(iR4).lamMax, toc(t0));
end
saveData(fullfile(outDir, 'exp5_lorenz.mat'), 'L', L, 'lam', lam, 'E', E, 'names', names, 'XiTrue', XiTrue);

% ---- Table 7 and the numbers quoted in the text ---------------------------
fid = fopen(fullfile(outDir, 'table7_lorenz.csv'), 'w');
fprintf(fid, 'case,error,R1,R2,R3,R4,lambda_true_min,lambda_true_max,maxCoefErr_R4,lambda_R4\n');
for c = 1:3
    S = L.(caseNames{c});  M = S.M;
    tr = find([M.isTrue]);
    lamT = [M(tr).lams];
    for q = 1:2
        rr = S.R.(errNames{q});
        f = @(i) sprintf('%d (%d)', M(i).nTerms, M(i).nWrong);
        fprintf(fid, '%s,%s,%s,%s,%s,%s,%.3g,%.3g,%.2e,%.3g\n', caseNames{c}, errNames{q}, f(rr.R1), f(rr.R2), f(rr.R3), f(rr.R4), ...
            min(lamT), max(lamT), M(S.iR4).maxCoefErr, M(S.iR4).lamMax);
    end
end
fclose(fid);
fid = fopen(fullfile(outDir, 'lorenz_text_numbers.txt'), 'w');
for c = 1:3
    S = L.(caseNames{c});  M = S.M;  Xi = M(S.iR4).Xi;
    fprintf(fid, 'Case %s: R4 model coefficients (nonzero):\n', caseNames{c});
    for k = 1:3
        nz = find(Xi(:,k));
        for jj = nz'; fprintf(fid, '   eq %d  %-6s %.6f\n', k, names{jj}, Xi(jj,k)); end
    end
    fprintf(fid, '   test E_dv: R4 %.2e   true eqs %.2e ;  test E_sim(T=1): R4 %.2e   true eqs %.2e\n', ...
        S.EdvTestR4, S.EdvTestTrue, S.EsimTestR4, S.EsimTestTrue);
end
fclose(fid);
% full sweep tables
for c = 1:3
    S = L.(caseNames{c});  M = S.M;
    fid = fopen(fullfile(outDir, sprintf('sweep_%s.csv', caseNames{c})), 'w');
    fprintf(fid, 'lambda_max,lambda_min,terms,wrong,missing,Etrain,Edv,Esim_T0.5,Esim_T1,Esim_T2\n');
    for j = 1:numel(M)
        fprintf(fid, '%.3g,%.3g,%d,%d,%d,%.3e,%.3e,%.3e,%.3e,%.3e\n', M(j).lamMax, M(j).lamMin, M(j).nTerms, M(j).nWrong, ...
            M(j).nMissing, M(j).Etrain, M(j).Edv, M(j).Esim);
    end
    fclose(fid);
end

% ---- Figure 7 (S-F1) --------------------------------------------------------
fig = figure('Color', 'w', 'Position', [100 100 1200 520], 'Visible', 'off');
titles = {'A: exact derivative', 'C2: 2nd-order differences', 'C4: 4th-order differences'};
for c = 1:3
    S = L.(caseNames{c});  M = S.M;  mo = S.modelOfLam;
    Etr = [M(mo).Etrain];  Edv = [M(mo).Edv];  Es1 = arrayfun(@(m) m.Esim(2), M(mo));  Es1(~isfinite(Es1)) = NaN;
    nT = [M(mo).nTerms];
    ax1 = axes('Position', [0.06 + (c-1)*0.32, 0.40, 0.26, 0.52]);
    loglog(lam, Etr, '-', 'Color', [0 0 0], 'LineWidth', 1.4); hold on;
    loglog(lam, Edv, '-', 'Color', [0.20 0.45 0.80], 'LineWidth', 1.4);
    loglog(lam, Es1, '-', 'Color', [0.90 0.40 0.15], 'LineWidth', 1.4);
    set(ax1, 'XDir', 'reverse', 'XTickLabel', [], 'XScale', 'log', 'YScale', 'log'); grid on;
    xline(10^(-1/4), ':', 'LineWidth', 1.2);
    title(titles{c}); if c == 1; ylabel('relative error (fraction)'); end
    if c == 3; legend({'E_{train}', 'E_{dv}', 'E_{sim}(T=1)'}, 'Location', 'southwest'); end
    xlim([min(lam) max(lam)]);
    ax2 = axes('Position', [0.06 + (c-1)*0.32, 0.10, 0.26, 0.24]);
    semilogx(lam, nT, 'k-', 'LineWidth', 1.2); set(ax2, 'XDir', 'reverse'); grid on; hold on;
    xline(10^(-1/4), ':', 'LineWidth', 1.2);
    xlim([min(lam) max(lam)]); xlabel('\lambda (decreasing \rightarrow)'); if c == 1; ylabel('terms'); end
end
saveFig(fig, fullfile(outDir, 'fig7_lorenz_errors'));
close(fig);
fprintf('Experiment 5 (Lorenz) done.\n');

