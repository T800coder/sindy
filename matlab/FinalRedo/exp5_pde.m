%% Experiment 5, parts 2-3: SINDy on the PDE (report Sections 8.3 and 8.4)
% S2 (Table 9 and the step-4 check), S3 (Table 10, multisine test),
% S4 (Table 11, cross-test) and S-F2 (Figure 8).
outDir = fullfile('Results', 'exp5_pde');  if ~exist(outDir, 'dir'); mkdir(outDir); end
A   = 3 * 4.3e-6 * 2e-6 / (2e-14 * 51554);
om  = [0.1 1 10 100];
aMS = [0.82 0.74 0.75; 0.54 0.91 0.82; 0.91 0.53 0.69; 0.62 0.97 0.53];
pMS = [4.62 3.09 0.48; 1.24 3.70 5.63; 4.99 2.70 4.75; 1.31 0.81 2.65];
lam = 10.^((12:-1:-24)/4);                     % 1e3 down to 1e-6
xiGal = [-35 35 -10];
valNames = {'cos', 'sinLate', 'sinPh', 'cosPh'};
D = struct();
for k = 1:numel(om)
    w = om(k);  P = 2*pi/w;  dt = P/200;  ms = min(1e-2, P/20);  t0 = tic;
    % ---- PDE runs ---------------------------------------------------------
    fSin   = @(t) A*sin(w*t);
    fCos   = @(t) A*cos(w*t);
    fSinPh = @(t) A*sin(w*t + pi/4);
    fCosPh = @(t) A*cos(w*t + pi/4);
    raw    = @(t) aMS(k,1)*sin(w/2*t + pMS(k,1)) + aMS(k,2)*sin(w*t + pMS(k,2)) + aMS(k,3)*sin(2*w*t + pMS(k,3));
    tf     = linspace(0, 10*P, 200001)';
    s      = A / max(abs(raw(tf)));
    fMS    = @(t) s*raw(t);
    tau15 = (0:3000)'*dt;  tau10 = (0:2000)'*dt;
    Rtr  = pdeRun(fSin,   tau15, ms);
    V(1) = pdeRun(fCos,   tau10, ms);
    V(2) = struct('tau', Rtr.tau(1001:end), 'Cs', Rtr.Cs(1001:end), 'Cavg', Rtr.Cavg(1001:end), 'delta', Rtr.delta(1001:end));
    V(3) = pdeRun(fSinPh, tau10, ms);
    V(4) = pdeRun(fCosPh, tau10, ms);
    Tst  = pdeRun(fMS,    tau10, ms);
    vFun = {fCos, fSin, fSinPh, fCosPh};
    % ---- training data (first 5 periods) ------------------------------------
    it = (1:1001)';
    ThTr = [Rtr.Cs(it) Rtr.Cavg(it) Rtr.delta(it)];
    dTr  = dC2(Rtr.Cs(it), dt);
    % ---- sweep ----------------------------------------------------------------
    keys = {};  M = struct('xi', {}, 'lams', {});
    for i = 1:numel(lam)
        xi = stlsq10(ThTr, dTr, lam(i), 10);
        key = sprintf('%d', xi ~= 0);  j = find(strcmp(keys, key));
        if isempty(j); keys{end+1} = key; j = numel(keys); M(j).xi = xi; M(j).lams = lam(i); %#ok<SAGROW>
        else; M(j).lams(end+1) = lam(i); end
    end
    for j = 1:numel(M)
        xi = M(j).xi(:)';  M(j).lamMax = max(M(j).lams);  M(j).lamMin = min(M(j).lams);
        M(j).Etrain = 100*relErr(ThTr*xi', dTr);
        Esim = zeros(1,4);  Edv = zeros(1,4);  ok = true(1,4);
        for v = 1:4
            ThV = [V(v).Cs V(v).Cavg V(v).delta];
            Edv(v) = 100*relErr(ThV*xi', dC2(V(v).Cs, dt));
            [CsM, ~, ok(v)] = modelRun(xi, vFun{v}, V(v).tau, V(v).Cs(1), V(v).Cavg(1), ms);
            if ok(v); Esim(v) = 100*relErr(CsM, V(v).Cs); else; Esim(v) = Inf; end
        end
        M(j).Esim = Esim;  M(j).Edv = Edv;  M(j).stable = all(ok);
        M(j).EsimStack = mean(Esim);  M(j).EdvStack = mean(Edv);
    end
    [~, ord] = sort([M.lamMax], 'descend');  M = M(ord);
    st = [M.stable];
    iSel = ruleR4([M.EsimStack], st);
    picks = struct();
    for v = 1:4; picks.(['Esim_' valNames{v}]) = ruleR4(arrayfun(@(m) m.Esim(v), M), st); end
    picks.EsimStack = iSel;
    picks.EdvStack  = ruleR4([M.EdvStack], st);
    picks.EdvStack_noStep4 = ruleR4([M.EdvStack], true(size(st)));
    xiSel = M(iSel).xi(:)';  supp = xiSel ~= 0;
    % ---- Table 10: refit the selected model with other derivatives ---------
    [d4, i4] = dCentral(Rtr.Cs(it), dt, 4);
    [d2d, i2d] = dCentral(Rtr.Cs(it), dt, 2);
    xiC4 = zeros(1,3);  xiC4(supp)  = (ThTr(i4, supp)  \ d4)';
    xiC2d = zeros(1,3); xiC2d(supp) = (ThTr(i2d, supp) \ d2d)';
    % ---- test: random multisine, whole run -------------------------------------
    CsG = modelRun(xiGal, fMS, Tst.tau, 1, 1, ms);
    CsS = modelRun(xiSel, fMS, Tst.tau, 1, 1, ms);
    D(k).omega = w;  D(k).P = P;  D(k).dt = dt;  D(k).s = s;  D(k).M = M;  D(k).iSel = iSel;  D(k).picks = picks;
    D(k).xiSel = xiSel;  D(k).xiC4 = xiC4;  D(k).xiC2drop = xiC2d;  D(k).lamSel = M(iSel).lamMax;
    D(k).testTau = Tst.tau;  D(k).testCsPDE = Tst.Cs;  D(k).testCsGal = CsG;  D(k).testCsSINDy = CsS;
    D(k).testEsimGal = 100*relErr(CsG, Tst.Cs);  D(k).testEsimSINDy = 100*relErr(CsS, Tst.Cs);
    D(k).cos = V(1);
    fprintf('Exp5 PDE omega %6.1f: %d models, R4 -> [%.3f %.3f %.3f] at lambda %.3g  (%.0f s)\n', ...
        w, numel(M), xiSel, D(k).lamSel, toc(t0));
    clear V
end

% ---- S4: cross-test on the cosine runs, last period -------------------------
models = [xiGal; vertcat(D.xiSel)];
modelNames = {'Galerkin', 'SINDy, trained at 0.1', 'SINDy, trained at 1', 'SINDy, trained at 10', 'SINDy, trained at 100'};
X = zeros(size(models,1), numel(om), 2);
for j = 1:numel(om)
    w = om(j);  P = 2*pi/w;  c = D(j).cos;  last = c.tau >= c.tau(end) - P;  ms = min(1e-2, P/20);
    for m = 1:size(models,1)
        Cs = modelRun(models(m,:), @(t) A*cos(w*t), c.tau, 1, 1, ms);
        err = Cs(last) - c.Cs(last);
        X(m,j,1) = 100*sqrt(mean(err.^2)) / (max(c.Cs(last)) - min(c.Cs(last)));
        gap = c.Cs(last) - c.Cavg(last);
        X(m,j,2) = 100*sqrt(mean(err.^2)) / (max(gap) - min(gap));
    end
end
saveData(fullfile(outDir, 'exp5_pde.mat'), 'D', D, 'X', X, 'om', om, 'lam', lam);

% ---- tables -------------------------------------------------------------------
fid = fopen(fullfile(outDir, 'table9_models.csv'), 'w');
fprintf(fid, 'omega,lambda_min,lambda_max,xi_Cs,xi_Cavg,xi_delta,stable,Esim_stack_pct,Edv_stack_pct,Etrain_pct,selected_R4\n');
for k = 1:numel(D)
    for j = 1:numel(D(k).M)
        m = D(k).M(j);
        fprintf(fid, '%g,%.3g,%.3g,%.3f,%.3f,%.3f,%d,%.3g,%.3g,%.3g,%d\n', D(k).omega, m.lamMin, m.lamMax, m.xi, m.stable, ...
            m.EsimStack, m.EdvStack, m.Etrain, j == D(k).iSel);
    end
end
fclose(fid);
fid = fopen(fullfile(outDir, 'step4_check.txt'), 'w');
for k = 1:numel(D)
    fprintf(fid, 'omega %g:\n', D(k).omega);
    fn = fieldnames(D(k).picks);
    for q = 1:numel(fn)
        i = D(k).picks.(fn{q});  m = D(k).M(i);
        fprintf(fid, '   %-18s -> [%.3f %.3f %.3f]  stable %d\n', fn{q}, m.xi, m.stable);
    end
end
fclose(fid);
fid = fopen(fullfile(outDir, 'table10_coefficients.csv'), 'w');
fprintf(fid, 'omega,lambda_sel,xi1_C2,xi1_C4,xi1_C2drop,xi2_C2,xi3_C2,xi3_C4,xi3_C2drop,testEsim_Galerkin_pct,testEsim_SINDy_pct,multisine_s\n');
for k = 1:numel(D)
    fprintf(fid, '%g,%.3g,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3e,%.3e,%.5f\n', D(k).omega, D(k).lamSel, D(k).xiSel(1), D(k).xiC4(1), ...
        D(k).xiC2drop(1), D(k).xiSel(2), D(k).xiSel(3), D(k).xiC4(3), D(k).xiC2drop(3), D(k).testEsimGal, D(k).testEsimSINDy, D(k).s);
end
fclose(fid);
fid = fopen(fullfile(outDir, 'table11_crosstest.csv'), 'w');
fprintf(fid, 'model,Cs_0.1,gap_0.1,Cs_1,gap_1,Cs_10,gap_10,Cs_100,gap_100\n');
for m = 1:size(models,1)
    fprintf(fid, '%s', modelNames{m});
    for j = 1:numel(om); fprintf(fid, ',%.3g,%.3g', X(m,j,1), X(m,j,2)); end
    fprintf(fid, '\n');
end
fclose(fid);

% ---- Figure 8 (S-F2) ----------------------------------------------------------
fig = figure('Color', 'w', 'Position', [100 100 1100 400], 'Visible', 'off');
ws = [1 100];
for p = 1:2
    k = find(om == ws(p));  tP = D(k).testTau / D(k).P;  m = tP >= 8;
    subplot(1, 2, p); hold on; box on; grid on;
    plot(tP(m), D(k).testCsPDE(m),   '-',  'Color', [0.15 0.15 0.15], 'LineWidth', 3.0, 'DisplayName', 'PDE');
    plot(tP(m), D(k).testCsGal(m),   '-',  'Color', [0.90 0.40 0.15], 'LineWidth', 1.4, 'DisplayName', 'Galerkin');
    plot(tP(m), D(k).testCsSINDy(m), '--', 'Color', [0.20 0.45 0.80], 'LineWidth', 1.8, 'DisplayName', 'SINDy, trained at the same \omega');
    xlabel('\tau/P'); ylabel('C_s'); xlim([8 10]);
    title(sprintf('test input, \\omega = %g (last two periods)', ws(p)));
    if p == 1; legend('Location', 'best'); end
end
saveFig(fig, fullfile(outDir, 'fig8_multisine_test'));
close(fig);
fprintf('Experiment 5 (PDE) done.\n');
