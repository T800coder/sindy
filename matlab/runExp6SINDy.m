function S = runExp6SINDy()
%RUNEXP6SINDY  Experiment 6: SINDy for dCs/dtau, constant f = 1, sine flux.
%
% Part 1  PDE data. 20 training runs (omega log-spaced 0.5 to 200) and
%         2 hold-out runs (omega = 3 and 30). delta = A sin(omega tau).
%         Run length tauMax = max(10, 5 periods). Time step = min(0.005,
%         period/100). Only tau, Cs, Cavg, delta, ddelta, dCs/dtau are kept.
%         Runs already in Results/exp6/exp6_data.mat are not solved again.
% Part 2  Libraries
%           L1 = {Cs, Cavg, delta}
%           L2 = {Cs, Cavg, delta, ddelta}
%         (L3 with quadratic terms was dropped: badly conditioned.)
%         Each run has equal weight. STLSQ (exp6STLSQ.m) over a lambda sweep.
% Part 3  Each model found is solved on the hold-out runs, starting from
%         Cs = Cavg = 1, with dCavg/dtau = -3 delta. Error = RMS(Cs - Cs_PDE)
%         divided by the peak-to-peak of Cs_PDE. The quartic model
%         (runQuarticModel.m) is
%         solved on the same runs.
%
% Output: Results/exp6/exp6_sindy.mat, exp6_sindy_table.csv,
%         exp6_knee.png / .pdf. The table is also printed.

outDir = fullfile('Results','exp6');
if ~exist(outDir,'dir'); mkdir(outDir); end
dataFile = fullfile(outDir,'exp6_data.mat');

f     = 1;
train = logspace(log10(0.5), log10(200), 20);
test  = [3 30];

%% ---- Part 1: PDE data -------------------------------------------------
if exist(dataFile,'file'); load(dataFile,'runs'); else; runs = struct([]); end
allOm  = [train test];
isTest = [false(1,numel(train)) true(1,numel(test))];
for k = 1:numel(allOm)
    om = allOm(k);
    if ~isempty(runs) && any(abs([runs.omega]-om) < 1e-9); continue; end
    R = solveSineRun(om, f);
    R.isTest = isTest(k);
    if isempty(runs); runs = R; else; runs(end+1) = R; end %#ok<AGROW>
    save(dataFile,'runs');
end
A = runs(1).A;
trainRuns = runs(~[runs.isTest]);  [~,i] = sort([trainRuns.omega]); trainRuns = trainRuns(i);
testRuns  = runs( [runs.isTest]);  [~,i] = sort([testRuns.omega]);  testRuns  = testRuns(i);

%% ---- reference models on the hold-out runs ----------------------------
for k = 1:numel(testRuns)
    T  = testRuns(k);
    Q  = runQuarticModel(T.tau, @(t) A*sin(T.omega*t), @(t) A*T.omega*cos(T.omega*t), f, 1, 1);
    REF.quartic(k)   = relErr(Q.Cs,  T.Cs);
end
fprintf('\nHold-out errors of the quartic model (RMS / peak-to-peak):\n');
for k = 1:numel(testRuns)
    fprintf('  omega = %g : quartic %.3e\n', testRuns(k).omega, REF.quartic(k));
end

%% ---- Part 2 and 3: SINDy sweep ----------------------------------------
LIBS = { 'L1', {'Cs','Cavg','delta'};
         'L2', {'Cs','Cavg','delta','ddelta'} };
lams = logspace(-5, 0.5, 120);

rowsOut = {};
for L = 1:size(LIBS,1)
    libName = LIBS{L,1};  names = LIBS{L,2};
    [Th, y] = buildWeighted(trainRuns, names);
    condL = cond(Th ./ sqrt(sum(Th.^2,1)));
    fprintf('\n=== %s   cond(scaled library) = %.2e\n', libName, condL);
    lastKey = '';
    for lam = lams
        xi  = exp6STLSQ(Th, y, lam);
        key = mat2str(find(xi ~= 0)');
        if strcmp(key, lastKey)
            rowsOut{end}.lam_max = lam;   % same model, extend its lambda range
            continue
        end
        lastKey = key;
        r.lib        = libName;
        r.lam_min    = lam;  r.lam_max = lam;
        r.nterms     = nnz(xi);
        r.xi         = xi;
        r.names      = names;
        r.trainResid = norm(Th*xi - y)/norm(y);
        for k = 1:numel(testRuns)
            r.testErr(k) = relErr(simulateModel(names, xi, testRuns(k), A), testRuns(k).Cs);
        end
        r.cond = condL;
        rowsOut{end+1} = r; %#ok<AGROW>
    end
end

% print
for j = 1:numel(rowsOut)
    r = rowsOut{j};
    terms = '';
    for m = find(r.xi ~= 0)'
        terms = [terms sprintf('%+.4g %s  ', r.xi(m), r.names{m})]; %#ok<AGROW>
    end
    fprintf('%s | lam %.1e-%.1e | %2d terms | train %.2e | test w=3: %.2e  w=30: %.2e\n      %s\n', ...
        r.lib, r.lam_min, r.lam_max, r.nterms, r.trainResid, r.testErr(1), r.testErr(2), terms);
end

%% ---- save -------------------------------------------------------------
S = struct('rows',{rowsOut}, 'REF',REF, 'train',train, 'test',test, 'f',f, 'A',A);
save(fullfile(outDir,'exp6_sindy.mat'),'S');

lib = {}; lmin = []; lmax = []; nt = []; tr = []; e3 = []; e30 = []; eq = {};
for j = 1:numel(rowsOut)
    r = rowsOut{j};
    lib{end+1} = r.lib; lmin(end+1) = r.lam_min; lmax(end+1) = r.lam_max; %#ok<AGROW>
    nt(end+1) = r.nterms; tr(end+1) = r.trainResid; %#ok<AGROW>
    e3(end+1) = r.testErr(1); e30(end+1) = r.testErr(2); %#ok<AGROW>
    s = '';
    for m = find(r.xi ~= 0)'; s = [s sprintf('%+.6g %s ', r.xi(m), r.names{m})]; end %#ok<AGROW>
    eq{end+1} = strtrim(s); %#ok<AGROW>
end
writetable(table(lib', lmin', lmax', nt', tr', e3', e30', eq', 'VariableNames', ...
    {'library','lambda_min','lambda_max','n_terms','train_residual', ...
     'holdout_err_w3','holdout_err_w30','dCs_dtau'}), fullfile(outDir,'exp6_sindy_table.csv'));

%% ---- figure: error vs number of terms ---------------------------------
fig = figure('Color','w','Position',[100 100 700 320]);
cols = {[0.12 0.47 0.71], [0.84 0.15 0.16]};
for L = 1:size(LIBS,1)
    subplot(1,size(LIBS,1),L); hold on; box on; grid on;
    rr = rowsOut(cellfun(@(r) strcmp(r.lib, LIBS{L,1}), rowsOut));
    n  = cellfun(@(r) r.nterms, rr);
    semilogy(n, cellfun(@(r) r.trainResid, rr), 'ko-', 'DisplayName','training residual');
    for k = 1:2
        e = cellfun(@(r) r.testErr(k), rr);  e(~isfinite(e)) = NaN;
        semilogy(n, e, 's-', 'Color',cols{k}, 'DisplayName',sprintf('hold-out \\omega = %g', test(k)));
        yline(REF.quartic(k),   '-.', 'Color',cols{k}, 'HandleVisibility','off');
    end
    set(gca,'YScale','log'); xticks(unique(n));
    title(LIBS{L,1}); xlabel('number of terms');
    if L == 1; ylabel('relative error'); legend('Location','northeast','FontSize',7); end
end
annotation('textbox',[0 0 1 0.06],'String', ...
    'dash-dot: quartic model    (same colour = same hold-out \omega)', ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',8);
exportgraphics(fig, fullfile(outDir,'exp6_knee.png'),'Resolution',300);
exportgraphics(fig, fullfile(outDir,'exp6_knee.pdf'),'ContentType','vector');
end

% =========================================================================
function R = solveSineRun(om, f)
% Same parameter set as runOneCase.m, with constant f and a sine flux.
p.FvsCprofile             = 'const';
p.Deltavstauprofile       = 'sin';
p.C0vsrprofile            = 'const';
p.DeltaIsZeroForSeconds   = 0;
p.Compress                = 1;
p.R                       = 2e-6;
p.c0                      = 51554;
p.D0                      = 2e-14;
p.D0multiplier            = f;
p.j0                      = 4.3e-6;
p.CrateMultiplier         = 3;
p.CrateMultiplierNegative = 0.7;
p.C0                      = 1;
p.RelTol                  = 1e-9;
p.AbsTol                  = 1e-9;
p.MaxStep                 = 1e-2;
p.rNodes                  = 1000;
p.Omega                   = om;
p.TrueRandomSeed          = 30303;

P       = 2*pi/om;
tauMax  = max(10, 5*P);
dt      = min(0.005, P/100);
N       = ceil(tauMax/dt) + 1;
p.tauMax = tauMax;  p.tNodes = N;  p.TrueRandomTauMax = tauMax;

rpoints   = linspace(0, 1, p.rNodes);   p.rpoints = rpoints;
taupoints = linspace(0, tauMax, N);     p.taupoints = taupoints;

fprintf('omega = %8.3f   tauMax = %6.2f   N = %6d ... ', om, tauMax, N);
clear giveDeltafortau
[C, tSolve] = givePDEPESol(rpoints, taupoints, p);
fprintf('%.1f s\n', tSolve);

R.omega = om;
R.tau   = taupoints(:);
R.Cs    = C(:,end);
R.Cavg  = 3*trapz(rpoints, C .* rpoints.^2, 2);
delta0  = p.j0*p.R/(p.D0*p.c0);
R.A     = p.CrateMultiplier*delta0;
R.delta = R.A*sin(om*R.tau);
R.ddelta= R.A*om*cos(om*R.tau);
R.dCs   = ddt2(R.Cs, R.tau);
R.isTest = false;
end

% -------------------------------------------------------------------------
function d = ddt2(x, t)
% Second-order finite difference on a uniform grid (central inside,
% one-sided second order at both ends).
h = t(2) - t(1);
d = zeros(size(x));
d(2:end-1) = (x(3:end) - x(1:end-2)) / (2*h);
d(1)   = (-3*x(1) + 4*x(2) - x(3)) / (2*h);
d(end) = ( 3*x(end) - 4*x(end-1) + x(end-2)) / (2*h);
end

% -------------------------------------------------------------------------
function c = libCols(names, Cs, Ca, d, dd)
c = zeros(numel(Cs), numel(names));
for m = 1:numel(names)
    switch names{m}
        case 'Cs',         c(:,m) = Cs;
        case 'Cavg',       c(:,m) = Ca;
        case 'delta',      c(:,m) = d;
        case 'ddelta',     c(:,m) = dd;
        case '1',          c(:,m) = 1;
        case 'Cs^2',       c(:,m) = Cs.^2;
        case 'Cs*Cavg',    c(:,m) = Cs.*Ca;
        case 'Cavg^2',     c(:,m) = Ca.^2;
        case 'Cs*delta',   c(:,m) = Cs.*d;
        case 'Cavg*delta', c(:,m) = Ca.*d;
        case 'delta^2',    c(:,m) = d.^2;
    end
end
end

% -------------------------------------------------------------------------
function [Th, y] = buildWeighted(runs, names)
% Equal weight per run: each run's rows are divided by
% rms(dCs/dtau of that run) * sqrt(number of points in that run).
Th = []; y = [];
for k = 1:numel(runs)
    r = runs(k);
    w = 1/(sqrt(mean(r.dCs.^2)) * sqrt(numel(r.tau)));
    Th = [Th; w*libCols(names, r.Cs, r.Cavg, r.delta, r.ddelta)]; %#ok<AGROW>
    y  = [y;  w*r.dCs]; %#ok<AGROW>
end
end

% -------------------------------------------------------------------------
function Cs = simulateModel(names, xi, T, A)
% dCavg/dtau = -3 delta ; dCs/dtau = SINDy model. Start from Cs = Cavg = 1.
% Returns [] if the solution blows up.
om  = T.omega;
rhs = @(t,Y) [ -3*A*sin(om*t) ;
               libCols(names, Y(2), Y(1), A*sin(om*t), A*om*cos(om*t)) * xi ];
ev  = @(t,Y) deal(10 - abs(Y(2)-1), 1, 0);
opts = odeset('RelTol',1e-9,'AbsTol',1e-11,'Events',ev);
[tt, Y] = ode15s(rhs, T.tau, [1;1], opts);
if numel(tt) ~= numel(T.tau); Cs = []; else; Cs = Y(:,2); end
end

% -------------------------------------------------------------------------
function e = relErr(Cm, Cp)
if isempty(Cm) || any(~isfinite(Cm)); e = Inf; return; end
e = sqrt(mean((Cm(:) - Cp(:)).^2)) / (max(Cp) - min(Cp));
end
