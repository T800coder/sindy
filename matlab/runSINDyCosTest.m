function S = runSINDyCosTest()
%RUNSINDYCOSTEST  SINDy for dCs/dtau, trained on sine fluxes, tested on cosine fluxes.
%
% f = 1. Library = the terms of the Galerkin model: {Cs, Cavg, delta}.
% Training : 20 PDE runs, delta = A sin(omega tau), omega log-spaced 0.5 to 200.
%            Same time step (0.005) and length (tau 0 to 25) for every omega,
%            so every run gives 5001 points. dCs/dtau from second-order finite
%            differences. All runs stacked as they are (no weighting).
%            STLSQ (stlsqSINDy.m), threshold on the raw coefficients, lambda
%            swept from 1e-3 to 10^2.5.
% Testing  : PDE runs with delta = A cos(omega tau) at
%            omega = 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 100, 200
%            (Results/galerkin/cos_runs.mat, made by runGalerkinCosTest).
%            Every model is solved with dCavg/dtau = -3 delta from Cs = Cavg = 1.
% Outputs  : Results/sindy/  sindy_models.csv, sindy_cos_errors.csv (Galerkin and
%            SINDy errors side by side), best_lambda.csv, best_lambda.png/.pdf

here   = fileparts(mfilename('fullpath'));
outDir = fullfile(here,'Results','sindy');   if ~exist(outDir,'dir'); mkdir(outDir); end
galDir = fullfile(here,'Results','galerkin'); if ~exist(galDir,'dir'); mkdir(galDir); end
f = 1;
trainOm = logspace(log10(0.5), log10(200), 20);
testOm  = [0.5 1 2 3 5 10 20 30 50 100 200];

%% ---- data -------------------------------------------------------------
dtTrain = 0.005;  tauTrain = 25;
sinFile = fullfile(outDir,'sin_runs_dt0p005_T25.mat');
if exist(sinFile,'file'); load(sinFile,'sinRuns'); else; sinRuns = struct([]); end
for om = trainOm
    if ~isempty(sinRuns) && any(abs([sinRuns.omega]-om) < 1e-6); continue; end
    R = solvePDERun(om, f, 'sin', dtTrain, tauTrain);
    if isempty(sinRuns); sinRuns = R; else; sinRuns(end+1) = R; end %#ok<AGROW>
    save(sinFile,'sinRuns');
end
cosFile = fullfile(galDir,'cos_runs.mat');
if exist(cosFile,'file'); load(cosFile,'runs'); else; runs = struct([]); end
for om = testOm
    if ~isempty(runs) && any(abs([runs.omega]-om) < 1e-9); continue; end
    R = solvePDERun(om, f, 'cos');
    if isempty(runs); runs = R; else; runs(end+1) = R; end %#ok<AGROW>
    save(cosFile,'runs');
end
A = sinRuns(1).A;

%% ---- training matrix ----------------------------------------------------
Th = []; y = [];
for k = 1:numel(sinRuns)
    r = sinRuns(k);
    dCs = ddt2(r.Cs, r.tau);
    dlt = A*sin(r.omega*r.tau);
    Th  = [Th; r.Cs r.Cavg dlt]; %#ok<AGROW>
    y   = [y;  dCs]; %#ok<AGROW>
end

%% ---- lambda sweep: distinct models ----------------------------------------
lams = logspace(-3, 2.5, 221);
models = struct('xi',{},'lo',{},'hi',{});
for lam = lams
    xi = stlsqSINDy(Th, y, lam, 10);
    if ~isempty(models) && max(abs(xi - models(end).xi)) < 1e-10
        models(end).hi = lam;
    else
        models(end+1) = struct('xi',xi,'lo',lam,'hi',lam); %#ok<AGROW>
    end
end
fprintf('\nModels found (dCs/dtau = a1 Cs + a2 Cavg + a3 delta):\n');
for j = 1:numel(models)
    fprintf('  lambda %.3g to %.3g :  %+9.4f Cs  %+9.4f Cavg  %+9.4f delta\n', ...
        models(j).lo, models(j).hi, models(j).xi);
end

%% ---- testing on cos runs ------------------------------------------------
gal = [-35; 35; -10];
nT = numel(testOm);  nM = numel(models);
relM = inf(nT, nM);
G = zeros(nT,5);  Sx = zeros(nT,5);  best = zeros(nT,3);
for i = 1:nT
    om = testOm(i);  R = runs(abs([runs.omega]-om) < 1e-9);
    G(i,:) = errs(simModel(gal, R, A), R);
    for j = 1:nM
        if any(models(j).xi); e = errs(simModel(models(j).xi, R, A), R); relM(i,j) = e(4); end
    end
    [~, jb] = min(relM(i,:));
    best(i,:) = [models(jb).lo models(jb).hi relM(i,jb)];
    Sx(i,:) = errs(simModel(models(1).xi, R, A), R);     % smallest-lambda model
end

T = table(testOm(:), G(:,1), Sx(:,1), G(:,2), Sx(:,2), G(:,3), Sx(:,3), ...
          100*G(:,4), 100*Sx(:,4), 100*G(:,5), 100*Sx(:,5), ...
    'VariableNames', {'omega','maxErr_Gal','maxErr_SINDy','maxErrLast2_Gal','maxErrLast2_SINDy', ...
    'rmsErr_Gal','rmsErr_SINDy','relErr_Gal_pct','relErr_SINDy_pct', ...
    'relErrLast2_Gal_pct','relErrLast2_SINDy_pct'});
disp(T);
writetable(T, fullfile(outDir,'sindy_cos_errors.csv'));
B = table(testOm(:), best(:,1), best(:,2), 100*best(:,3), ...
    'VariableNames', {'omega','bestLambda_min','bestLambda_max','relErr_pct'});
disp(B);
writetable(B, fullfile(outDir,'best_lambda.csv'));
Mt = table((1:nM)', [models.lo]', [models.hi]', arrayfun(@(m) m.xi(1), models)', ...
    arrayfun(@(m) m.xi(2), models)', arrayfun(@(m) m.xi(3), models)', ...
    'VariableNames', {'model','lambda_min','lambda_max','coef_Cs','coef_Cavg','coef_delta'});
writetable(Mt, fullfile(outDir,'sindy_models.csv'));

fig = figure('Color','w','Position',[100 100 620 300]); hold on; box on; grid on;
for i = 1:nT
    plot([testOm(i) testOm(i)], best(i,1:2), '-', 'Color',[0.12 0.23 0.45], 'LineWidth',5);
end
set(gca,'XScale','log','YScale','log'); ylim([5e-4 500]);
xlabel('test frequency \omega (cos flux)'); ylabel('\lambda giving lowest error');
title('Best \lambda at each test frequency (bar = whole range of best \lambda)');
exportgraphics(fig, fullfile(outDir,'best_lambda.png'),'Resolution',300);
exportgraphics(fig, fullfile(outDir,'best_lambda.pdf'),'ContentType','vector');

S = struct('models',models,'T',T,'B',B);
end

% =========================================================================
function Cs = simModel(xi, R, A)
om  = R.omega;
rhs = @(t,Y) [ -3*A*cos(om*t) ; xi(1)*Y(2) + xi(2)*Y(1) + xi(3)*A*cos(om*t) ];
ev  = @(t,Y) deal(10 - abs(Y(2)-1), 1, 0);
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'Events',ev);
[tt, Y] = ode15s(rhs, R.tau, [1;1], opts);
if numel(tt) ~= numel(R.tau); Cs = []; else; Cs = Y(:,2); end
end

function e = errs(Cs, R)
% [max|err|, max|err| last 2 periods, RMS err, RMS/p-p, RMS/p-p last 2 periods]
if isempty(Cs); e = inf(1,5); return; end
d = Cs - R.Cs;  P = 2*pi/R.omega;  m = R.tau >= R.tau(end) - 2*P;
e = [max(abs(d)), max(abs(d(m))), sqrt(mean(d.^2)), ...
     sqrt(mean(d.^2))/(max(R.Cs)-min(R.Cs)), sqrt(mean(d(m).^2))/(max(R.Cs(m))-min(R.Cs(m)))];
end

function d = ddt2(x, t)
h = t(2) - t(1);  d = zeros(size(x));
d(2:end-1) = (x(3:end) - x(1:end-2)) / (2*h);
d(1)   = (-3*x(1) + 4*x(2) - x(3)) / (2*h);
d(end) = ( 3*x(end) - 4*x(end-1) + x(end-2)) / (2*h);
end
