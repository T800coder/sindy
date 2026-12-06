function T = runGalerkinCosTest()
%RUNGALERKINCOSTEST  Galerkin model against the PDE for cos(omega tau) fluxes.
%
% Constant f = 1. Flux delta = A cos(omega tau) at
%   omega = 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 100, 200.
% Run length tauMax = max(10, 5 periods); time step min(0.005, period/100).
% The PDE is solved with pdepe through givePDEPESol (same settings as
% runOneCase.m). PDE runs are saved in Results/galerkin/cos_runs.mat and are
% not solved again if that file already holds them (the SINDy step reuses them).
%
% Errors in Cs (Galerkin minus PDE):
%   maxAbsErr      max |Cs_G - Cs_PDE| over the whole run
%   maxAbsErr_last2  max |Cs_G - Cs_PDE| over the last two periods
%   rmsErr         RMS(Cs_G - Cs_PDE) over the whole run
%   relErr_full    rmsErr / peak-to-peak of Cs_PDE (whole run)
%   relErr_last2   same, over the last two periods only
%
% Output: Results/galerkin/galerkin_cos_errors.csv and .mat; table printed.

here   = fileparts(mfilename('fullpath'));
outDir = fullfile(here,'Results','galerkin');
if ~exist(outDir,'dir'); mkdir(outDir); end
runFile = fullfile(outDir,'cos_runs.mat');

f      = 1;
omegas = [0.5 1 2 3 5 10 20 30 50 100 200];

%% ---- PDE runs (cos flux) ----------------------------------------------
if exist(runFile,'file'); load(runFile,'runs'); else; runs = struct([]); end
for om = omegas
    if ~isempty(runs) && any(abs([runs.omega]-om) < 1e-9); continue; end
    R = solveRun(om, f, 'cos');
    if isempty(runs); runs = R; else; runs(end+1) = R; end %#ok<AGROW>
    save(runFile,'runs');
end

%% ---- Galerkin model and errors ----------------------------------------
n = numel(omegas);
period = zeros(n,1); tauMax = zeros(n,1); N = zeros(n,1);
CsP_min = zeros(n,1); CsP_max = zeros(n,1); CsG_min = zeros(n,1); CsG_max = zeros(n,1);
maxAbsErr = zeros(n,1); maxAbsErr_last2 = zeros(n,1); rmsErr = zeros(n,1); relErr_full = zeros(n,1); relErr_last2 = zeros(n,1);
massErr = zeros(n,1);
for i = 1:n
    om = omegas(i);
    R  = runs(abs([runs.omega]-om) < 1e-9);
    A  = R.A;
    G  = runGalerkinModel(R.tau, @(t) A*cos(om*t), f, 1, 1);

    e  = G.Cs - R.Cs;
    P  = 2*pi/om;  m = R.tau >= R.tau(end) - 2*P;
    period(i) = P;  tauMax(i) = R.tau(end);  N(i) = numel(R.tau);
    CsP_min(i) = min(R.Cs);  CsP_max(i) = max(R.Cs);
    CsG_min(i) = min(G.Cs);  CsG_max(i) = max(G.Cs);
    maxAbsErr(i)    = max(abs(e));
    maxAbsErr_last2(i) = max(abs(e(m)));
    rmsErr(i)       = sqrt(mean(e.^2));
    relErr_full(i)  = rmsErr(i) / (CsP_max(i) - CsP_min(i));
    relErr_last2(i) = sqrt(mean(e(m).^2)) / (max(R.Cs(m)) - min(R.Cs(m)));
    massErr(i)      = max(abs(R.Cavg - (1 - 3*A*sin(om*R.tau)/om)));   % PDE check
end

T = table(omegas(:), period, tauMax, N, CsP_min, CsP_max, CsG_min, CsG_max, ...
          maxAbsErr, maxAbsErr_last2, rmsErr, 100*relErr_full, 100*relErr_last2, massErr, ...
    'VariableNames', {'omega','period','tauMax','N','Cs_PDE_min','Cs_PDE_max', ...
    'Cs_Gal_min','Cs_Gal_max','maxAbsErr','maxAbsErr_last2','rmsErr','relErr_full_pct', ...
    'relErr_last2_pct','PDE_massBalanceErr'});
disp(T);
writetable(T, fullfile(outDir,'galerkin_cos_errors.csv'));
save(fullfile(outDir,'galerkin_cos_errors.mat'),'T');
end

% =========================================================================
function R = solveRun(om, f, profile)
% Same parameter set as runOneCase.m, constant f, sin or cos flux.
p.FvsCprofile             = 'const';
p.Deltavstauprofile       = profile;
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

P      = 2*pi/om;
tauMax = max(10, 5*P);
dt     = min(0.005, P/100);
N      = ceil(tauMax/dt) + 1;
p.tauMax = tauMax;  p.tNodes = N;  p.TrueRandomTauMax = tauMax;

rpoints   = linspace(0, 1, p.rNodes);   p.rpoints   = rpoints;
taupoints = linspace(0, tauMax, N);     p.taupoints = taupoints;

fprintf('%s  omega = %8.3f   tauMax = %6.2f   N = %6d ... ', profile, om, tauMax, N);
clear giveDeltafortau
[C, tSolve] = givePDEPESol(rpoints, taupoints, p);
fprintf('%.1f s\n', tSolve);

R.omega   = om;
R.profile = profile;
R.tau     = taupoints(:);
R.Cs      = C(:,end);
R.Cavg    = 3*trapz(rpoints, C .* rpoints.^2, 2);
R.A       = p.CrateMultiplier * p.j0*p.R/(p.D0*p.c0);
end
