% PDEPE-only solver for collecting reaction-diffusion solution data.
% This script solves the spherical particle PDE and plots:
%   1) input flux profile
%   2) diffusivity profile
%   3) surface concentration
%   4) average concentration

clear;
clc;

%% Model and simulation parameters
pStruct.FvsCprofile           = 'nmc811AMIDRFitted5'; %diffusivity profile
pStruct.Deltavstauprofile     = 'testCrate';          %flux profile
pStruct.C0vsrprofile          = 'const';               
pStruct.DeltaIsZeroForSeconds = 20;
pStruct.Compress              = 1;
pStruct.R                     = 2e-6;
pStruct.c0                    = 51554;
pStruct.D0                    = 2e-14;
pStruct.D0multiplier          = 1e-1; %there was smth where changing this value affects smth
pStruct.j0                    = 4.3e-6;
pStruct.CrateMultiplier       = 3;
pStruct.CrateMultiplierNegative = 0.7;
pStruct.C0                    = 1;
pStruct.RelTol                = 1e-9;
pStruct.AbsTol                = 1e-9;
pStruct.MaxStep               = 1e-2;
pStruct.rNodes                = 1000;
pStruct.tNodes                = 2000;
pStruct.tauMax                = 10;

% Fixed seed keeps trueRandom repeatable for ML dataset generation.
pStruct.TrueRandomSeed        = 30303;
pStruct.TrueRandomTauMax      = pStruct.tauMax;

% Four timestamps used for internal concentration snapshots on page 2.
tau_plot = [2.0 4.0 6.0 8.0];

%% Meshes
rpoints = linspace(0, 1, pStruct.rNodes);
pStruct.rpoints = rpoints;

tpoints = linspace(0, pStruct.tauMax * (pStruct.R^2/pStruct.D0), pStruct.tNodes);
taupoints = (pStruct.D0/pStruct.R^2) * tpoints;
pStruct.taupoints = taupoints;

%% PDEPE solve
fprintf('Solving PDEPE for profile "%s"...\n', pStruct.Deltavstauprofile);
[C_PDEPE, pdepe_time] = givePDEPESol(rpoints, taupoints, pStruct);
fprintf('PDEPE done. Runtime = %.2f s\n\n', pdepe_time);

%% Post-processing
Npts = length(taupoints);
Cs_PDEPE = C_PDEPE(:,end);
Cavg_PDEPE = zeros(Npts, 1);
flux_profile = zeros(Npts, 1);

for tt = 1:Npts
    Cavg_PDEPE(tt) = 3 * trapz(rpoints, C_PDEPE(tt,:) .* rpoints.^2);
    flux_profile(tt) = giveDeltafortau(taupoints(tt), pStruct.Deltavstauprofile, pStruct);
end

C_min = min(C_PDEPE(:));
C_max = max(C_PDEPE(:));

tau_plot = tau_plot(:).';
nTauPlot = min(numel(tau_plot), 4);
tau_idx = zeros(1, nTauPlot);
actual_tau = zeros(1, nTauPlot);
for pp = 1:nTauPlot
    [~, tau_idx(pp)] = min(abs(taupoints - tau_plot(pp)));
    actual_tau(pp) = taupoints(tau_idx(pp));
end

fprintf('Concentration range: [%.6g, %.6g]\n', C_min, C_max);
fprintf('Surface C range:     [%.6g, %.6g]\n', min(Cs_PDEPE), max(Cs_PDEPE));
fprintf('Average C range:     [%.6g, %.6g]\n', min(Cavg_PDEPE), max(Cavg_PDEPE));
fprintf('Flux range:          [%.6g, %.6g]\n', min(flux_profile), max(flux_profile));

%% Plots
main_title = sprintf('PDEPE Solution | %s', pStruct.Deltavstauprofile);
if pStruct.Deltavstauprofile == "trueRandom"
    main_title = sprintf('%s | seed %d', main_title, pStruct.TrueRandomSeed);
end

plotPDEPEPages(taupoints, rpoints, flux_profile, ...
    C_PDEPE, Cavg_PDEPE, Cs_PDEPE, tau_idx, actual_tau, main_title, pStruct);

%% Data variables kept in workspace for ML export
% taupoints      : nondimensional time grid
% rpoints        : nondimensional radius grid
% C_PDEPE        : concentration matrix, size length(taupoints)-by-length(rpoints)
% Cs_PDEPE       : surface concentration time series
% Cavg_PDEPE     : volume-average concentration time series
% flux_profile   : input flux time series
