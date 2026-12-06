function M = runOneCase(opts)
%RUNONECASE  Solve one PDE case, save all data, emit figures, return metrics.
%
%   M = runOneCase(opts)
%
% Written 2026-09-24. The original solver (givePDEPESol / giveDeltafortau /
% giveFforC / giveC0forr) is used unchanged; this file only drives it.
%
% opts fields (all optional except tag and outDir):
%   .tag                 string used for every output filename
%   .outDir              folder to write into
%   .Deltavstauprofile   flux profile name          (default 'sin')
%   .FvsCprofile         diffusivity profile name   (default 'nmc811AMIDRFitted5')
%   .Omega               angular frequency for sin/cos (default 20)
%   .D0multiplier        constant f(C) level, only read when FvsCprofile='const'
%                                                   (default 0.1)
%   .TrueRandomSeed      seed for the trueRandom profile (default 30303)
%   .makeFigs            true/false                 (default true)
%
% Returns a metrics struct M, and writes into outDir:
%   <tag>.mat             taupoints rpoints C_PDEPE Cs_PDEPE Cavg_PDEPE
%                         flux_profile pStruct pdepe_time M
%   <tag>_timeseries.csv  tau, delta, Cs, Cavg, gap
%   six figures as .png (300 dpi) and .pdf (vector)

% Reset the persistent state inside giveDeltafortau so that a changed
% trueRandom seed can never reuse a cached random sequence.
clear giveDeltafortau

tag    = opts.tag;
outDir = opts.outDir;
if ~exist(outDir,'dir'); mkdir(outDir); end

%% ---- canonical parameter set -------------------------------------------
% Matches runSweep.m, which produced all earlier results. It differs from
% PDEPESolver.m only in DeltaIsZeroForSeconds (0 here, 20 there).
p.FvsCprofile             = getf(opts,'FvsCprofile','nmc811AMIDRFitted5');
p.Deltavstauprofile       = getf(opts,'Deltavstauprofile','sin');
p.C0vsrprofile            = 'const';
p.DeltaIsZeroForSeconds   = 0;
p.Compress                = 1;
p.R                       = 2e-6;
p.c0                      = 51554;
p.D0                      = 2e-14;
p.D0multiplier            = getf(opts,'D0multiplier',1e-1);
p.j0                      = 4.3e-6;
p.CrateMultiplier         = 3;
p.CrateMultiplierNegative = 0.7;
p.C0                      = 1;
p.RelTol                  = 1e-9;
p.AbsTol                  = 1e-9;
p.MaxStep                 = 1e-2;
p.rNodes                  = 1000;
p.tNodes                  = 2000;
p.tauMax                  = 10;
p.Omega                   = getf(opts,'Omega',20);
p.TrueRandomSeed          = getf(opts,'TrueRandomSeed',30303);
p.TrueRandomTauMax        = p.tauMax;

%% ---- meshes ------------------------------------------------------------
rpoints   = linspace(0, 1, p.rNodes);
p.rpoints = rpoints;
tpoints   = linspace(0, p.tauMax*(p.R^2/p.D0), p.tNodes);
taupoints = (p.D0/p.R^2) * tpoints;
p.taupoints = taupoints;

%% ---- solve -------------------------------------------------------------
fprintf('=== %s ===\n', tag);
fprintf('  flux=%s  f(C)=%s  Omega=%g  D0mult=%g  seed=%d\n', ...
    p.Deltavstauprofile, p.FvsCprofile, p.Omega, p.D0multiplier, p.TrueRandomSeed);

[C_PDEPE, pdepe_time] = givePDEPESol(rpoints, taupoints, p);
fprintf('  runtime = %.2f s\n', pdepe_time);

%% ---- post-processing ---------------------------------------------------
N            = numel(taupoints);
Cs_PDEPE     = C_PDEPE(:,end);
Cavg_PDEPE   = zeros(N,1);
flux_profile = zeros(N,1);
for tt = 1:N
    Cavg_PDEPE(tt)   = 3*trapz(rpoints, C_PDEPE(tt,:).*rpoints.^2);
    flux_profile(tt) = giveDeltafortau(taupoints(tt), p.Deltavstauprofile, p);
end
gap = Cavg_PDEPE - Cs_PDEPE;

%% ---- metrics -----------------------------------------------------------
M = struct();
M.tag           = string(tag);
M.experiment    = string(getf(opts,'experiment','unspecified'));
M.fluxProfile   = string(p.Deltavstauprofile);
M.diffProfile   = string(p.FvsCprofile);
M.Omega         = p.Omega;
M.D0multiplier  = p.D0multiplier;
M.seed          = p.TrueRandomSeed;
M.tauMax        = p.tauMax;
M.runtime_s     = pdepe_time;

M.C_min     = min(C_PDEPE(:));
M.C_max     = max(C_PDEPE(:));
M.Cs_min    = min(Cs_PDEPE);
M.Cs_max    = max(Cs_PDEPE);
M.Cavg_min  = min(Cavg_PDEPE);
M.Cavg_max  = max(Cavg_PDEPE);
M.Cs_final  = Cs_PDEPE(end);
M.Cavg_final= Cavg_PDEPE(end);
M.delta_min = min(flux_profile);
M.delta_max = max(flux_profile);

% Nonuniformity measures
M.maxGap     = max(gap);
M.maxAbsGap  = max(abs(gap));
M.meanAbsGap = mean(abs(gap));

% Peak-to-peak surface swing over the last 30% of the run. For an
% oscillating input this is the steady frequency-response amplitude.
i0 = max(1, round(0.7*N));
M.Cs_pp_tail = max(Cs_PDEPE(i0:end)) - min(Cs_PDEPE(i0:end));

% How deep into the particle the disturbance reached. 0 = perfectly
% uniform, 1 = disturbed all the way to the centre.
M.depth_final = disturbanceDepth(C_PDEPE(end,:), rpoints);
dmax = 0;
for tt = 1:10:N
    dmax = max(dmax, disturbanceDepth(C_PDEPE(tt,:), rpoints));
end
M.depth_max = dmax;

% Total charge removed, 3*integral(delta)
M.chargeRemoved = 3*trapz(taupoints, flux_profile);

% Mass balance: the PDE implies dCavg/dtau = -3*delta(tau)
CavgPred        = Cavg_PDEPE(1) - 3*cumtrapz(taupoints(:), flux_profile(:));
M.massErr_max   = max(abs(Cavg_PDEPE(:) - CavgPred));
M.massErr_final = abs(Cavg_PDEPE(end) - CavgPred(end));

% Oscillation period, reported only where it means something
if any(strcmp(p.Deltavstauprofile, {'sin','cos'}))
    M.period_tau      = 2*pi/p.Omega;
    M.period_seconds  = M.period_tau*(p.R^2/p.D0);
    M.samplesPerPeriod= M.period_tau/(taupoints(2)-taupoints(1));
else
    M.period_tau       = NaN;
    M.period_seconds   = NaN;
    M.samplesPerPeriod = NaN;
end

% Bounds. An excursion above 1 is physically expected whenever the flux
% goes negative, because negative flux pushes lithium back in and the model
% has no upper stop. Flag the two cases separately.
tol                   = 1e-6;
M.fluxGoesNegative    = any(flux_profile < -1e-12);
M.overshoot_above_1   = max(0, M.C_max - 1);
M.undershoot_below_0  = max(0, -M.C_min);
M.boundsOK            = (M.C_min >= -tol) && (M.C_max <= 1+tol);
if M.overshoot_above_1 > tol && M.fluxGoesNegative
    M.overshootVerdict = "expected (flux reverses)";
elseif M.overshoot_above_1 > tol
    M.overshootVerdict = "UNEXPECTED - investigate";
else
    M.overshootVerdict = "none";
end
if M.undershoot_below_0 > tol
    M.undershootVerdict = "particle driven past empty";
else
    M.undershootVerdict = "none";
end

%% ---- save --------------------------------------------------------------
pStruct = p;
save(fullfile(outDir,[tag '.mat']), 'taupoints','rpoints','C_PDEPE', ...
     'Cs_PDEPE','Cavg_PDEPE','flux_profile','pStruct','pdepe_time','M','-v7.3');

writetable(table(taupoints(:), flux_profile(:), Cs_PDEPE(:), Cavg_PDEPE(:), gap(:), ...
    'VariableNames',{'tau','delta','Cs','Cavg','gap_Cavg_minus_Cs'}), ...
    fullfile(outDir,[tag '_timeseries.csv']));

fprintf('  C in [%.4f, %.4f]   Cs in [%.4f, %.4f]   Cavg in [%.4f, %.4f]\n', ...
    M.C_min, M.C_max, M.Cs_min, M.Cs_max, M.Cavg_min, M.Cavg_max);
fprintf('  maxGap = %.5f   depth = %.3f   massErr = %.2e   bounds ok = %d\n\n', ...
    M.maxGap, M.depth_max, M.massErr_max, M.boundsOK);

%% ---- figures -----------------------------------------------------------
if getf(opts,'makeFigs',true)
    makeCaseFigures(tag, outDir, taupoints, rpoints, C_PDEPE, ...
                    Cs_PDEPE, Cavg_PDEPE, flux_profile, p);
end

end
% =========================================================================
function v = getf(s, name, default)
    if isfield(s,name) && ~isempty(s.(name))
        v = s.(name);
    else
        v = default;
    end
end
% =========================================================================
function d = disturbanceDepth(Crow, r)
% Fraction of the radius, measured inward from the surface, over which the
% concentration differs from the centre value by more than 0.01.
    dev = abs(Crow - Crow(1));
    idx = find(dev > 0.01, 1, 'first');
    if isempty(idx)
        d = 0;
    else
        d = 1 - r(idx);
    end
end
