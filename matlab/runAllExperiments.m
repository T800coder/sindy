% runAllExperiments.m
% -------------------------------------------------------------------------
% Experiments 1 to 5 for the spherical NMC811 particle study.
% Written 2026-09-24. Drives the original solver through runOneCase.m;
% the physics files are used unchanged apart from the Omega parameterisation
% added to giveDeltafortau.m (original backed up in Backup/).
%
% Everything except the swept variable is held fixed at the canonical set
% defined inside runOneCase.m.
%
% Output layout:
%   Results/baseline/          Experiment 1, six deterministic flux shapes
%   Results/frequencySweep/    Experiment 2, Omega sweep on sin
%   Results/diffusivitySweep/  Experiment 3, D0multiplier sweep, f(C) = const
%   Results/comparisons/       Experiment 4, NMC811 vs const at constant flux
%   Results/trueRandom/        Experiment 5, trueRandom across seeds
%   Results/tables/            master results table
% -------------------------------------------------------------------------

clear; clc; close all;

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'Results');
for d = {'baseline','frequencySweep','diffusivitySweep','comparisons','trueRandom','tables'}
    if ~exist(fullfile(root,d{1}),'dir'); mkdir(fullfile(root,d{1})); end
end

R = {};                      % accumulated metric structs
tableFile = fullfile(root,'tables','master_results');

t0 = tic;

%% ======================= EXPERIMENT 1 ===================================
% Six deterministic flux shapes. Everything else fixed.
fprintf('\n##### EXPERIMENT 1  deterministic flux profiles #####\n');
E1 = {'const','stepUp','linear','linearDown','sin','cos'};
for k = 1:numel(E1)
    o = struct('tag',sprintf('exp1_%s',E1{k}), ...
               'outDir',fullfile(root,'baseline'), ...
               'experiment','1_fluxShape', ...
               'Deltavstauprofile',E1{k}, ...
               'FvsCprofile','nmc811AMIDRFitted5', ...
               'Omega',20);
    R = addRun(R, o, tableFile);
end

%% ======================= EXPERIMENT 2 ===================================
% Frequency sweep. Only Omega changes. Flux profile fixed at sin,
% diffusivity fixed at NMC811.
fprintf('\n##### EXPERIMENT 2  frequency sweep on sin #####\n');
OmegaValues = [2 5 10 20 40 80];
for k = 1:numel(OmegaValues)
    w = OmegaValues(k);
    o = struct('tag',sprintf('sin_Omega_%g',w), ...
               'outDir',fullfile(root,'frequencySweep'), ...
               'experiment','2_frequency', ...
               'Deltavstauprofile','sin', ...
               'FvsCprofile','nmc811AMIDRFitted5', ...
               'Omega',w);
    R = addRun(R, o, tableFile);
end

%% ======================= EXPERIMENT 3 ===================================
% Constant diffusivity sweep. FvsCprofile = 'const', so f(C) = D0multiplier
% at every concentration. Flux fixed at sin with Omega = 20 so the result
% is directly comparable with the Omega = 20 point of Experiment 2.
fprintf('\n##### EXPERIMENT 3  constant diffusivity sweep #####\n');
D0MultiplierValues = [0.01 0.03 0.1 0.3 1 3];
for k = 1:numel(D0MultiplierValues)
    dm = D0MultiplierValues(k);
    o = struct('tag',sprintf('constDiff_%s',numLabel(dm)), ...
               'outDir',fullfile(root,'diffusivitySweep'), ...
               'experiment','3_constDiffusivity', ...
               'Deltavstauprofile','sin', ...
               'FvsCprofile','const', ...
               'Omega',20, ...
               'D0multiplier',dm);
    R = addRun(R, o, tableFile);
end

%% ======================= EXPERIMENT 4 ===================================
% NMC811 versus constant diffusivity under a steady flux, so the comparison
% shows depletion rather than only oscillation amplitude. The sinusoidal
% half of this comparison already exists: exp1_sin (NMC811) against
% constDiff_0p1 (const), both at Omega = 20.
fprintf('\n##### EXPERIMENT 4  NMC811 vs constant f(C), steady flux #####\n');
o = struct('tag','exp4_constFlux_NMC', ...
           'outDir',fullfile(root,'comparisons'), ...
           'experiment','4_modelComparison', ...
           'Deltavstauprofile','const', ...
           'FvsCprofile','nmc811AMIDRFitted5');
R = addRun(R, o, tableFile);

o = struct('tag','exp4_constFlux_constDiff_0p1', ...
           'outDir',fullfile(root,'comparisons'), ...
           'experiment','4_modelComparison', ...
           'Deltavstauprofile','const', ...
           'FvsCprofile','const', ...
           'D0multiplier',0.1);
R = addRun(R, o, tableFile);

%% ======================= EXPERIMENT 5 ===================================
% trueRandom. Default seed first, then further realisations. runOneCase
% clears giveDeltafortau before every solve, so no cached random sequence
% can leak from one seed to the next.
fprintf('\n##### EXPERIMENT 5  trueRandom realisations #####\n');
Seeds = [30303 101 202 303 404 505];
for k = 1:numel(Seeds)
    s = Seeds(k);
    o = struct('tag',sprintf('trueRandom_seed_%d',s), ...
               'outDir',fullfile(root,'trueRandom'), ...
               'experiment','5_trueRandom', ...
               'Deltavstauprofile','trueRandom', ...
               'FvsCprofile','nmc811AMIDRFitted5', ...
               'TrueRandomSeed',s);
    R = addRun(R, o, tableFile);
end

%% ======================= MASTER TABLE ===================================
writeMaster(R, tableFile);
fprintf('\n##### ALL EXPERIMENTS DONE in %.1f min #####\n', toc(t0)/60);
T = struct2table([R{:}]);
disp(T(:,{'tag','C_min','C_max','maxGap','depth_max','massErr_max','runtime_s'}));

% =========================================================================
function R = addRun(R, o, tableFile)
    try
        M = runOneCase(o);
        R{end+1} = M;
    catch ME
        fprintf(2,'  FAILED: %s  --  %s\n', o.tag, ME.message);
    end
    writeMaster(R, tableFile);   % rewrite after every run so a partial sweep survives
end

% =========================================================================
function writeMaster(R, tableFile)
    if isempty(R); return; end
    T = struct2table([R{:}]);
    writetable(T, [tableFile '.csv']);
    save([tableFile '.mat'],'T');
    try
        writetable(T, [tableFile '.xlsx']);
    catch
        % Excel writer unavailable on this machine; the CSV is the record.
    end
end

% =========================================================================
function s = numLabel(x)
% Filename-safe label for a decimal number: 0.01 -> 0p01, 3 -> 3
    s = strtrim(num2str(x));
    s = strrep(s,'.','p');
end
