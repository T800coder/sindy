% runExp1to3.m
% -------------------------------------------------------------------------
% Experiments 1 to 3 of the CL 443 report (spherical NMC811 particle).
% This is runAllExperiments.m with only the runs used in the final report:
%   Experiment 1  six flux shapes                   -> Results/baseline/
%   Experiment 2  sine flux, omega = 2 ... 80        -> Results/frequencySweep/
%   Experiment 3  constant f = 0.01, 0.1, 1, 10, 100 -> Results/diffusivitySweep/
% Each run goes through runOneCase.m, which calls the MATLAB pdepe solver
% in givePDEPESol.m. A summary table is written to Results/tables/.
% -------------------------------------------------------------------------

clear; clc; close all;

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'Results');
for d = {'baseline','frequencySweep','diffusivitySweep','tables'}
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
D0MultiplierValues = [0.01 0.1 1 10 100];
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
