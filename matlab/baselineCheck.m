% baselineCheck.m
% -------------------------------------------------------------------------
% One baseline case, run and inspected before any sweep is started.
%
% Case: sinusoidal flux at the existing hard-coded frequency (Omega = 20)
% with the NMC811 diffusivity. This is the run that must reproduce the
% verified September result exactly:
%
%       Cs   in [0.835339, 1.182905]
%       Cavg in [0.992494, 1.000001]
%
% If it does, the Omega parameterisation has not changed the physics and the
% new runOneCase / makeCaseFigures pipeline agrees with runSweep.m.
% -------------------------------------------------------------------------

clear; clc; close all;

root = fullfile(fileparts(mfilename('fullpath')), 'Results');

opts = struct( ...
    'tag',               'baseline_sin_Omega20_NMC', ...
    'outDir',            fullfile(root,'baseline'), ...
    'experiment',        'baselineCheck', ...
    'Deltavstauprofile', 'sin', ...
    'FvsCprofile',       'nmc811AMIDRFitted5', ...
    'Omega',             20, ...
    'makeFigs',          true );

M = runOneCase(opts);

%% ---- regression check against the verified September run ---------------
ref = struct('Cs_min',0.835338985583427, 'Cs_max',1.18290486337175, ...
             'Cavg_min',0.992493746783801, 'Cavg_max',1.00000056198672);

fprintf('\n================ BASELINE REGRESSION CHECK ================\n');
names = {'Cs_min','Cs_max','Cavg_min','Cavg_max'};
worst = 0;
for k = 1:numel(names)
    n = names{k};
    d = abs(M.(n) - ref.(n));
    worst = max(worst, d);
    fprintf('%-9s  new = %.12f   ref = %.12f   diff = %.3e\n', n, M.(n), ref.(n), d);
end
fprintf('-----------------------------------------------------------\n');
if worst < 1e-9
    fprintf('PASS  worst difference %.3e  -- physics unchanged.\n', worst);
else
    fprintf('FAIL  worst difference %.3e  -- investigate before sweeping.\n', worst);
end

%% ---- numerical checks ---------------------------------------------------
fprintf('\n================ NUMERICAL CHECKS =========================\n');
fprintf('mass balance   max |Cavg - (Cavg0 - 3*int(delta))| = %.3e\n', M.massErr_max);
fprintf('charge removed 3*int(delta dtau)                   = %.6g\n', M.chargeRemoved);
fprintf('C range        [%.6f, %.6f]\n', M.C_min, M.C_max);
fprintf('overshoot      %s\n', M.overshootVerdict);
fprintf('undershoot     %s\n', M.undershootVerdict);
fprintf('period         T_tau = %.4f   T_sec = %.1f s   samples/period = %.1f\n', ...
    M.period_tau, M.period_seconds, M.samplesPerPeriod);
fprintf('max gap        Cavg - Cs = %.5f\n', M.maxGap);
fprintf('depth          max disturbance depth = %.3f of the radius\n', M.depth_max);
fprintf('runtime        %.2f s\n', M.runtime_s);
fprintf('===========================================================\n');

disp('Figures written to:'); disp(opts.outDir);
