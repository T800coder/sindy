% runSweep.m
% -------------------------------------------------------------------------
% Runs exactly what PDEPESolver.m runs, once per flux profile listed in
% "profiles" below, and saves the output of each run to Results/<profile>/.
%
% The physics, the parameters, the meshes, the post-processing and the plots
% are copied from PDEPESolver.m unchanged, with one deliberate exception:
%
%       pStruct.DeltaIsZeroForSeconds = 0;      (was 20)
%
% The only other additions are the loop, the saving, and a try/catch so that
% one profile failing does not stop the rest of the sweep.
%
% Saved per profile, in Results/<profile>/ :
%   page1.png       Figure 1  (flux, diffusivity, Cs, Cavg)
%   page2.png       Figure 2  (Cs with flux background, 4 internal profiles)
%   data.mat        taupoints, rpoints, C_PDEPE, Cs_PDEPE, Cavg_PDEPE,
%                   flux_profile, pStruct, pdepe_time
%   timeseries.csv  tau, delta, Cs, Cavg
%   console.txt     everything printed to the Command Window
%
% Saved in Results/ :
%   summary.csv     one row per profile ever run: the four printed ranges,
%                   the runtime, and whether the run succeeded
%   summary.mat     the same table, kept so repeat runs merge into it
%                   instead of wiping the rows from earlier sweeps
% -------------------------------------------------------------------------

clear;
clc;

% Profiles to run in THIS sweep. Rows for profiles run earlier are kept in
% summary.csv; re-running a profile replaces its old row.
profiles = { 'stepUp', 'linearDown', 'cos' };

%% Model and simulation parameters
pStruct.FvsCprofile           = 'nmc811AMIDRFitted5';
pStruct.C0vsrprofile          = 'const';
pStruct.DeltaIsZeroForSeconds = 0;
pStruct.Compress              = 1;
pStruct.R                     = 2e-6;
pStruct.c0                    = 51554;
pStruct.D0                    = 2e-14;
pStruct.D0multiplier          = 1e-1;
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
tau_plot_master = [2.0 4.0 6.0 8.0];

%% Meshes
rpoints = linspace(0, 1, pStruct.rNodes);
pStruct.rpoints = rpoints;

tpoints = linspace(0, pStruct.tauMax * (pStruct.R^2/pStruct.D0), pStruct.tNodes);
taupoints = (pStruct.D0/pStruct.R^2) * tpoints;
pStruct.taupoints = taupoints;

%% Output folder and running summary
outRoot = fullfile(fileparts(mfilename('fullpath')), 'Results');
if ~exist(outRoot, 'dir')
    mkdir(outRoot);
end

sumMat = fullfile(outRoot, 'summary.mat');
sumCsv = fullfile(outRoot, 'summary.csv');
allRows = [];
if exist(sumMat, 'file')
    L = load(sumMat, 'allRows');
    allRows = L.allRows;
elseif exist(sumCsv, 'file')
    % First run since summary.mat was introduced: seed the running summary
    % from the rows already in summary.csv so earlier sweeps are not lost.
    T = readtable(sumCsv, 'TextType', 'string');
    if ~ismember('charge_removed', T.Properties.VariableNames)
        T.charge_removed = nan(height(T), 1);
    end
    if ~ismember('message', T.Properties.VariableNames) || ~isstring(T.message)
        T.message = strings(height(T), 1);
    else
        T.message(ismissing(T.message)) = "";
    end
    T = T(:, {'profile','status','runtime_s','C_min','C_max','Cs_min','Cs_max', ...
              'Cavg_min','Cavg_max','delta_min','delta_max','charge_removed','message'});
    allRows = table2struct(T)';
end

nProf = numel(profiles);

%% Sweep
for ii = 1:nProf

    close all;
    clear giveDeltafortau            % resets the trueRandom persistent state

    pStruct.Deltavstauprofile = profiles{ii};

    outDir = fullfile(outRoot, pStruct.Deltavstauprofile);
    if ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    diaryFile = fullfile(outDir, 'console.txt');
    if exist(diaryFile, 'file')
        delete(diaryFile);
    end
    diary(diaryFile);
    diary on;

    fprintf('=== [%d/%d] %s ===\n', ii, nProf, pStruct.Deltavstauprofile);

    row = struct('profile', string(pStruct.Deltavstauprofile), ...
                 'status', "ok", 'runtime_s', NaN, ...
                 'C_min', NaN, 'C_max', NaN, ...
                 'Cs_min', NaN, 'Cs_max', NaN, ...
                 'Cavg_min', NaN, 'Cavg_max', NaN, ...
                 'delta_min', NaN, 'delta_max', NaN, ...
                 'charge_removed', NaN, 'message', "");

    try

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

        tau_plot = tau_plot_master(:).';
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

        % Total charge removed = 3*integral of delta over tau.
        % Printed so profiles delivering the same charge can be compared.
        chargeRemoved = 3 * trapz(taupoints, flux_profile);
        fprintf('Charge removed:      %.6g\n', chargeRemoved);

        %% Plots
        main_title = sprintf('PDEPE Solution | %s', pStruct.Deltavstauprofile);
        if pStruct.Deltavstauprofile == "trueRandom"
            main_title = sprintf('%s | seed %d', main_title, pStruct.TrueRandomSeed);
        end

        plotPDEPEPages(taupoints, rpoints, flux_profile, ...
            C_PDEPE, Cavg_PDEPE, Cs_PDEPE, tau_idx, actual_tau, main_title, pStruct);

        %% Save
        drawnow;
        exportgraphics(figure(1), fullfile(outDir, 'page1.png'), 'Resolution', 200);
        exportgraphics(figure(2), fullfile(outDir, 'page2.png'), 'Resolution', 200);

        save(fullfile(outDir, 'data.mat'), 'taupoints', 'rpoints', 'C_PDEPE', ...
            'Cs_PDEPE', 'Cavg_PDEPE', 'flux_profile', 'pStruct', 'pdepe_time', '-v7.3');

        writetable(table(taupoints(:), flux_profile(:), Cs_PDEPE(:), Cavg_PDEPE(:), ...
            'VariableNames', {'tau','delta','Cs','Cavg'}), ...
            fullfile(outDir, 'timeseries.csv'));

        row.runtime_s      = pdepe_time;
        row.C_min          = C_min;
        row.C_max          = C_max;
        row.Cs_min         = min(Cs_PDEPE);
        row.Cs_max         = max(Cs_PDEPE);
        row.Cavg_min       = min(Cavg_PDEPE);
        row.Cavg_max       = max(Cavg_PDEPE);
        row.delta_min      = min(flux_profile);
        row.delta_max      = max(flux_profile);
        row.charge_removed = chargeRemoved;

        fprintf('Saved to %s\n\n', outDir);

    catch ME
        row.status  = "FAILED";
        row.message = string(ME.message);
        fprintf('FAILED: %s\n\n', ME.message);
    end

    diary off;

    % Merge this row into the running summary, replacing any earlier row for
    % the same profile, then rewrite both summary files.
    if isempty(allRows)
        allRows = row;
    else
        if isfield(allRows, 'charge_removed')
            allRows = allRows([allRows.profile] ~= row.profile);
        else
            % Rows written before charge_removed existed: pad the field.
            old = allRows([allRows.profile] ~= row.profile);
            allRows = [];
            for kk = 1:numel(old)
                o = old(kk);
                allRows(kk).profile        = o.profile;
                allRows(kk).status         = o.status;
                allRows(kk).runtime_s      = o.runtime_s;
                allRows(kk).C_min          = o.C_min;
                allRows(kk).C_max          = o.C_max;
                allRows(kk).Cs_min         = o.Cs_min;
                allRows(kk).Cs_max         = o.Cs_max;
                allRows(kk).Cavg_min       = o.Cavg_min;
                allRows(kk).Cavg_max       = o.Cavg_max;
                allRows(kk).delta_min      = o.delta_min;
                allRows(kk).delta_max      = o.delta_max;
                allRows(kk).charge_removed = NaN;
                allRows(kk).message        = o.message;
            end
        end
        allRows(end+1) = row;
    end

    save(sumMat, 'allRows');
    writetable(struct2table(allRows), fullfile(outRoot, 'summary.csv'));

end

disp('Sweep complete.');
disp(struct2table(allRows));
