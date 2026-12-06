% runExp3Extra.m
% -------------------------------------------------------------------------
% Adds the two constant-diffusivity cases needed for the revised
% Experiment 3 set, f = 0.01, 0.1, 1, 10, 100.
% f = 0.01, 0.1 and 1 were already run; only f = 10 and 100 are new.
% Everything except D0multiplier is unchanged.
% -------------------------------------------------------------------------

clear; clc; close all;

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'Results');
out  = fullfile(root,'diffusivitySweep');

newValues = [10 100];

for k = 1:numel(newValues)
    dm = newValues(k);
    o = struct('tag',sprintf('constDiff_%s',strrep(strtrim(num2str(dm)),'.','p')), ...
               'outDir',out, ...
               'experiment','3_constDiffusivity', ...
               'Deltavstauprofile','sin', ...
               'FvsCprofile','const', ...
               'Omega',20, ...
               'D0multiplier',dm);
    M = runOneCase(o);
end

%% rebuild the master table so it includes the new rows
tableFile = fullfile(root,'tables','master_results');
T = readtable([tableFile '.csv']);
folders = {'baseline','frequencySweep','diffusivitySweep','comparisons','trueRandom'};
rows = {};
for i = 1:numel(folders)
    d = dir(fullfile(root,folders{i},'*.mat'));
    for j = 1:numel(d)
        L = load(fullfile(d(j).folder,d(j).name),'M');
        if isfield(L,'M'); rows{end+1} = L.M; end %#ok<AGROW>
    end
end
Tnew = struct2table([rows{:}]);
writetable(Tnew, [tableFile '.csv']);
save([tableFile '.mat'],'Tnew');
try
    writetable(Tnew, [tableFile '.xlsx']);
catch
end
fprintf('\nMaster table rebuilt: %d rows.\n', height(Tnew));
disp('Done.');
