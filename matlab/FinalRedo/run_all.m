%% CL 443 - MATLAB redo of Experiments 4 and 5 (report Sections 7 and 8)
% Run from this folder:  run_all
% Writes everything to Results/exp4, Results/exp5_lorenz, Results/exp5_pde.
tAll = tic;
diary(fullfile(pwd, 'run_all_log.txt'));
fprintf('Started %s, MATLAB %s\n', datestr(now), version);
exp4_galerkin
exp5_lorenz
exp5_pde
fprintf('ALL DONE in %.1f min\n', toc(tAll)/60);
diary off
