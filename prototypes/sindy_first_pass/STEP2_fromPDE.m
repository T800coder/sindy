%% STEP 2 - The real experiment: discover the model from full-PDE data.
%
%  Run the honest 1000-node PDE solver, squeeze its answer down to a handful
%  of mode amplitudes, and ask SINDy to find the equations connecting them.
%  Compare against the coefficients the Galerkin derivation gives.
%
%  Start with CONSTANT diffusivity. The true answer is then exactly linear:
%
%      dalpha_i/dtau = -( sum_j K(i,j)*alpha_j + 3*P_i(1)*delta ) / eta_i
%
%  so a degree-1 library suffices and any mismatch is easy to interpret.
%  Switch to a concentration-dependent f(C) only after this case is clean.
%
%  REQUIRES the files already in your CL 443 folder:
%     givePDEPESol.m, giveFforC.m, giveDeltafortau.m, giveC0forr.m

clear; clc;

NMODES = 4;                       % how many modes to project onto
[Cf, eta, K, Psurf] = symOrthoPolys(NMODES);

%% ---- parameters (same shape as your PDEPESolver.m) ----------------------
p.FvsCprofile           = 'const';    % <-- constant diffusivity. Start here.
p.D0multiplier          = 1;          % so f(C) = 1 exactly
p.Deltavstauprofile     = 'trueRandom';
p.C0vsrprofile          = 'const';
p.C0                    = 0.55;       % start half full, so C can go up AND down
p.R                     = 2e-6;
p.c0                    = 51554;
p.D0                    = 2e-14;
p.j0                    = 4.3e-6;
p.CrateMultiplier       = 3;
p.CrateMultiplierNegative = 0.7;
p.DeltaIsZeroForSeconds = 20;
p.Compress              = 1;
p.RelTol                = 1e-10;
p.AbsTol                = 1e-12;
p.MaxStep               = 1e-2;
p.rNodes                = 1000;
p.tNodes                = 4000;
p.tauMax                = 10;
p.TrueRandomSeed        = 30303;
p.TrueRandomTauMax      = p.tauMax;

rpoints   = linspace(0, 1, p.rNodes);
taupoints = linspace(0, p.tauMax, p.tNodes);
p.rpoints = rpoints;  p.taupoints = taupoints;

%% ---- solve the full PDE --------------------------------------------------
fprintf('Solving the full %d-node PDE...\n', p.rNodes);
[C, tElapsed] = givePDEPESol(rpoints, taupoints, p);
fprintf('done in %.2f s.  C ranged over [%.4f, %.4f]\n', tElapsed, min(C(:)), max(C(:)));
if min(C(:)) < -1e-3 || max(C(:)) > 1+1e-3
    warning(['Concentration left the physical range 0..1. Reduce ' ...
             'CrateMultiplier until it stays inside, or the data is meaningless.']);
end

delta = arrayfun(@(tt) giveDeltafortau(tt, p.Deltavstauprofile, p), taupoints).';

%% ---- squeeze the field down to modes ------------------------------------
A = projectModes(C, rpoints, Cf, eta);

Cavg = 3*trapz(rpoints, C .* repmat(rpoints.^2, size(C,1), 1), 2);
fprintf('\nCHECK 1  alpha1 vs volume-average concentration: max error %.2e\n', ...
        max(abs(A(:,1) - Cavg)));
fprintf('         (these must agree - P_1 = 1, so alpha1 IS the average)\n');

dA = gradient(A.').' ./ repmat(gradient(taupoints(:)), 1, NMODES);
fprintf('CHECK 2  d(alpha1)/dtau vs -3*delta: max error %.2e\n', ...
        max(abs(dA(:,1) + 3*delta)));
fprintf('         (this is mass conservation. If it fails, stop and debug.)\n\n');

fprintf('size of each mode (root-mean-square):\n   ');
fprintf('a%d=%.2e  ', [1:NMODES; sqrt(mean(A.^2,1))]);
fprintf('\n   Modes shrink fast. That is exactly why the high-mode\n');
fprintf('   coefficients are the hardest ones to identify.\n\n');

%% ---- SINDy with a linear library ----------------------------------------
m = 20:(numel(taupoints)-20);           % trim the ends; derivatives are poor there
[Theta, names] = sindyLibrary(A(m,:), delta(m), 1);
fprintf('library condition number: %.2e\n', cond(Theta ./ repmat(sqrt(sum(Theta.^2,1)), numel(m), 1)));
fprintf('(above ~1e4, expect the small-mode coefficients to be unreliable)\n\n');

linNames = [arrayfun(@(j) sprintf('a%d',j), 1:NMODES, 'uni', 0), {'delta'}];
for i = 1:min(3, NMODES)
    trueVals = [-K(i,:)/eta(i), -3*Psurf(i)/eta(i)];
    compareToTruth(names, stlsq(Theta, dA(m,i), 0.05), linNames, trueVals, ...
                   sprintf('dalpha%d/dtau', i));
end

disp('WHAT TO EXPECT, and what to say about it:')
disp(' * dalpha1/dtau = -3*delta comes back essentially exact. Mass conservation')
disp('   is robustly identifiable because alpha1 is large and clean.')
disp(' * The alpha2 coefficient comes back close. Accuracy then degrades')
disp('   steadily for alpha3, alpha4, ... because each mode is roughly ten')
disp('   times smaller than the one before, so the regression cannot separate')
disp('   them. That is a CONDITIONING problem, not a failure of the idea.')
disp(' * Fixes to try, in order: faster-varying flux to excite the high modes;')
disp('   fewer modes with the truncation error stated honestly; ridge')
disp('   regularisation; or weighting each column by its own scale.')
