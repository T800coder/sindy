%% STEP 1 - Does the SINDy machinery work at all?
%
%  Before pointing SINDy at PDE data, prove the machinery is right on a case
%  whose answer is already certain. Here we GENERATE data by integrating
%  thesis Eq. 38 itself, then ask SINDy to recover Eq. 38.
%
%  If this fails, the fault is in your code. If it passes, any later
%  disagreement is real physics, not a bug. Always run this first.
%
%  Setup: N = 3,  f(C) = 0.1 - 0.09*C^2   (thesis Eq. 38)

clear; clc;
[Cf, eta, K, Psurf] = symOrthoPolys(3);
fprintf('eta    = [%.6f  %.6f  %.6f]   thesis: 1  0.19048  0.077576\n', eta);
fprintf('P_i(1) = [%.5f %.5f %.5f]   thesis: 1  -0.66667  0.53333\n\n', Psurf);

% ---- forcing: rich and smooth. A constant current teaches SINDy nothing. ---
flux = @(t) 0.06*( sin(1.9*t) + 0.7*sin(5.3*t+1.1) + 0.5*sin(0.8*t+2.4) + 0.4*sin(11*t) );

rhs  = @(t,a) galerkinRHS_Eq38(t, a, flux, eta);
opts = odeset('RelTol',1e-12,'AbsTol',1e-14);
[t, A] = ode15s(rhs, linspace(0,25,6000), [0.6; 0; 0], opts);

d  = flux(t);
dA = zeros(size(A));
for k = 1:numel(t), dA(k,:) = rhs(t(k), A(k,:).').'; end

fprintf('alpha1 ranged over [%.3f, %.3f]  (must stay inside 0..1 to be physical)\n', ...
        min(A(:,1)), max(A(:,1)));
fprintf('alpha2 ranged over [%.4f, %.4f]\n\n', min(A(:,2)), max(A(:,2)));

% ---- SINDy ---------------------------------------------------------------
[Theta, names] = sindyLibrary(A, d, 3);
fprintf('candidate library: %d terms\n\n', numel(names));

cubic = {'a1*a1*a2','a1*a1*a3','a1*a2*a2','a1*a2*a3','a1*a3*a3', ...
         'a2*a2*a2','a2*a2*a3','a2*a3*a3','a3*a3*a3','a2','a3','delta'};

compareToTruth(names, stlsq(Theta, dA(:,1), 0.02), {'delta'}, -3.0, 'dalpha1/dtau');
compareToTruth(names, stlsq(Theta, dA(:,2), 0.02), cubic, ...
    [0.6 -0.48 -0.228571 0.64 -0.186182 0.097354 -0.167157 0.181806 ...
     -0.039698 -0.666667 0.533333 2.0]/eta(2), 'dalpha2/dtau');
compareToTruth(names, stlsq(Theta, dA(:,3), 0.02), cubic, ...
    [-0.48 1.0752 0.64 -0.968145 0.473188 -0.105589 0.446041 -0.273767 ...
     0.10407 0.533333 -1.194667 -1.6]/eta(3), 'dalpha3/dtau');

disp('If every SINDy column matches the derived column, the machinery is correct.')
disp('Then move to STEP2_fromPDE.m, which is the real experiment.')
