function R = solvePDERun(om, f, profile, dtFixed, tauMaxFixed)
%SOLVEPDERUN  One PDE run with pdepe, constant f, flux A sin(omega tau) or A cos(omega tau).
%
%   R = solvePDERun(om, f, profile)      profile = 'sin' or 'cos'
%
% Same parameter set as runOneCase.m, 1000 radial nodes.
% Default run length tauMax = max(10, 5 periods), time step min(0.005, period/100).
% Optional dtFixed and tauMaxFixed set one time step and one length for every omega.
% Returns R.omega, R.profile, R.tau, R.Cs, R.Cavg, R.A.
p.FvsCprofile             = 'const';
p.Deltavstauprofile       = profile;
p.C0vsrprofile            = 'const';
p.DeltaIsZeroForSeconds   = 0;
p.Compress                = 1;
p.R                       = 2e-6;
p.c0                      = 51554;
p.D0                      = 2e-14;
p.D0multiplier            = f;
p.j0                      = 4.3e-6;
p.CrateMultiplier         = 3;
p.CrateMultiplierNegative = 0.7;
p.C0                      = 1;
p.RelTol                  = 1e-9;
p.AbsTol                  = 1e-9;
p.MaxStep                 = 1e-2;
p.rNodes                  = 1000;
p.Omega                   = om;
p.TrueRandomSeed          = 30303;

P      = 2*pi/om;
tauMax = max(10, 5*P);
dt     = min(0.005, P/100);
N      = ceil(tauMax/dt) + 1;
if nargin >= 5 && ~isempty(dtFixed) && ~isempty(tauMaxFixed)
    dt = dtFixed;  tauMax = tauMaxFixed;  N = round(tauMax/dt) + 1;
end
p.tauMax = tauMax;  p.tNodes = N;  p.TrueRandomTauMax = tauMax;

rpoints   = linspace(0, 1, p.rNodes);   p.rpoints   = rpoints;
taupoints = linspace(0, tauMax, N);     p.taupoints = taupoints;

fprintf('%s  omega = %8.3f   tauMax = %6.2f   N = %6d ... ', profile, om, tauMax, N);
clear giveDeltafortau
[C, tSolve] = givePDEPESol(rpoints, taupoints, p);
fprintf('%.1f s\n', tSolve);

R.omega   = om;
R.profile = profile;
R.tau     = taupoints(:);
R.Cs      = C(:,end);
R.Cavg    = 3*trapz(rpoints, C .* rpoints.^2, 2);
R.A       = p.CrateMultiplier * p.j0*p.R/(p.D0*p.c0);
end
