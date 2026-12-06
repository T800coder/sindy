function R = pdeRun(deltaFun, tau, maxStep, C0)
%PDERUN  Particle PDE with pdepe: spherical (m = 2), constant f = 1,
%   f dC/dr = -delta at r = 1, symmetry at r = 0, C(r,0) = 1.
%   Same solver settings as the supplied particle solver: 1000 radial
%   points, RelTol = AbsTol = 1e-9, MaxStep <= 1e-2.
%   deltaFun : vectorised handle delta(tau);  tau : output times.
%   Returns R.tau, R.Cs, R.Cavg, R.delta (columns).
if nargin < 4; C0 = 1; end
tau  = tau(:)';
r    = linspace(0, 1, 1000);
opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-9, 'MaxStep', maxStep);
pdefun = @(x, t, u, dudx) deal(1, dudx, 0);
icfun  = @(x) C0;
bcfun  = @(xl, ul, xr, ur, t) deal(0, 1, deltaFun(t), 1);
sol = pdepe(2, pdefun, icfun, bcfun, r, tau, opts);
R.tau   = tau(:);
R.Cs    = sol(:, end);
R.Cavg  = 3*trapz(r, sol .* r.^2, 2);
R.delta = deltaFun(R.tau);
end
