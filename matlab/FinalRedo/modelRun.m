function [Cs, Cavg, ok] = modelRun(xi, deltaFun, tau, Cs0, Cavg0, maxStep)
%MODELRUN  Solve  dCs/dtau = xi1*Cs + xi2*Cavg + xi3*delta,  dCavg/dtau = -3*delta.
%   ok = false if the solution grows without bound (|Cs| > 10).
tau  = tau(:);
rhs  = @(t, y) [xi(1)*y(1) + xi(2)*y(2) + xi(3)*deltaFun(t); -3*deltaFun(t)];
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12, 'MaxStep', maxStep, 'Events', @blowup);
[tt, Y] = ode45(rhs, tau, [Cs0; Cavg0], opts);
if numel(tt) < numel(tau) || abs(tt(end) - tau(end)) > 1e-9*max(1, tau(end)) || any(~isfinite(Y(:)))
    ok = false;  Cs = nan(size(tau));  Cavg = nan(size(tau));
else
    ok = true;   Cs = Y(:,1);          Cavg = Y(:,2);
end
end

function [v, term, dir] = blowup(~, y)
v = 10 - abs(y(1));  term = 1;  dir = -1;
end
