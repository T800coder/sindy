function [X, ok] = simLorenzModel(Xi, E, x0, t)
%SIMLORENZMODEL  Solve dx/dt = Theta(x)*Xi from x0 on the grid t.
%   Stops (ok = false) if the state leaves |x| < 1e3, or if the solver
%   needs more than 1e5 steps or 20 s (a model that cannot be integrated).
nSteps = 0;  t0 = tic;
rhs  = @(tt, x) (prod(x(:)' .^ E, 2)' * Xi)';
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12, 'Events', @ev, 'OutputFcn', @guard);
try
    [tt, X] = ode45(rhs, t(:), x0(:), opts);
    ok = numel(tt) == numel(t) && abs(tt(end) - t(end)) < 1e-9 && all(isfinite(X(:)));
catch
    X = [];  ok = false;
end
if ~ok; X = nan(numel(t), numel(x0)); end
    function [v, term, dir] = ev(~, x)
        v = 1e3 - max(abs(x));  term = 1;  dir = -1;
    end
    function stop = guard(~, ~, flag)
        stop = false;
        if isempty(flag)
            nSteps = nSteps + 1;
            stop = nSteps > 1e5 || toc(t0) > 20;
        end
    end
end
