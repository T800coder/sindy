function L = runLorenzSINDy()
%RUNLORENZSINDY  Verification of the SINDy code on the Lorenz system.
%
% Settings of Brunton, Proctor & Kutz (PNAS 2016) and their published code:
%   sigma = 10, beta = 8/3, rho = 28, start (-8, 7, 27),
%   dt = 0.001, t from 0.001 to 100, polynomial library up to order 5,
%   lambda = 0.025, 10 iterations.
% Three ways of getting the derivative:
%   A  exact (from the equations)
%   B  exact + Gaussian noise of size 1 (as in the published code)
%   C  second-order finite differences of the state data
% Then a lambda sweep for B and C: number of active, wrong and missing terms.

sigma = 10; beta = 8/3; rho = 28;
f  = @(t,x) [sigma*(x(2)-x(1)); x(1)*(rho-x(3))-x(2); x(1)*x(2)-beta*x(3)];
dt = 0.001;  t = (dt:dt:100)';
opts = odeset('RelTol',1e-12,'AbsTol',1e-12*ones(1,3));
[~, X] = ode45(f, t, [-8; 7; 27], opts);

[Theta, names] = poolPolynomial(X, 5, {'x','y','z'});
truth = zeros(numel(names), 3);
truth(strcmp(names,'x'),1)   = -sigma;  truth(strcmp(names,'y'),1)   = sigma;
truth(strcmp(names,'x'),2)   = rho;     truth(strcmp(names,'y'),2)   = -1;
truth(strcmp(names,'x*z'),2) = -1;
truth(strcmp(names,'z'),3)   = -beta;   truth(strcmp(names,'x*y'),3) = 1;

dXexact = zeros(size(X));
for i = 1:size(X,1); dXexact(i,:) = f(0, X(i,:)')'; end
rng(0);
dX = { dXexact, dXexact + randn(size(X)), ddt2(X, dt) };
caseName = {'A exact derivative', 'B exact + noise (eps = 1)', 'C finite differences'};

for c = 1:3
    Xi = stlsqSINDy(Theta, dX{c}, 0.025, 10);
    nAct  = nnz(Xi);  nWrong = nnz(Xi ~= 0 & truth == 0);
    fprintf('\n=== Case %s: %d active terms (true 7), %d wrong, max |coef error| = %.2e\n', ...
        caseName{c}, nAct, nWrong, max(abs(Xi(:) - truth(:))));
    printEq(Xi, names);
    L.Xi{c} = Xi;
end

lams = logspace(-4, 1.5, 23);
for c = 2:3
    fprintf('\nlambda sweep, case %s\n   lambda    active  wrong  missing\n', caseName{c});
    for lam = lams
        Xi = stlsqSINDy(Theta, dX{c}, lam, 10);
        fprintf('  %8.2e   %4d   %4d   %4d\n', lam, nnz(Xi), nnz(Xi ~= 0 & truth == 0), nnz(Xi == 0 & truth ~= 0));
    end
end
L.names = names;  L.truth = truth;
end

function printEq(Xi, names)
v = 'xyz';
for k = 1:3
    s = sprintf('  d%s/dt =', v(k));
    for i = find(Xi(:,k) ~= 0)'
        s = [s sprintf('  %+.4f %s', Xi(i,k), names{i})]; %#ok<AGROW>
    end
    disp(s);
end
end

function d = ddt2(x, h)
d = zeros(size(x));
d(2:end-1,:) = (x(3:end,:) - x(1:end-2,:)) / (2*h);
d(1,:)   = (-3*x(1,:) + 4*x(2,:) - x(3,:)) / (2*h);
d(end,:) = ( 3*x(end,:) - 4*x(end-1,:) + x(end-2,:)) / (2*h);
end
