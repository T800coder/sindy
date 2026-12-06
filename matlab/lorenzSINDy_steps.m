%% SINDy on the Lorenz system, step by step
% Run this file one section at a time: click inside a section and press
% Ctrl+Enter (Windows) or Cmd+Enter (Mac), or use "Run Section" in the
% Editor tab. Read the output of each section before running the next.
%
% Needs two functions in the same folder:
%   poolPolynomial.m  (builds the library of candidate terms)
%   stlsqSINDy.m      (sequential thresholded least squares)

%% Step 0. Inputs  (change these to experiment)
clear; clc; close all;

sigma = 10;  rho = 28;  beta = 8/3;   % Lorenz parameters
x0    = [-8; 7; 27];                  % starting point
dt    = 0.001;                        % time between data points
tEnd  = 100;                          % length of the data record

polyOrder = 5;          % library: all polynomials in x, y, z up to this order
lambda    = 0.025;      % threshold: coefficients smaller than this are removed
nIter     = 10;         % number of threshold-and-refit passes

derivMethod = 'fd';     % 'exact' | 'noisy' | 'fd'  (how dX/dt is obtained)
noiseSize   = 1;        % used only when derivMethod = 'noisy'

%% Step 1. Generate the data
lorenz = @(t,x) [ sigma*(x(2) - x(1));
                  x(1)*(rho - x(3)) - x(2);
                  x(1)*x(2) - beta*x(3) ];
t    = (dt:dt:tEnd)';
opts = odeset('RelTol',1e-12,'AbsTol',1e-12*ones(1,3));
[~, X] = ode45(lorenz, t, x0, opts);       % X is N x 3, columns x, y, z

fprintf('Data: %d time points, %d states\n', size(X,1), size(X,2));
figure; plot3(X(:,1), X(:,2), X(:,3), 'LineWidth', 0.5);
xlabel('x'); ylabel('y'); zlabel('z'); title('Lorenz data'); grid on; view(-30,20);

%% Step 2. Time derivatives dX/dt
switch derivMethod
    case 'exact'      % from the equations themselves
        dX = zeros(size(X));
        for i = 1:size(X,1); dX(i,:) = lorenz(0, X(i,:)')'; end
    case 'noisy'      % exact plus random noise
        dX = zeros(size(X));
        for i = 1:size(X,1); dX(i,:) = lorenz(0, X(i,:)')'; end
        rng(0);  dX = dX + noiseSize*randn(size(dX));
    case 'fd'         % second-order finite differences of the data only
        dX = zeros(size(X));
        dX(2:end-1,:) = (X(3:end,:) - X(1:end-2,:)) / (2*dt);
        dX(1,:)   = (-3*X(1,:)   + 4*X(2,:)     - X(3,:))     / (2*dt);
        dX(end,:) = ( 3*X(end,:) - 4*X(end-1,:) + X(end-2,:)) / (2*dt);
end
fprintf('Derivative method: %s\n', derivMethod);

%% Step 3. Library of candidate terms Theta(X)
[Theta, names] = poolPolynomial(X, polyOrder, {'x','y','z'});
fprintf('Library: %d candidate terms\n', size(Theta,2));
disp(names(1:10));      % first few terms: 1, x, y, z, x*x, x*y, ...

%% Step 4. Sparse regression (STLSQ)
Xi = stlsqSINDy(Theta, dX, lambda, nIter);   % size: (number of terms) x 3
fprintf('Active terms: %d (the true Lorenz system has 7)\n', nnz(Xi));

%% Step 5. Show the equations found and compare with the true ones
truth = zeros(numel(names), 3);
truth(strcmp(names,'x'),1)   = -sigma;  truth(strcmp(names,'y'),1)   = sigma;
truth(strcmp(names,'x'),2)   = rho;     truth(strcmp(names,'y'),2)   = -1;
truth(strcmp(names,'x*z'),2) = -1;
truth(strcmp(names,'z'),3)   = -beta;   truth(strcmp(names,'x*y'),3) = 1;

lhs = {'dx/dt','dy/dt','dz/dt'};
for k = 1:3
    s = sprintf('%s =', lhs{k});
    for i = find(Xi(:,k) ~= 0)'
        s = [s sprintf('  %+.4f %s', Xi(i,k), names{i})]; %#ok<AGROW>
    end
    disp(s);
end
fprintf('Wrong terms: %d,  missing terms: %d,  max coefficient error: %.2e\n', ...
    nnz(Xi ~= 0 & truth == 0), nnz(Xi == 0 & truth ~= 0), max(abs(Xi(:) - truth(:))));

%% Step 6. Simulate the SINDy model and compare with the true system
model = @(t,x) (poolPolynomial(x', polyOrder, {'x','y','z'}) * Xi)';
tSim  = (0:0.002:20)';
[~, Xtrue] = ode45(lorenz, tSim, x0, odeset('RelTol',1e-10,'AbsTol',1e-10));
[~, Xsind] = ode45(model,  tSim, x0, odeset('RelTol',1e-10,'AbsTol',1e-10));

figure;
subplot(1,2,1);
plot3(Xtrue(:,1),Xtrue(:,2),Xtrue(:,3),'b'); hold on;
plot3(Xsind(:,1),Xsind(:,2),Xsind(:,3),'r--');
legend('Lorenz','SINDy'); grid on; view(-30,20); title('Attractor');
subplot(1,2,2);
plot(tSim, Xtrue(:,1),'b', tSim, Xsind(:,1),'r--');
xlabel('t'); ylabel('x'); legend('Lorenz','SINDy'); title('x(t) from the same start');

%% Step 7. Effect of lambda
lams = logspace(-4, 1.5, 12);
fprintf('\n  lambda     terms  wrong  missing\n');
for lam = lams
    XiL = stlsqSINDy(Theta, dX, lam, nIter);
    fprintf('  %8.2e   %4d   %4d   %4d\n', lam, nnz(XiL), ...
        nnz(XiL ~= 0 & truth == 0), nnz(XiL == 0 & truth ~= 0));
end
