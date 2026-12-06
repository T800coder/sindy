%% Level 3: SINDy on the battery particle, one frequency (omega = 1)
% The same steps and helper files as exp5_pde.m, for one omega only.

%% Block 1: settings
A   = 3 * 4.3e-6 * 2e-6 / (2e-14 * 51554);  % flux amplitude, 0.025022
w   = 1;                                     % frequency omega
P   = 2*pi/w;                                % one period
dt  = P/200;                                 % 200 time points per period
ms  = min(1e-2, P/20);                       % largest solver step
lam = 10.^((12:-1:-24)/4);                   % 37 thresholds, 1000 down to 1e-6

%% Block 2: training data from the PDE
fSin  = @(t) A*sin(w*t);                     % sine flux
tau15 = (0:3000)' * dt;                      % 15 periods of time points
Rtr   = pdeRun(fSin, tau15, ms);             % PDE: Rtr.tau, .Cs, .Cavg, .delta

%% Block 3: library and target (first 5 periods)
ix    = (1:1001)';                           % rows 1 to 1001 = 5 periods
Theta = [Rtr.Cs(ix), Rtr.Cavg(ix), Rtr.delta(ix)];   % library, 1001 x 3
dCs   = dC2(Rtr.Cs(ix), dt);                 % target dCs/dtau, 1001 x 1

%% Block 4: STLSQ at every threshold
XI = zeros(numel(lam), 3);                   % one row of coefficients per lambda
for i = 1:numel(lam)
    XI(i,:) = stlsq10(Theta, dCs, lam(i), 10)';
end

%% Block 5: validation runs (not used in the fit)
fCos   = @(t) A*cos(w*t);
fSinPh = @(t) A*sin(w*t + pi/4);
fCosPh = @(t) A*cos(w*t + pi/4);
tau10  = (0:2000)' * dt;                     % 10 periods
V(1) = pdeRun(fCos, tau10, ms);
V(2) = struct('tau', Rtr.tau(1001:end), 'Cs', Rtr.Cs(1001:end), ...
              'Cavg', Rtr.Cavg(1001:end), 'delta', Rtr.delta(1001:end));
V(3) = pdeRun(fSinPh, tau10, ms);
V(4) = pdeRun(fCosPh, tau10, ms);
vFun = {fCos, fSin, fSinPh, fCosPh};

%% Block 6: solve each model on the validation runs, then choose lambda
Esim   = zeros(numel(lam), 1);               % mean error over the 4 runs (%)
stable = true(numel(lam), 1);
for i = 1:numel(lam)
    e = zeros(1, 4);
    for v = 1:4
        [CsM, ~, ok] = modelRun(XI(i,:), vFun{v}, V(v).tau, V(v).Cs(1), V(v).Cavg(1), ms);
        if ok; e(v) = 100*relErr(CsM, V(v).Cs); else; e(v) = Inf; stable(i) = false; end
    end
    Esim(i) = mean(e);
end
iSel = ruleR4(Esim, stable);                 % model just after the largest drop
xi   = XI(iSel,:);
fprintf('chosen lambda = %g\n', lam(iSel));
fprintf('dCs/dtau = %+.3f Cs %+.3f Cavg %+.3f delta\n', xi);

%% Block 7: test once on a random multisine, against Galerkin
a   = [0.54 0.91 0.82];  ph = [1.24 3.70 5.63];
raw = @(t) a(1)*sin(w/2*t + ph(1)) + a(2)*sin(w*t + ph(2)) + a(3)*sin(2*w*t + ph(3));
s   = A / max(abs(raw(linspace(0, 10*P, 200001))));   % scale so max |delta| = A
fMS = @(t) s*raw(t);
Tst = pdeRun(fMS, tau10, ms);
CsS = modelRun(xi,          fMS, Tst.tau, 1, 1, ms);  % SINDy model
CsG = modelRun([-35 35 -10], fMS, Tst.tau, 1, 1, ms); % Galerkin model
fprintf('test error: SINDy %.3g %%, Galerkin %.3g %%\n', ...
        100*relErr(CsS, Tst.Cs), 100*relErr(CsG, Tst.Cs));
plot(Tst.tau/P, Tst.Cs, 'k-', Tst.tau/P, CsG, 'r-', Tst.tau/P, CsS, 'b--');
xlabel('\tau / P'); ylabel('C_s'); legend('PDE', 'Galerkin', 'SINDy'); xlim([8 10]);
