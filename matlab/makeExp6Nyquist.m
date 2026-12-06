function makeExp6Nyquist()
%MAKEEXP6NYQUIST  Experiment 6 Nyquist plots, constant f = 1.
%
% Run runExp6SINDy first. Reads Results/exp6/exp6_data.mat and
% Results/exp6/exp6_sindy.mat.
%
% Two panels (both kept for now, one to be chosen later):
%   left   Z = (Cavg - Cs)/delta_hat
%   right  Z = (1 - Cs)/delta_hat  (= left + 3/s, as in Mishra et al.)
% Curves, omega = 0.01 to 1e4:
%   PDE exact transfer function, quartic model,
%   SINDy L2 4 terms, SINDy L1/L2 3 terms.
% Points: the pdepe sine runs (amplitude and phase from the last 2 periods).
%
% Output: Results/exp6/exp6_nyquist.png / .pdf

outDir = fullfile('Results','exp6');
load(fullfile(outDir,'exp6_data.mat'),'runs');
load(fullfile(outDir,'exp6_sindy.mat'),'S');
f = S.f;  A = S.A;

w = logspace(-2, 4, 800);  s = 1i*w;

% ---- transfer functions, Z1 = (Cavg - Cs)/delta_hat ----------------------
b      = sqrt(s/f);  t = tanh(b);
Zpde   = t./(f*(b - t)) - 3./s;
Zquart = linZ1(s, -30*f, 30*f, -9, -1/(35*f));

x4 = pickRow(S.rows, 'L2', 4);
x3 = pickRow(S.rows, 'L2', 3);
Zs4 = linZ1(s, x4(1), x4(2), x4(3), x4(4));
Zs3 = linZ1(s, x3(1), x3(2), x3(3), 0);

% ---- pdepe run points ---------------------------------------------------
nR = numel(runs);  Z1run = zeros(nR,1);  Z2run = zeros(nR,1);  isT = false(nR,1);
dhat = -1i*A;                          % delta = A sin(w t)  ->  phasor -iA
for k = 1:nR
    r  = runs(k);  om = r.omega;  P = 2*pi/om;
    m  = r.tau >= r.tau(end) - 2*P;
    tt = r.tau(m);
    M  = [ones(size(tt)) sin(om*tt) cos(om*tt)];
    c1 = M \ (r.Cavg(m) - r.Cs(m));
    c2 = M \ (1 - r.Cs(m));
    Z1run(k) = (c1(3) - 1i*c1(2))/dhat;
    Z2run(k) = (c2(3) - 1i*c2(2))/dhat;
    isT(k)   = r.isTest;
    fprintf('omega %8.3f   |Z1 run - exact| = %.2e\n', om, ...
        abs(Z1run(k) - (tanh(sqrt(1i*om/f))/(f*(sqrt(1i*om/f)-tanh(sqrt(1i*om/f)))) - 3/(1i*om))));
end

% ---- plot ---------------------------------------------------------------
cP = [0.12 0.23 0.45]; cQ = [0.25 0.55 0.20];
cS4 = [0.84 0.15 0.16]; cS3 = [0.58 0.40 0.74];
fig = figure('Color','w','Position',[100 100 760 430]);
tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for p = 1:2
    nexttile; hold on; box on; grid on;
    sh = (p == 2) * 3./s;
    plot(real(Zpde+sh),   -imag(Zpde+sh),   '-',  'Color',cP, 'LineWidth',2,   'DisplayName','PDE (exact)');
    plot(real(Zquart+sh), -imag(Zquart+sh), '-.', 'Color',cQ, 'LineWidth',1.5, 'DisplayName','quartic');
    plot(real(Zs4+sh),    -imag(Zs4+sh),    '--', 'Color',cS4,'LineWidth',1.3, 'DisplayName','SINDy L2, 4 terms');
    plot(real(Zs3+sh),    -imag(Zs3+sh),    ':',  'Color',cS3,'LineWidth',1.6, 'DisplayName','SINDy L1 / L2, 3 terms');
    if p == 1; Zr = Z1run; else; Zr = Z2run; end
    plot(real(Zr(~isT)), -imag(Zr(~isT)), 'ko', 'MarkerSize',4, 'DisplayName','pdepe runs (training)');
    plot(real(Zr(isT)),  -imag(Zr(isT)),  'ks', 'MarkerSize',4, 'MarkerFaceColor','k', 'DisplayName','pdepe runs (hold-out)');
    axis equal; xlim([0 0.25]);
    if p == 1; ylim([0 0.25]); title('Z = (C_{avg} - C_s)/\delta'); else; ylim([0 0.5]); title('Z = (1 - C_s)/\delta'); end
    xlabel('Re(Z)'); ylabel('-Im(Z)');
    if p == 1; lg = legend('NumColumns',4,'FontSize',7); lg.Box = 'off'; lg.Layout.Tile = 'south'; end
end
exportgraphics(fig, fullfile(outDir,'exp6_nyquist.png'),'Resolution',300);
exportgraphics(fig, fullfile(outDir,'exp6_nyquist.pdf'),'ContentType','vector');
end

% =========================================================================
function Z1 = linZ1(s, a1, a2, b, c)
% dCavg/dtau = -3 delta ; dCs/dtau = a1 Cs + a2 Cavg + b delta + c ddelta
Cs = (-3*a2./s + b + c*s) ./ (s - a1);
Z1 = -3./s - Cs;
end

function xi = pickRow(rows, lib, n)
for j = 1:numel(rows)
    if strcmp(rows{j}.lib, lib) && rows{j}.nterms == n; xi = rows{j}.xi; return; end
end
error('No %s model with %d terms in exp6_sindy.mat', lib, n);
end
