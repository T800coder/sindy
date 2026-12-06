function makeExp5Nyquist()
%MAKEEXP5NYQUIST  Experiment 5 Nyquist plots, scaled by f.
%
% Run runExp5ROM first. Reads Results/romCompare/A.mat ... D.mat
% (tau, dlt, Cs_P, Ca_P). Plots f*Z against w = omega/f, so every f lies on
% one curve:
%   left   Z1 = (Cavg - Cs)/delta_hat
%   right  Z2 = (1 - Cs)/delta_hat = Z1 + 3/(i omega)
% Curves (w = 0.01 to 1e4): PDE exact, algebraic, quartic.
% Points: the four PDE runs (amplitude and phase from the last 2 periods).
%
% Output: Results/comparisons/rom_nyquist.png / .pdf

here = fileparts(mfilename('fullpath'));
romD = fullfile(here,'Results','romCompare');
cmpD = fullfile(here,'Results','comparisons');
if ~exist(cmpD,'dir'); mkdir(cmpD); end

A = 3*4.3e-6*2e-6/(2e-14*51554);
CASES = {'A',2,1; 'B',40,1; 'C',20,0.01; 'D',20,100};

w = logspace(-2,4,800);  s = 1i*w;
b = sqrt(s);  t = tanh(b);
Zp = t./(b - t) - 3./s;           % f*Z1, PDE exact
Zq = (6 + s/35)./(s + 30);        % f*Z1, quartic
Za = 0.2;                         % f*Z1, algebraic

fZ1 = zeros(4,1); fZ2 = zeros(4,1); wc = zeros(4,1);
for k = 1:4
    L  = load(fullfile(romD,[CASES{k,1} '.mat']));
    om = CASES{k,2};  f = CASES{k,3};  wc(k) = om/f;
    tau = L.tau(:);  P = 2*pi/om;  m = tau >= tau(end) - 2*P;  tt = tau(m);
    M  = [ones(size(tt)) sin(om*tt) cos(om*tt)];
    c1 = M \ (L.Ca_P(m) - L.Cs_P(m));
    c2 = M \ (1 - L.Cs_P(m));
    fZ1(k) = f*(c1(3) - 1i*c1(2))/(-1i*A);
    fZ2(k) = f*(c2(3) - 1i*c2(2))/(-1i*A);
    bb = sqrt(1i*wc(k));
    fprintf('Case %s  w = %g   |fZ1 run - exact| = %.2e\n', CASES{k,1}, wc(k), ...
        abs(fZ1(k) - (tanh(bb)/(bb - tanh(bb)) - 3/(1i*wc(k)))));
end

cP = [0.12 0.23 0.45]; cA = [1.00 0.50 0.05]; cQ = [0.25 0.55 0.20];
fig = figure('Color','w','Position',[100 100 760 430]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for p = 1:2
    nexttile; hold on; box on; grid on;
    sh = (p == 2)*3./s;
    plot(real(Zp+sh), -imag(Zp+sh), '-', 'Color',cP, 'LineWidth',2, 'DisplayName','PDE (exact)');
    if p == 1
        plot(Za, 0, 'd', 'Color',cA, 'MarkerFaceColor',cA, 'MarkerSize',8, 'Clipping','off', 'DisplayName','algebraic');
    else
        plot(real(Za+sh), -imag(Za+sh), '--', 'Color',cA, 'LineWidth',1.5, 'DisplayName','algebraic');
    end
    plot(real(Zq+sh), -imag(Zq+sh), '-.', 'Color',cQ, 'LineWidth',1.5, 'DisplayName','quartic');
    if p == 1; Z = fZ1; ymax = 0.25; else; Z = fZ2; ymax = 2; end
    on = -imag(Z) <= ymax;
    plot(real(Z(on)), -imag(Z(on)), 'ko', 'MarkerSize',6, 'Clipping','off', 'DisplayName','PDE runs, cases A-D');
    for k = 1:4
        if on(k)
            text(real(Z(k))+0.006, -imag(Z(k))+0.006*ymax/0.25, CASES{k,1}, 'FontWeight','bold');
        else
            text(0.07, 0.9*ymax, sprintf('%s off scale (-Im = %.1f)', CASES{k,1}, -imag(Z(k))), 'FontSize',8);
        end
    end
    xlim([0 0.25]); ylim([0 ymax]);
    if p == 1; axis equal; xlim([0 0.25]); ylim([0 0.25]); title('Z = (C_{avg} - C_s)/\delta'); else; title('Z = (1 - C_s)/\delta'); end
    xlabel('Re(fZ)'); ylabel('-Im(fZ)');
    if p == 1; lg = legend('NumColumns',4,'FontSize',8); lg.Box = 'off'; lg.Layout.Tile = 'south'; end
end
exportgraphics(fig, fullfile(cmpD,'rom_nyquist.png'),'Resolution',300);
exportgraphics(fig, fullfile(cmpD,'rom_nyquist.pdf'),'ContentType','vector');
end
