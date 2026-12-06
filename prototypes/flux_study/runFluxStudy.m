%% CL 443 — effect of the applied flux shape on surface and average concentration
%
%  Run this file one section at a time (Ctrl+Enter in each %% block).
%  Requires: solveParticle.m, fluxLibrary.m  (both in this folder).
%
%  The question being asked: for the SAME total lithium removed, how much does
%  the SHAPE of the applied current change the surface concentration?

clear; clc; close all

%% Settings shared by every run
d0     = 0.05;                 % mean flux level
tauMax = 4.0;                  % length of each run
C0     = 0.90;                 % start close to full
fConst = @(C) 0.10;            % constant diffusivity, same as 'const' in giveFforC.m

% NMC811 diffusivity, same Gompertz fit as nmc811AMIDRFitted5 in giveFforC.m
a = 0.1008; b = -8.2105; c = 0.6986; d = 0.0009;
fNMC = @(C) d + (a-d).*exp(-exp(-b.*(min(max(C,0),1)-c)));

opts = struct('C0',C0,'tauMax',tauMax,'rNodes',400,'tNodes',1600);

names = {'constant','step','rampUp','rampDown','sinusoidal','cosine'};
labels = {'constant','step','ramp up','ramp down','sinusoidal','cosine'};
cols  = [0.165 0.471 0.839; 0.922 0.408 0.204; 0.106 0.686 0.478;
         0.929 0.631 0.000; 0.910 0.482 0.643; 0.000 0.514 0.000];

%% STUDY 1 — six flux shapes, identical total charge
S = struct();
for k = 1:numel(names)
    fh = fluxLibrary(names{k}, d0, tauMax);
    [tau, C, Cs, Cavg, delta] = solveParticle(fh, fConst, opts);
    S(k).name  = labels{k};   S(k).tau = tau;     S(k).C    = C;
    S(k).Cs    = Cs;          S(k).Cavg = Cavg;   S(k).delta = delta;
    S(k).gap   = Cavg - Cs;
    fprintf('%-12s  Cs_min = %.4f   Cavg_end = %.4f   max gap = %.4f   charge = %.4f\n', ...
        labels{k}, min(Cs), Cavg(end), max(S(k).gap), Cavg(1)-Cavg(end));
end
fprintf('\nAll six should show the SAME charge removed and the SAME Cavg_end.\n');
fprintf('If they do, any difference in Cs_min is caused purely by the flux shape.\n');

%% FIGURE 1 — the three primary signals
figure('Color','w','Position',[80 80 820 720]);
ttl = {'Applied flux \delta', 'Surface concentration C_s', 'Average concentration C_{avg}'};
fld = {'delta','Cs','Cavg'};
for p = 1:3
    subplot(3,1,p); hold on; box off
    for k = 1:numel(S), plot(S(k).tau, S(k).(fld{p}), 'Color', cols(k,:), 'LineWidth', 1.8); end
    ylabel(ttl{p}); grid on; set(gca,'GridAlpha',0.15)
    if p==1, legend(labels,'Location','northeast','NumColumns',3,'Box','off'); end
    if p==3, xlabel('dimensionless time  \tau'); end
end

%% FIGURE 2 — the diffusion lag, and the minimum surface concentration reached
figure('Color','w','Position',[80 80 980 380]);
subplot(1,2,1); hold on; box off
for k = 1:numel(S), plot(S(k).tau, S(k).gap, 'Color', cols(k,:), 'LineWidth', 1.8); end
xlabel('dimensionless time  \tau'); ylabel('C_{avg} - C_s')
title('Diffusion lag: how far the surface falls behind the bulk')
legend(labels,'Location','southeast','NumColumns',2,'Box','off'); grid on; set(gca,'GridAlpha',0.15)

subplot(1,2,2)
mins = arrayfun(@(s) min(s.Cs), S);
[sorted, order] = sort(mins);
bh = barh(sorted, 'FaceColor','flat'); bh.CData = cols(order,:);
set(gca,'YTick',1:numel(S),'YTickLabel',labels(order),'YDir','reverse'); box off
xlabel('minimum surface concentration reached')
title('Same charge removed, very different minimum')
for i = 1:numel(sorted), text(sorted(i)+0.004, i, sprintf('%.3f',sorted(i)), 'VerticalAlignment','middle'); end
xlim([0 0.32]); grid on; set(gca,'GridAlpha',0.15)

%% STUDY 2 — test the quasi-steady law   C_avg - C_s = delta / (5 f)
%
%  Derivation (worth being able to reproduce): assume the profile has settled
%  into the shape C = A + B r^2 while the whole particle drains uniformly at
%  dC/dtau = -3*delta. Substituting into the PDE gives B = -delta/(2f), and
%  then C_avg - C_s = -2B/5 = delta/(5f).
figure('Color','w','Position',[80 80 560 480]); hold on; box off
fprintf('\nQuasi-steady law check (after the initial transient):\n');
for k = 1:numel(S)
    m    = S(k).tau > 0.6;
    pred = S(k).delta / (5*0.10);
    plot(pred(m), S(k).gap(m), '.', 'Color', cols(k,:), 'MarkerSize', 7);
    ae = mean(abs(S(k).gap(m) - pred(m)));
    fprintf('  %-12s mean |gap - delta/5f| = %.5f   (%.1f%% of the gap range)\n', ...
        labels{k}, ae, 100*ae/(max(S(k).gap)-min(S(k).gap)));
end
plot([0 0.23],[0 0.23],'k--','LineWidth',1.4)
xlabel('quasi-steady prediction  \delta / 5f'); ylabel('measured  C_{avg} - C_s')
title('A simple algebraic law, and where it breaks')
legend([labels {'1:1'}],'Location','northwest','Box','off'); axis([0 0.23 0 0.23])
grid on; set(gca,'GridAlpha',0.15)

%% STUDY 3 — frequency sweep with a sinusoidal flux
omegas = [0.25 0.5 1 2 4 8 16 32 64];
amp = zeros(size(omegas)); phase = zeros(size(omegas));
fprintf('\nFrequency sweep:\n   omega   gap amp   attenuation   phase lag (deg)\n');
for i = 1:numel(omegas)
    w  = omegas(i);
    tm = max(8.0, 10*2*pi/w);
    o2 = opts; o2.tauMax = tm; o2.tNodes = 5000;
    fh = @(t) d0*(1 + sin(w*t));
    [tau, ~, Cs, Cavg, delta] = solveParticle(fh, fConst, o2);
    g = Cavg - Cs;
    m = tau > 0.5*max(tau);                       % keep only the periodic part
    A = [sin(w*tau(m)), cos(w*tau(m))];
    cg = A \ (g(m)     - mean(g(m)));
    cd = A \ (delta(m) - mean(delta(m)));
    amp(i)   = hypot(cg(1), cg(2));
    phase(i) = rad2deg(atan2(cg(2),cg(1)) - atan2(cd(2),cd(1)));
    phase(i) = mod(phase(i)+180, 360) - 180;
    fprintf('  %6.2f  %8.5f  %11.3f  %14.1f\n', w, amp(i), amp(i)/(d0/(5*0.10)), phase(i));
end

figure('Color','w','Position',[80 80 980 400]);
subplot(1,2,1); loglog(omegas, amp, 'o-', 'LineWidth',1.8, 'MarkerSize',6); hold on; box off
yline(d0/(5*0.10), ':', 'quasi-steady limit  \delta_1/5f');
wf = logspace(log10(3), log10(90), 50);
loglog(wf, d0./sqrt(0.10*wf), '--', 'LineWidth',1.6)
xline(25*0.10, '-.', '\omega* = 25f');
xlabel('forcing frequency  \omega'); ylabel('amplitude of C_{avg}-C_s')
title('Amplitude falls once forcing outruns diffusion'); grid on

subplot(1,2,2); semilogx(omegas, phase, 'o-', 'LineWidth',1.8, 'MarkerSize',6); hold on; box off
yline(-45, '--', '-45\circ  semi-infinite (Warburg) limit');
xlabel('forcing frequency  \omega'); ylabel('phase lag behind \delta  (degrees)')
title('...and lags, saturating at -45\circ'); ylim([-50 5]); grid on

%% STUDY 4 — constant diffusivity versus the real NMC811 f(C)
figure('Color','w','Position',[80 80 980 380]);
subplot(1,2,1); Cg = linspace(0,1,300);
semilogy(Cg, 0.10*ones(size(Cg)), 'LineWidth',1.8); hold on; box off
semilogy(Cg, fNMC(Cg), 'LineWidth',1.8)
xlabel('concentration  C'); ylabel('f(C)'); title('The two diffusivity models')
legend({'constant  f = 0.10','NMC811  f(C)'},'Location','southwest','Box','off'); grid on

subplot(1,2,2); hold on; box off
fh = fluxLibrary('constant', d0, tauMax);
for fm = {fConst, fNMC}
    [~, ~, Cs, Cavg] = solveParticle(fh, fm{1}, opts);
    plot(Cavg, Cavg - Cs, 'LineWidth',1.8)
end
set(gca,'XDir','reverse')
xlabel('state of charge  C_{avg}   (discharge \rightarrow)'); ylabel('C_{avg} - C_s')
title('Same current: the lag is worst when the particle is full')
legend({'constant  f = 0.10','NMC811  f(C)'},'Location','northwest','Box','off'); grid on

%% STUDY 5 — surface against bulk over one forcing cycle (hysteresis loops)
figure('Color','w','Position',[80 80 560 480]); hold on; box off
for w = [1 4 16 64]
    tm = max(8.0, 6*2*pi/w);
    o2 = opts; o2.tauMax = tm; o2.tNodes = 5000;
    [tau, ~, Cs, Cavg] = solveParticle(@(t) d0*(1+sin(w*t)), fConst, o2);
    m = tau > 0.6*max(tau);
    plot(Cavg(m), Cs(m), 'LineWidth',1.7)
end
xlabel('average concentration  C_{avg}'); ylabel('surface concentration  C_s')
title('Surface against bulk, over one forcing cycle')
legend({'\omega = 1','\omega = 4','\omega = 16','\omega = 64'},'Location','southeast','Box','off')
grid on; set(gca,'GridAlpha',0.15)

%% Export the numbers for the write-up
T = table(omegas.', amp.', (amp/(d0/(5*0.10))).', phase.', ...
    'VariableNames', {'omega','gap_amplitude','attenuation','phase_lag_deg'});
writetable(T, 'frequency_response.csv');
fprintf('\nWrote frequency_response.csv\n');
