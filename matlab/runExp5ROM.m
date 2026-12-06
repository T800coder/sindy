function runExp5ROM()
%RUNEXP5ROM  Experiment 5: full PDE vs the two-equation parabolic model.
%
% Four cases, all with delta(tau) = A sin(omega tau) and CONSTANT f
% (the reduced model of Mishra et al. is derived for constant diffusivity):
%
%   A  omega = 2    f = 1        low-frequency sine
%   B  omega = 40   f = 1        high-frequency sine
%   C  omega = 20   f = 0.01     low diffusivity   (reuses Experiment 3)
%   D  omega = 20   f = 100      high diffusivity  (reuses Experiment 3)
%
% Cases C and D are the constDiff_0p01 and constDiff_100 runs already in
% Results/diffusivitySweep. Cases A and B are two new PDE solves. The PDE
% solver is not modified in any way; runReducedModel.m and
% runQuarticModel.m are standalone
% approximation evaluated on the PDE's own time grid.
%
% Outputs
%   Results/romCompare/<case>.mat            PDE + ROM for that case
%   Results/romCompare/rom_<case>_Cs.png     main comparison, Cs vs tau
%   Results/comparisons/rom_Cavg_panels.png
%   Results/comparisons/rom_Cs_vs_delta_panels.png
%   Results/tables/rom_errors.csv
%
% Also writes Results/comparisons/exp1_flux_profiles.png, the six applied
% flux profiles of Experiment 1.

close all;
here = fileparts(mfilename('fullpath'));
root = fullfile(here,'Results');
romD = fullfile(root,'romCompare');
cmpD = fullfile(root,'comparisons');
tabD = fullfile(root,'tables');
for d = {romD,cmpD,tabD}
    if ~exist(d{1},'dir'); mkdir(d{1}); end
end

fontname = 'Cambria Math';  interp = 'latex';
lw = 1.6;  tick_fs = 11;  label_fs = 14;  title_fs = 13;
PDEC = [0.00 0.35 0.60];    % full PDE
ROMC = [0.85 0.33 0.10];    % algebraic two-variable model
QC   = [0.25 0.55 0.20];    % quartic dCs/dtau model

delta0 = 4.3e-6*2e-6/(2e-14*51554);
A      = 3*delta0;                       % 0.025022, as everywhere else

%% ---------- the six Experiment 1 flux profiles -------------------------
tt = linspace(0,10,4000);
ML = [0 0.447 0.741; 0.85 0.325 0.098; 0.929 0.694 0.125;
      0.494 0.184 0.556; 0.466 0.674 0.188; 0.301 0.745 0.933];
P = { 'const',      A*ones(size(tt));
      'stepUp',     A*(1 + 0.5*tanh(20*(tt-5)));
      'linear',     A*tt/10;
      'linearDown', A*(1 - tt/10);
      'sin',        A*sin(20*tt);
      'cos',        A*cos(20*tt) };
fh = newFig(20,11); hold on;
for i = 1:size(P,1)
    plot(tt, P{i,2}, '-', 'Color',ML(i,:), 'LineWidth',2.4-0.25*i, 'DisplayName',P{i,1});
end
yline(0,'-','Color',[0.6 0.6 0.6],'LineWidth',0.6,'HandleVisibility','off');
dressIt('$\tau$','$\delta(\tau)$','Applied Flux Profiles, Experiment 1');
xlim([0 10]);
legend('Location','eastoutside','Interpreter','none','FontName',fontname,'FontSize',11);
saveIt(fh, fullfile(cmpD,'exp1_flux_profiles'));

%% ---------- the four cases ---------------------------------------------
CASES = { 'A','Low-frequency sine',   2, 1,    '';
          'B','High-frequency sine',  40, 1,   '';
          'C','Low diffusivity',      20, 0.01, fullfile(root,'diffusivitySweep','constDiff_0p01.mat');
          'D','High diffusivity',     20, 100,  fullfile(root,'diffusivitySweep','constDiff_100.mat') };
WIN = [0 10; 5 6; 5 6; 5 6];      % plotting window per case

Dat = cell(size(CASES,1),1);
rows = {};

for i = 1:size(CASES,1)
    key = CASES{i,1}; name = CASES{i,2};
    om  = CASES{i,3}; f = CASES{i,4}; src = CASES{i,5};

    if isempty(src)
        % ---- new PDE run; identical settings to every other run --------
        fprintf('Case %s: solving PDE, omega = %g, f = %g ...\n', key, om, f);
        opts = struct( ...
            'tag',              sprintf('rom_case_%s',key), ...
            'outDir',           romD, ...
            'Deltavstauprofile','sin', ...
            'Omega',             om, ...
            'FvsCprofile',      'const', ...
            'D0multiplier',      f, ...
            'C0vsrprofile',     'uniform');
        M = runOneCase(opts);
        L = load(fullfile(romD, sprintf('rom_case_%s.mat',key)));
    else
        fprintf('Case %s: reusing %s\n', key, src);
        L = load(src);
    end

    tau  = L.taupoints(:);
    dlt  = L.flux_profile(:);
    Cs_P = L.Cs_PDEPE(:);
    Ca_P = L.Cavg_PDEPE(:);

    % ---- the reduced model, on the PDE's own time grid -----------------
    R = runReducedModel(tau, dlt, f, Ca_P(1));
    Qm = runQuarticModel(tau, @(t) A*sin(om*t), @(t) A*om*cos(om*t), ...
                         f, Ca_P(1), Cs_P(1));

    Dat{i} = struct('key',key,'name',name,'omega',om,'f',f,'tau',tau, ...
                    'delta',dlt,'CsP',Cs_P,'CaP',Ca_P, ...
                    'CsR',R.Cs,'CaR',R.Cavg,'CsQ',Qm.Cs,'CaQ',Qm.Cavg);

    eCs = Cs_P - R.Cs;  eCa = Ca_P - R.Cavg;
    rows{end+1} = struct('case',{key}, 'omega',om, 'f',f, ...
        'maxErrCs', max(abs(eCs)), ...
        'rmsErrCs', sqrt(mean(eCs.^2)), ...
        'maxErrCavg', max(abs(eCa)), ...
        'maxErrCs_quartic', max(abs(Cs_P - Qm.Cs)), ...
        'rmsErrCs_quartic', sqrt(mean((Cs_P - Qm.Cs).^2))); %#ok<AGROW>

    save(fullfile(romD,[key '.mat']),'tau','dlt','Cs_P','Ca_P','R','-v7.3');

    % ---- main figure: Cs, PDE vs model ---------------------------------
    m = tau >= WIN(i,1) & tau <= WIN(i,2);
    fh = newFig(20,11); hold on;
    plot(tau(m), Cs_P(m), '-',  'Color',PDEC,'LineWidth',2.2,'DisplayName','full PDE');
    plot(tau(m), R.Cs(m), '--', 'Color',ROMC,'LineWidth',1.6,'DisplayName','algebraic two-variable model');
    plot(tau(m), Qm.Cs(m), '-.', 'Color',QC,'LineWidth',1.6,'DisplayName','quartic dCs/dtau model');
    yline(1,'-','Color',[0.6 0.6 0.6],'LineWidth',0.6,'HandleVisibility','off');
    dressIt('$\tau$','$C_s$', sprintf('Case %s: %s  ($\\omega=%g$, $f=%g$)',key,name,om,f));
    xlim(WIN(i,:));
    legend('Location','best','Interpreter','none','FontName',fontname,'FontSize',11);
    saveIt(fh, fullfile(romD,sprintf('rom_%s_Cs',key)));

end

%% ---------- Cavg, four panels ------------------------------------------
fh = newFig(20,14);
t = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for i = 1:4
    D = Dat{i}; nexttile; hold on;
    m = D.tau >= WIN(i,1) & D.tau <= WIN(i,2);
    plot(D.tau(m), D.CaP(m), '-',  'Color',PDEC,'LineWidth',2.4,'DisplayName','full PDE');
    plot(D.tau(m), D.CaR(m), '--', 'Color',ROMC,'LineWidth',1.6,'DisplayName','algebraic');
    plot(D.tau(m), D.CaQ(m), '-.', 'Color',QC,'LineWidth',1.4,'DisplayName','quartic');
    title(sprintf('Case %s  ($\\omega=%g$, $f=%g$)',D.key,D.omega,D.f), ...
          'Interpreter',interp,'FontName',fontname,'FontSize',11);
    xlabel('$\tau$','Interpreter',interp,'FontSize',12,'FontName',fontname);
    ylabel('$C_{\mathrm{avg}}$','Interpreter',interp,'FontSize',12,'FontName',fontname);
    set(gca,'FontName',fontname,'FontSize',9); grid on; box on; xlim(WIN(i,:));
    if i == 1
        legend('Location','best','Interpreter','none','FontName',fontname,'FontSize',9);
    end
end
saveIt(fh, fullfile(cmpD,'rom_Cavg_panels'));

%% ---------- Cs against delta, four panels -------------------------------
fh = newFig(20,15);
t = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for i = 1:4
    D = Dat{i}; nexttile; hold on;
    m = D.tau >= 10 - 2*(2*pi/D.omega);
    plot(D.delta(m), D.CsP(m), '-',  'Color',PDEC,'LineWidth',2.4,'DisplayName','full PDE');
    plot(D.delta(m), D.CsR(m), '--', 'Color',ROMC,'LineWidth',1.6,'DisplayName','algebraic');
    plot(D.delta(m), D.CsQ(m), '-.', 'Color',QC,'LineWidth',1.4,'DisplayName','quartic');
    xline(0,'-','Color',[0.6 0.6 0.6],'LineWidth',0.5,'HandleVisibility','off');
    title(sprintf('Case %s  ($\\omega=%g$, $f=%g$)',D.key,D.omega,D.f), ...
          'Interpreter',interp,'FontName',fontname,'FontSize',11);
    xlabel('$\delta$','Interpreter',interp,'FontSize',12,'FontName',fontname);
    ylabel('$C_s$','Interpreter',interp,'FontSize',12,'FontName',fontname);
    set(gca,'FontName',fontname,'FontSize',9); grid on; box on;
    if i == 1
        legend('Location','best','Interpreter','none','FontName',fontname,'FontSize',9);
    end
end
saveIt(fh, fullfile(cmpD,'rom_Cs_vs_delta_panels'));

%% ---------- error table -------------------------------------------------
T = struct2table([rows{:}]);
writetable(T, fullfile(tabD,'rom_errors.csv'));
fprintf('\n'); disp(T);
fprintf('Figures in %s and %s\n', romD, cmpD);

% =====================================================================
    function fh = newFig(wcm,hcm)
        w = wcm/2.54; h = hcm/2.54;
        fh = figure('Units','inches','Position',[1 1 w h],'Color','w','Visible','off');
        set(fh,'PaperUnits','inches','PaperPosition',[0 0 w h],'PaperSize',[w h]);
    end
    function dressIt(xl,yl,ttl)
        xlabel(xl,'Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        ylabel(yl,'Interpreter',interp,'FontSize',label_fs,'FontName',fontname);
        title(ttl,'Interpreter',interp,'FontName',fontname,'FontSize',title_fs);
        set(gca,'FontName',fontname,'FontSize',tick_fs); grid on; box on;
    end
    function saveIt(fh,name)
        exportgraphics(fh,[name '.png'],'Resolution',300);
        exportgraphics(fh,[name '.pdf'],'ContentType','vector');
        close(fh);
    end
end
