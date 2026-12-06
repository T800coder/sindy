function makeSindyFigs()
%MAKESINDYFIGS  Figures and numbers for the SINDy slides (omega = 1), plus
% a check of the Experiment 2 disturbed-layer numbers.

here = fileparts(mfilename('fullpath'));
out  = fullfile(here,'Results','slide_figs');
if ~exist(out,'dir'); mkdir(out); end
fn = 'Cambria Math'; it = 'latex'; lw = 1.8;
fid = fopen(fullfile(out,'sindy_numbers.txt'),'w');

%% training data, same as exp5_pde.m at omega = 1
A = 3*4.3e-6*2e-6/(2e-14*51554);  w = 1;  P = 2*pi/w;  dt = P/200;  ms = min(1e-2,P/20);
tau15 = (0:3000)'*dt;
R  = pdeRun(@(t) A*sin(w*t), tau15, ms);
ix = (1:1001)';
Th = [R.Cs(ix) R.Cavg(ix) R.delta(ix)];
dC = dC2(R.Cs(ix), dt);
tt = R.tau(ix);

% data table rows
fprintf(fid,'Data table rows (omega = 1):\n tau, Cs, Cavg, delta, dCs/dtau\n');
for k = [1 26 51 76 101 126]
    fprintf(fid,' %.4f, %.6f, %.6f, %.6f, %.6f\n', tt(k), Th(k,:), dC(k));
end

% figure: the four columns
fh = newFig(13,11);
tl = tiledlayout(fh,4,1,'TileSpacing','tight','Padding','compact');
Y = {Th(:,3), Th(:,1), Th(:,2), dC};
L = {'$\delta$','$C_s$','$C_{avg}$','$dC_s/d\tau$'};
for p = 1:4
    ax = nexttile(tl); plot(ax, tt, Y{p}, 'Color',[0 0.45 0.74], 'LineWidth',lw);
    ylabel(ax, L{p}, 'Interpreter',it, 'FontSize',14); grid(ax,'on'); box(ax,'on');
    set(ax,'FontName',fn,'FontSize',11); xlim(ax,[0 tt(end)]);
    if p < 4; set(ax,'XTickLabel',[]); end
end
xlabel(tl,'$\tau$','Interpreter',it,'FontSize',14);
saveIt(fh, fullfile(out,'s_sindy_data'));

%% STLSQ pass by pass at two thresholds
for lam = [10 10^(5/4)]
    fprintf(fid,'\nSTLSQ trace, lambda = %.3g:\n', lam);
    Xi = Th \ dC;  fprintf(fid,' least squares : %9.4f %9.4f %9.4f\n', Xi);
    smallOld = [];
    for p = 1:10
        small = abs(Xi) < lam;
        if ~isempty(smallOld) && isequal(small, smallOld); fprintf(fid,' pass %d: no change, stop\n', p); break; end
        Xi(small) = 0;  big = ~small;
        if any(big); Xi(big) = Th(:,big) \ dC; end
        fprintf(fid,' pass %d        : %9.4f %9.4f %9.4f\n', p, Xi);
        smallOld = small;
    end
end

%% coefficients against lambda (from the saved sweep)
S = load(fullfile(here,'Results','exp5_pde','exp5_pde.mat'));
M = S.D(2).M;  lamAll = S.lam;
XI = zeros(numel(lamAll),3);
for j = 1:numel(M)
    for l = M(j).lams; XI(lamAll == l,:) = M(j).xi(:)'; end
end
[lamAll, o] = sort(lamAll);  XI = XI(o,:);
fprintf(fid,'\nModels at omega = 1:\n');
for j = 1:numel(M)
    fprintf(fid,' lambda %.3g to %.3g : %9.3f %9.3f %9.3f  Esim stack %.3g%%\n', ...
        M(j).lamMin, M(j).lamMax, M(j).xi, M(j).EsimStack);
end
fh = newFig(13,9); hold on;
cols = [0 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19];
nm = {'$\xi_1$ ($C_s$)','$\xi_2$ ($C_{avg}$)','$\xi_3$ ($\delta$)'};
for c = 1:3
    stairs(lamAll, XI(:,c), 'Color',cols(c,:), 'LineWidth',2.2, 'DisplayName',nm{c});
end
xline(S.D(2).lamSel,'k--','LineWidth',1.2,'HandleVisibility','off');
text(S.D(2).lamSel*0.5, 30, sprintf('chosen $\\lambda = %g$', S.D(2).lamSel), ...
     'Interpreter',it,'FontSize',12,'HorizontalAlignment','right');
set(gca,'XScale','log','FontName',fn,'FontSize',12); grid on; box on;
xlim([min(lamAll) max(lamAll)]); ylim([-45 45]);
xlabel('threshold $\lambda$','Interpreter',it,'FontSize',14);
ylabel('coefficient','Interpreter',it,'FontSize',14);
legend('Location','southwest','Interpreter',it,'FontSize',12);
saveIt(fh, fullfile(out,'s_sindy_coef_lambda'));

%% inputs used for training, validation and test (omega = 1)
aMS = [0.54 0.91 0.82];  pMS = [1.24 3.70 5.63];
raw = @(t) aMS(1)*sin(w/2*t+pMS(1)) + aMS(2)*sin(w*t+pMS(2)) + aMS(3)*sin(2*w*t+pMS(3));
tf  = linspace(0,10*P,200001)';  s = A/max(abs(raw(tf)));
t10 = linspace(0,10*P,2001)';
fh = newFig(13,12);
tl = tiledlayout(fh,3,1,'TileSpacing','compact','Padding','compact');
ax = nexttile(tl); plot(ax, tt/P, A*sin(w*tt)/A, 'Color',[0 0.45 0.74], 'LineWidth',lw);
title(ax,'training: sine, 5 periods','FontName',fn,'FontSize',12); xlim(ax,[0 10]);
ax = nexttile(tl); hold(ax,'on');
plot(ax, t10/P, cos(w*t10), 'LineWidth',1.6, 'DisplayName','cos');
plot(ax, t10/P, sin(w*(t10+5*P)), 'LineWidth',1.6, 'DisplayName','sine, periods 6--15');
plot(ax, t10/P, sin(w*t10+pi/4), 'LineWidth',1.6, 'DisplayName','sine $+\pi/4$');
plot(ax, t10/P, cos(w*t10+pi/4), 'LineWidth',1.6, 'DisplayName','cos $+\pi/4$');
title(ax,'validation: 4 runs of 10 periods (first 2 shown)','FontName',fn,'FontSize',12);
legend(ax,'Location','southoutside','NumColumns',4,'Interpreter',it,'FontSize',10,'Box','off');
xlim(ax,[0 2]);
ax = nexttile(tl); plot(ax, t10/P, s*raw(t10)/A, 'Color',[0.85 0.33 0.10], 'LineWidth',lw);
title(ax,'test: random multisine, used once','FontName',fn,'FontSize',12); xlim(ax,[0 10]);
for ax = findall(fh,'Type','axes')'; set(ax,'FontName',fn,'FontSize',11); grid(ax,'on'); box(ax,'on'); ylim(ax,[-1.2 1.2]); end
xlabel(tl,'time in periods, $\tau/P$','Interpreter',it,'FontSize',13);
ylabel(tl,'$\delta/A$','Interpreter',it,'FontSize',13);
saveIt(fh, fullfile(out,'s_sindy_inputs'));

%% Experiment 2: where the profile differs from its centre value by > 0.01
fprintf(fid,'\nExperiment 2 disturbed layer (first r with |C - C(0)| > 0.01):\n');
for W = [2 80]
    Lr = load(fullfile(here,'..','Results','frequencySweep',sprintf('sin_Omega_%g.mat',W)), ...
              'taupoints','rpoints','C_PDEPE');
    for ts = [2 6 10]
        [~,i] = min(abs(Lr.taupoints - ts));
        d = abs(Lr.C_PDEPE(i,:) - Lr.C_PDEPE(i,1)) > 0.01;
        fprintf(fid,' omega %g, tau %g: r = %.3f\n', W, Lr.taupoints(i), Lr.rpoints(find(d,1)));
    end
    d = any(abs(Lr.C_PDEPE - Lr.C_PDEPE(:,1)) > 0.01, 1);
    fprintf(fid,' omega %g, any tau: r = %.3f\n', W, Lr.rpoints(find(d,1)));
end
fclose(fid);
fprintf('SINDy slide figures written to %s\n', out);

    function fh = newFig(wcm, hcm)
        fh = figure('Units','centimeters','Position',[2 2 wcm hcm],'Color','w','Visible','off');
    end
    function saveIt(fh, name)
        exportgraphics(fh,[name '.png'],'Resolution',300); close(fh);
    end
end
