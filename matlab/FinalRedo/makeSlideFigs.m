function makeSlideFigs()
%MAKESLIDEFIGS  Extra figures for the presentation, from saved results only.

here = fileparts(mfilename('fullpath'));
out  = fullfile(here,'Results','slide_figs');
if ~exist(out,'dir'); mkdir(out); end
fn = 'Cambria Math'; it = 'latex'; lw = 2;

%% 1. NMC811 diffusivity f(C)
a = 0.1008; b = -8.2105; c = 0.6986; d = 0.0009;          % fit used in giveFforC.m
f = @(C) d + (a - d).*exp(-exp(-b.*(C - c)));
C = linspace(0,1,500);
fh = newFig(12,9);
semilogy(C, f(C), 'Color',[0 0.45 0.74], 'LineWidth',lw); hold on; grid on; box on;
plot([0 1], f([0 1]), 'ro', 'MarkerFaceColor','r');
text(0.03, f(0)*1.6, sprintf('nearly empty: %.4f', f(0)), 'FontName',fn,'FontSize',13);
text(0.62, f(1)*2.2, sprintf('full: %.4f', f(1)), 'FontName',fn,'FontSize',13);
ylim([5e-4 0.3]);
xlabel('concentration $C$ (fraction of full)','Interpreter',it,'FontSize',15);
ylabel('diffusivity $f(C) = D/D_0$','Interpreter',it,'FontSize',15);
set(gca,'FontName',fn,'FontSize',13);
saveIt(fh, fullfile(out,'s_fC'));
fprintf('f(0) = %.4f, f(1) = %.5f, ratio = %.0f\n', f(0), f(1), f(0)/f(1));

%% 2. Galerkin error against frequency (Table 6)
T = readtable(fullfile(here,'Results','exp4','table6_galerkin.csv'));
fh = newFig(12,9);
loglog(T.omega, T.Rel_last_pct, 'o-', 'Color',[0.85 0.33 0.10], 'LineWidth',lw, ...
       'MarkerFaceColor',[0.85 0.33 0.10]); hold on; grid on; box on;
lab = {0.5, '0.0001%'; 5, '0.12%'; 30, '5.7%'; 200, '21%'};   % rounded, as in the text
for j = 1:size(lab,1)
    k = find(T.omega == lab{j,1});
    text(lab{j,1}*1.35, T.Rel_last_pct(k)*0.5, lab{j,2}, 'FontName',fn,'FontSize',13);
end
xlim([0.3 600]); ylim([1e-5 100]);
xlabel('flux frequency $\omega$','Interpreter',it,'FontSize',15);
ylabel('Galerkin error in $C_s$, last period (\%)','Interpreter',it,'FontSize',15);
set(gca,'FontName',fn,'FontSize',13);
saveIt(fh, fullfile(out,'s_galerkin_err'));

%% 3. Cross-test (Table 11): C_s error of each model at each test frequency
L = readlines(fullfile(here,'Results','exp5_pde','table11_crosstest.csv'));
L = L(strlength(L) > 0);
E = zeros(5,4);                               % names contain commas: take the last 8 fields
for i = 1:5
    v = str2double(split(L(i+1), ','));  v = v(end-7:end);
    E(i,:) = v(1:2:end)';                     % C_s columns only
end
wt  = [0.1 1 10 100];
col = [0 0 0; 0.42 0.68 0.84; 0.13 0.44 0.71; 0.03 0.32 0.61; 0.85 0.33 0.10];
nm  = {'Galerkin','SINDy, trained at 0.1','SINDy, trained at 1', ...
       'SINDy, trained at 10','SINDy, trained at 100'};
fh = newFig(13,9.5); hold on;
for i = 1:5
    st = '-'; if i == 1; st = '--'; end
    plot(wt, E(i,:), st, 'Color',col(i,:), 'LineWidth',lw, 'DisplayName',nm{i});
end
for i = 2:5                                   % star: model at its own frequency
    plot(wt(i-1), E(i,i-1), 'p', 'Color',col(i,:), 'MarkerFaceColor',col(i,:), ...
         'MarkerSize',15, 'HandleVisibility','off');
end
plot(NaN,NaN,'kp','MarkerFaceColor','k','MarkerSize',12,'DisplayName','at its own frequency');
set(gca,'XScale','log','YScale','log'); grid on; box on;
xlim([0.07 140]); ylim([5e-7 200]);
text(100*0.22, E(1,4)*1.6, sprintf('Galerkin %.1f%%',E(1,4)),'FontName',fn,'FontSize',12);
text(100*0.30, E(5,4)*0.45, sprintf('%.2f%%',E(5,4)),'FontName',fn,'FontSize',12,'Color',col(5,:));
xlabel('test frequency $\omega$','Interpreter',it,'FontSize',15);
ylabel('error in $C_s$, last period (\%)','Interpreter',it,'FontSize',15);
legend('Location','southeast','FontName',fn,'FontSize',10);
set(gca,'FontName',fn,'FontSize',13);
saveIt(fh, fullfile(out,'s_crosstest'));

fprintf('Slide figures written to %s\n', out);

    function fh = newFig(w, h)
        fh = figure('Units','centimeters','Position',[2 2 w h],'Color','w','Visible','off');
    end
    function saveIt(fh, name)
        exportgraphics(fh,[name '.png'],'Resolution',300); close(fh);
    end
end
