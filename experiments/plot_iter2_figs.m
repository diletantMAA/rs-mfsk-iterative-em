function plot_iter2_figs()
%PLOT_ITER2_FIGS Построение иллюстраций ко второй статье (без вывода на экран).
%   fig1_k3_burst.png - разложение выигрыша в пачечном канале (K3, 1500 кадров)
%   fig2_k6_nbi.png   - разрешающая способность и FER при тональном нажатии (K6, 1000 кадров)

here = fileparts(mfilename('fullpath'));
cd(here);

% --- Рисунок 1: Протокол K3 (пачечная помеха L=4, 1500 кадров) -----------
S3 = load('res_k3_full.mat');
r3 = S3.res;
Eb = r3.EbN0(:).';

f1 = figure('Visible','off','Position',[80 80 760 540],'Color','w');
hold on; grid on; box on;
h1(1) = semilogy(Eb, r3.B.fer, 'ko-',  'LineWidth',1.4, 'MarkerSize',6, 'MarkerFaceColor','w');
h1(2) = semilogy(Eb, r3.F.fer, 'bs--', 'LineWidth',1.3, 'MarkerSize',6);
h1(3) = semilogy(Eb, r3.E.fer, 'm^-.', 'LineWidth',1.3, 'MarkerSize',6);
h1(4) = semilogy(Eb, r3.P.fer, 'rd-',  'LineWidth',1.5, 'MarkerSize',6, 'MarkerFaceColor','r');
h1(5) = semilogy(Eb, r3.O.fer, 'k:',   'LineWidth',1.6);

set(gca,'YScale','log','YLim',[5e-3 0.35],'XLim',[1.9 4.6],'FontSize',10);
xlabel('E_b/N_0, дБ','FontSize',11);
ylabel('FER','FontSize',11);
title('RS(31,15) над GF(32), группирующаяся импульсная помеха (L = 4, p = 0,05, T = 10 N_0)','FontSize',11);
legend(h1, {'Режим B (однослойный, номинальная метрика)', ...
            'Режим F (3 слоя, фиксированная оценка \psi)', ...
            'Режим E (посимвольная нормировка M1-lite)', ...
            'Режим P (полный 3-слойный EM-контур)', ...
            'Режим O (эталонный приёмник с истинным \psi)'}, ...
       'Location','southwest','FontSize',9.5);

f1_name = fullfile(here, 'fig1_k3_burst.png');
exportgraphics(f1, f1_name, 'Resolution', 300);
close(f1);
fprintf('Рисунок 1 сохранён: %s\n', f1_name);

% --- Рисунок 2: Протокол K6 (узкополосное нажатие, класс M2) -------------
JSR_det = -10:1:2;
rate_raw_0  = [0.397 0.532 0.659 0.846 0.956 0.993 1.000 1.000 1.000 1.000 1.000 1.000 1.000];
rate_em_0   = [0.592 0.760 0.861 0.942 0.989 0.996 1.000 1.000 1.000 1.000 1.000 1.000 1.000];
rate_raw_05 = [0.201 0.267 0.346 0.458 0.582 0.739 0.893 0.963 0.995 1.000 1.000 1.000 1.000];
rate_em_05  = [0.327 0.427 0.543 0.672 0.801 0.909 0.967 0.985 0.997 1.000 1.000 1.000 1.000];

JSR_fer  = [-6 -3 0 3 6];
fer_B    = [0.0910 0.4620 0.9880 1.0000 1.0000];
fer_M1   = [0.1100 0.4620 0.9880 1.0000 1.0000];
fer_M2_a = [0.1330 0.1410 0.1590 0.1510 0.1460];
fer_M2_p = [0.0370 0.0480 0.0500 0.0410 0.0380];
fer_O    = [0.0370 0.0460 0.0490 0.0410 0.0370];

f2 = figure('Visible','off','Position',[60 60 1020 460],'Color','w');
tiledlayout(1, 2, 'TileSpacing','compact', 'Padding','compact');

% Панель (а)
nexttile; hold on; grid on; box on;
ha(1) = plot(JSR_det, rate_raw_0,  'bo--', 'LineWidth',1.2, 'MarkerSize',5);
ha(2) = plot(JSR_det, rate_em_0,   'bo-',  'LineWidth',1.5, 'MarkerSize',5, 'MarkerFaceColor','b');
ha(3) = plot(JSR_det, rate_raw_05, 'rs--', 'LineWidth',1.2, 'MarkerSize',5);
ha(4) = plot(JSR_det, rate_em_05,  'rs-',  'LineWidth',1.5, 'MarkerSize',5, 'MarkerFaceColor','r');
yline(0.5, 'k:', 'LineWidth',1.0);
set(gca,'XLim',[-10.2 2.2],'YLim',[0.15 1.03],'FontSize',10);
xlabel('JSR, дБ','FontSize',11);
ylabel('Частота правильного определения тона','FontSize',11);
title('(а) Определение поражённого тона (1000 кадров)','FontSize',10.5);
legend(ha, {'\delta = 0, без вычитания сигнала', ...
            '\delta = 0, EM (вычитание сигнала)', ...
            '\delta = 0,5, без вычитания сигнала', ...
            '\delta = 0,5, EM (вычитание сигнала)'}, ...
       'Location','southeast','FontSize',8.8);

% Панель (б)
nexttile; hold on; grid on; box on;
hb(1) = semilogy(JSR_fer, fer_B,    'ko-',  'LineWidth',1.4, 'MarkerSize',6, 'MarkerFaceColor','w');
hb(2) = semilogy(JSR_fer, fer_M1,   'm^--', 'LineWidth',1.2, 'MarkerSize',6);
hb(3) = semilogy(JSR_fer, fer_M2_a, 'bs-.', 'LineWidth',1.3, 'MarkerSize',6);
hb(4) = semilogy(JSR_fer, fer_M2_p, 'rd-',  'LineWidth',1.5, 'MarkerSize',6, 'MarkerFaceColor','r');
hb(5) = semilogy(JSR_fer, fer_O,    'k:',   'LineWidth',1.6);
set(gca,'YScale','log','XLim',[-6.5 6.5],'YLim',[2e-2 1.2],'FontSize',10);
xlabel('JSR, дБ','FontSize',11);
ylabel('FER','FontSize',11);
title('(б) Помехоустойчивость при \delta = 0 (E_b/N_0 = 4,0 дБ)','FontSize',10.5);
legend(hb, {'Штатный приёмник R0 (режим B)', ...
            'Посимвольная нормировка M1-lite', ...
            'Класс M2 (поканальная оценка 32 дисперсий)', ...
            'Класс M2 (пороговая оценка ECM)', ...
            'Эталонный приёмник R2 (режим O)'}, ...
       'Location','east','FontSize',8.8);

f2_name = fullfile(here, 'fig2_k6_nbi.png');
exportgraphics(f2, f2_name, 'Resolution', 300);
close(f2);
fprintf('Рисунок 2 сохранён: %s\n', f2_name);
end
