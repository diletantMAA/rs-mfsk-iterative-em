function reproduce_all(mode)
%REPRODUCE_ALL Мастер-скрипт воспроизведения численных результатов и
% расширенных контрольных тестов к программному комплексу итеративного
% приёма M-FSK с кодами Рида - Соломона и EM-оцениванием параметров канала.
%
%   Запуск:
%     reproduce_all('tables')  - мгновенный вывод всех таблиц по готовым
%                                файлам results/*.mat (по умолчанию);
%     reproduce_all('verify')  - компиляция MEX + быстрый контрольный
%                                прогон (K1, K2, K4, K7) + печать таблиц;
%     reproduce_all('full')    - полный пересчёт всех экспериментов K0-K9.

if nargin < 1 || isempty(mode), mode = 'tables'; end

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'));
addpath(fullfile(root, 'experiments'));
res_dir = fullfile(root, 'results');

% Автоматическая сборка C-MEX ускорителя при необходимости
if exist('kv_dec_M_mex', 'file') ~= 3
    mex_src = fullfile(root, 'src', 'kv_dec_M_mex.c');
    if exist(mex_src, 'file') == 2
        try
            fprintf('Компиляция C-MEX модуля kv_dec_M_mex.c ...\n');
            mex('-O', '-outdir', fullfile(root, 'src'), mex_src);
        catch ME
            warning('Не удалось скомпилировать MEX (%s). Используется чистый MATLAB.', ME.message);
        end
    end
end

switch lower(mode)
    case 'tables'
        print_all_tables(res_dir);

    case 'verify'
        fprintf('\n=== БЫСТРАЯ ПРОВЕРКА ЯДРА И КОНТРОЛЬНЫХ ТОЧЕК ===\n');
        k1_neutral(100, [3.5 4.0]);
        k2_norm(100);
        k4_ecm_monotone(50, 5);
        k7_perm_invariance(50);
        print_all_tables(res_dir);

    case 'full'
        fprintf('\n=== ПОЛНЫЙ ПЕРЕСЧЁТ ВСЕХ ЭКСПЕРИМЕНТОВ (K0-K9) ===\n');
        k0_room_probe();
        k1_neutral(1000, [3.5 4.0 4.5]);
        k2_norm(400);
        k3_split([2.0 2.5 3.0 3.5 4.0 4.5], 1500, 'full');
        k4_ecm_monotone(200, 5);
        k6_m2(1000, [-6 -3 0 3 6]);
        k7_perm_invariance(200);
        k8_fhss_nbi(1000);
        k9_watterson_m3(1000);
        print_all_tables(res_dir);

    otherwise
        error('reproduce_all: неизвестный режим "%s" (используйте tables | verify | full)', mode);
end
end

% -------------------------------------------------------------------------
function print_all_tables(res_dir)
fprintf('\n=====================================================================\n');
fprintf('  СВОДКА ПРЕДВЫЧИСЛЕННЫХ РЕЗУЛЬТАТОВ (каталог results/)\n');
fprintf('=====================================================================\n');

% Таблица 2 (K0)
f0 = fullfile(res_dir, 'res_k0_1600.mat');
if exist(f0, 'file')
    s0 = load(f0); r0 = s0.res_k0;
    eb = [3.5 4.0 4.5];
    tags = {'АБГШ (M0)', 'Импульсная L=1', 'Импульсная L=4'};
    fprintf('\n--- Таблица 2 (K0, 1600 кадров на точку, RS(31,15), lambda=3) ---\n');
    fprintf('%-20s %8s %14s %14s %10s\n', 'Сценарий', 'Eb/N0', 'FER(R0)', 'FER(M1-lite)', 'Отношение');
    for is = 1:3
        for ie = 1:3
            fprintf('%-20s %8.1f %8.4f (%3d) %8.4f (%3d) %10.2f\n', ...
                tags{is}, eb(ie), r0.fer_r0(is,ie), r0.err_r0(is,ie), ...
                r0.fer_m1(is,ie), r0.err_m1(is,ie), ...
                r0.fer_r0(is,ie)/max(r0.fer_m1(is,ie), 1/1600));
        end
    end
end

% Таблица 3 (K3 - RS(31,15) и RS(31,19))
f3 = fullfile(res_dir, 'res_k3_full.mat');
if exist(f3, 'file')
    s3 = load(f3); r3 = s3.res;
    fprintf('\n--- Таблица 3 (K3, группирующаяся импульсная помеха L=4, 1500 кадров, RS(31,15)) ---\n');
    fprintf('%6s %12s %12s %12s %12s %12s %8s %8s %8s\n', ...
            'Eb/N0','FER_B','FER_F','FER_E','FER_P','FER_O','eta_ext','eta_inf','eta_or');
    for ie = 1:numel(r3.EbN0)
        b = r3.B.fer(ie); fF = r3.F.fer(ie); eE = r3.E.fer(ie);
        p = r3.P.fer(ie); o  = r3.O.fer(ie);
        fprintf('%6.1f %7.4f(%3d) %7.4f(%3d) %7.4f(%3d) %7.4f(%3d) %7.4f(%3d) %8.2f %8.2f %8.2f\n', ...
            r3.EbN0(ie), b, r3.B.errs(ie), fF, r3.F.errs(ie), ...
            eE, r3.E.errs(ie), p, r3.P.errs(ie), o, r3.O.errs(ie), ...
            b/fF, fF/p, b/o);
    end
end

f19 = fullfile(res_dir, 'res_k3_rs19.mat');
if exist(f19, 'file')
    s19 = load(f19); r19 = s19.res;
    fprintf('\n--- Дополнение к K3: код RS(31,19) (t=6, L=4, 1000 кадров) ---\n');
    for ie = 1:numel(r19.EbN0)
        b = r19.B.fer(ie); fF = r19.F.fer(ie); p = r19.P.fer(ie); o = r19.O.fer(ie);
        fprintf('Eb/N0=%4.1f дБ: B=%.4f | F=%.4f | P=%.4f | O=%.4f | eta_ext=%.2f | eta_inf=%.2f\n', ...
            r19.EbN0(ie), b, fF, p, o, b/fF, fF/p);
    end
end

% Таблица 5 (M3 - замирания)
fm3 = fullfile(res_dir, 'res_k7_m3.mat');
if exist(fm3, 'file')
    sm3 = load(fm3); rm3 = sm3.res_m3;
    fprintf('\n--- Таблица 5 (Класс M3, рэлеевские замирания fd=1.5 Гц, 1000 кадров) ---\n');
    fprintf('%6s %12s %12s %12s %12s %8s %8s %8s\n', ...
            'Eb/N0','FER_B','FER_F','FER_P','FER_O','eta_ext','eta_inf','eta_or');
    for ie = 1:numel(rm3.EbN0)
        b = rm3.ferB(ie); fF = rm3.ferF(ie); p = rm3.ferP(ie); o = rm3.ferO(ie);
        fprintf('%6.1f %7.4f(%3d) %7.4f(%3d) %7.4f(%3d) %7.4f(%3d) %8.2f %8.2f %8.2f\n', ...
            rm3.EbN0(ie), b, rm3.errB(ie), fF, rm3.errF(ie), ...
            p, rm3.errP(ie), o, rm3.errO(ie), b/fF, fF/p, b/o);
    end
end

% Расширенные протоколы K4, K7, K8
fext = fullfile(res_dir, 'res_k4_k7_k8_ext.mat');
if exist(fext, 'file')
    se = load(fext);
    fprintf('\n--- Расширенные тесты (K4, K7, K8) ---\n');
    fprintf('K4 (монотонность ECM): нарушений %d / %d, среднее Psi: %s\n', ...
        se.r_k4.violations, se.r_k4.frames, mat2str(se.r_k4.mean_psi, 5));
    fprintf('K7 (перестановка тонов phi): совпадений слов %d / %d, макс. погрешность ubar %.2e\n', ...
        se.r_k7.cw_match, se.r_k7.frames, se.r_k7.max_u_err);
    fprintf('K8 (ППРЧ при узкополосной помехе, p_hop=0.15, J/N0=20, 1000 кадров):\n');
    for ie = 1:numel(se.r_k8.Eb_fh)
        fprintf('  Eb/N0=%.1f дБ: R0=%.4f | M2(tone)=%.4f | M1-lite(pos)=%.4f\n', ...
            se.r_k8.Eb_fh(ie), se.r_k8.fer_fh(ie,1), se.r_k8.fer_fh(ie,2), se.r_k8.fer_fh(ie,3));
    end
end
fprintf('\n=====================================================================\n');
end
