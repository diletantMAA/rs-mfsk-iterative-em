function res = k6_m2(nfr, jsr_fer)
%K6_M2 Контрольная точка K6: разрешимость сценария M2 (узкополосная помеха).
%
%   Часть 1. Детектирование занятого тона по накоплению энергии в столбце:
%       j_hat = argmax_j sum_i |r_ij|^2.
%   Сравнивается с истинным положением помехи для точного попадания в сетку
%   (df = 0) и для половинного сдвига (df = 0.5). Порог разрешимости
%   J|sinc|^2 >~ z*N0*sqrt(2/n), z = 3, отмечается на графике чисел.
%
%   Часть 2. FER при трёх метриках: номинальная (B), M1-lite по позициям
%   ('P', vmode = 'pos') и M2 по тонам ('P', vmode = 'tone'), плюс оракул.
%   Ожидание: для столбцовой помехи M2 сильнее M1.
%
%   Запуск: k6_m2               (2000 кадров на точку, FER при JSR = 0 и 6 дБ)
%           k6_m2(500, [])

if nargin < 1 || isempty(nfr),     nfr = 2000; end
if nargin < 2,                     jsr_fer = [0 6]; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); addpath(fileparts(mfilename('fullpath')));

n = 31; k = 15; q = 32; EbN0 = 4.0;
EsN0 = 10^(EbN0/10)*log2(q)*(k/n);

% ---------------- часть 1: детектирование тона -------------------------
JSRs = -9:1:12;
dfv  = [0 0.5];
rate = zeros(numel(dfv), numel(JSRs));

fprintf('\n=== K6, часть 1: детектирование занятого тона (M2), %d кадров ===\n', nfr);
for id = 1:numel(dfv)
    for ij = 1:numel(JSRs)
        rng(600 + 10*id + ij);
        prm = struct('JSR', JSRs(ij), 'df', dfv(id));
        hit = 0;
        for f = 1:nfr
            tx = randi(q,1,n) - 1;
            [r2, st] = ch2_gen('nbi', prm, tx, EsN0, q);
            Ec = squeeze(sum(r2,2));                 % 1 x q, энергия по тонам
            [~, jh] = max(Ec);
            c  = st.c(1,:);
            ok = find(c >= max(c) - 1e-9);          % допустимые тоны при сдвиге
            if any(jh == ok), hit = hit + 1; end
        end
        rate(id,ij) = hit/nfr;
    end
end

for id = 1:numel(dfv)
    fprintf('\ndf = %.1f:', dfv(id));
    for ij = 1:numel(JSRs), fprintf(' %6.2f', rate(id,ij)); end
    fprintf('   <- доля верных j_hat\n');
end
fprintf('\nJSR, дБ:');
fprintf(' %6d', JSRs);
fprintf('\n');
fprintf('J/N0,дБ:');
fprintf(' %6.1f', 10*log10(EsN0*10.^(JSRs/10)));
fprintf('   (в этом симуляторе амплитуда помехи задана как amp*sqrt(JSR),\n');
fprintf('          поэтому мощность помехи равна EsN0*J, а не J)\n');

% эмпирические точки 50% и 90%
for id = 1:numel(dfv)
    fprintf('df = %.1f: 50%% при JSR = %s дБ, 90%% при JSR = %s дБ\n', ...
            dfv(id), cross_str(JSRs, rate(id,:), 0.5), cross_str(JSRs, rate(id,:), 0.9));
end

% порог по критерию J|sinc|^2 >~ z*sqrt(2/n), z = 3 (N0 = 1)
z = 3; Jth = z*sqrt(2/n);
fprintf('\nКритерий J|sinc|^2 >= z*sqrt(2/n), z = %g: J/N0 = %.3f (%.1f дБ)\n', ...
        z, Jth, 10*log10(Jth));
fprintf('При df = 0.5 |sinc| = %.3f, поэтому порог выше на %.1f дБ\n', ...
        sinc_half(), -20*log10(sinc_half()));

% ---------------- часть 2: FER при JSR = const -------------------------
res = struct('JSRs', JSRs, 'df', dfv, 'rate', rate, 'fer', []);
if isempty(jsr_fer), return; end

fprintf('\n=== K6, часть 2: FER, метрика M1 против M2 ===\n');
for J = jsr_fer
    for vm = {'pos','tone'}
        cfg = struct();
        cfg.ch     = struct('type','nbi','prm',struct('JSR',J,'df',0));
        cfg.EbN0   = EbN0; cfg.frames = 60; cfg.sched = [3 4 5];
        cfg.modes  = {'B','P','O'};
        cfg.vmode  = vm{1}; cfg.vfloor = 0.05;
        cfg.vinit  = 'energy'; cfg.alpha = 0.5; cfg.mu = 0.7;
        cfg.seed   = 707; cfg.quiet = true; cfg.tag = sprintf('K6-%g-%s', J, vm{1});
        cfg.out    = '';
        rr = m2_run(cfg);
        fprintf('JSR=%4.1f дБ, vmode=%-4s: B=%.3f  P=%.3f  O=%.3f\n', ...
                J, vm{1}, rr.B.fer, rr.P.fer, rr.O.fer);
        res.fer(end+1,:) = [J, double(strcmp(vm{1},'tone')), rr.B.fer, rr.P.fer, rr.O.fer];
    end
end
res.fer = array2table(res.fer, 'VariableNames', ...
    {'JSR_dB','vmode_tone','FER_B','FER_P','FER_O'});
disp(res.fer);
save(fullfile(fileparts(mfilename('fullpath')), 'res_k6.mat'), 'res');
end

% ----------------------------------------------------------------------
function y = sinc_half()
y = sin(pi*0.5)/(pi*0.5);
end

function s = cross_str(x, r, lvl)
% точка пересечения уровня lvl (линейная интерполяция по x, дБ)
i = find(r >= lvl, 1);
if isempty(i)
    s = '—';
elseif i == 1
    s = sprintf('<=%.0f', x(1));
else
    x1 = x(i-1); x2 = x(i); r1 = r(i-1); r2 = r(i);
    s = sprintf('%.1f', x1 + (lvl-r1)*(x2-x1)/(r2-r1));
end
end
