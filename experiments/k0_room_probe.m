%% k0_room_probe.m -- КОНТРОЛЬНАЯ ТОЧКА K0 второй статьи
% Вопрос: сколько теряется и��-за НОМИНАЛЬНОЙ метрики демодулятора
% (pi_from_r2: N0 = 1, без информации о состоянии позиции)?
% Именно эта разность и есть "комната" для информационного выигрыша
% внешнего контура (cor:ml): FER(R0) - FER(R2_oracle).
%
% Сравниваются две метрики на ОДНИХ И ТЕХ ЖЕ реализациях канала:
%   A_nominal : lw = log I0(2*sqrt(EsN0)*|r|)          -- как в pi_from_r2.m
%               (масштабированный бессель: log(besseli(0,x,1)) + x)
%   D_adapt   : то же, но аргумент делится на ОЦЕНКУ дисперсии символа
%               v2_i = max((sum_a |r_ia|^2 - EsN0)/q, 0.05),
%               т.е. энергия символа за вычетом собственного сигнала.
%               Это оценка БЕЗ кодового ограничения (нижняя ступень EM/M1).
%
% Декодер -- КВ с lam=3, mmax=4. Канал -- rs_channels.
%
% Запуск:  k0_room_probe

function k0_room_probe()

root = 'C:\Users\МАА\Documents\PROTEC\Наука\Deep Unfolding for RS code';
addpath(root);

L = rslib();
G = L.gf_init(32, 37);
n = 31; k = 15; q = 32; M0 = 32;
Minv = rs_inv_eval_matrix(L, G, n, k);

EbN0_list = [3.5 4.0 4.5];
Nf        = 400;
modes     = {'A_nominal','D_adapt'};

scen = { 'awgn',      struct();
         'impulsive', struct('p',0.05,'T',10,'burst',1);
         'impulsive', struct('p',0.05,'T',10,'burst',4) };

fprintf('\n=== K0: комната для информационного выигрыша, RS(%d,%d)/GF(%d), %d кадров ===\n', ...
        n, k, q, Nf);

for is = 1:size(scen,1)
    type = scen{is,1}; prm = scen{is,2};
    if isfield(prm,'burst')
        tag = sprintf('%s L=%d p=%.2f T=%g', type, prm.burst, prm.p, prm.T);
    else
        tag = type;
    end

    for ie = 1:numel(EbN0_list)
        EbN0 = EbN0_list(ie);
        EsN0 = 10^(EbN0/10)*log2(M0)*(k/n);
        rng(9091 + round(EbN0*100) + is);

        eF = zeros(1,numel(modes));
        for f = 1:Nf
            msg = randi(q,1,k) - 1;
            cw  = L.encode(G, n, k, msg);
            r2  = rs_channels(type, prm, cw, EsN0, q);
            for im = 1:numel(modes)
                Pi = pi_metric(r2, EsN0, modes{im});
                Pif = reshape(Pi, n, q);
                Mx  = L.kv_prop(G, Pif, 3, 4);
                if exist('kv_dec_M_mex','file') == 3
                    best = kv_dec_M_mex(G, n, k, Pif, Mx);
                else
                    best = L.kv_dec_M(G, n, k, Pif, Mx);
                end
                ok = false;
                if ~isempty(best)
                    mh = rs_gf_matvec(G, Minv, best(1:k)');
                    ok = isequal(mh, msg);
                end
                if ~ok, eF(im) = eF(im) + 1; end
            end
        end

        fprintf('%-28s Eb/N0=%4.1f  FER: %s', tag, EbN0, '');
        for im = 1:numel(modes)
            fprintf('  %s=%.4f', modes{im}, eF(im)/Nf);
        end
        if eF(2) < eF(1)
            fprintf('   [выигрыш D: x%.2f]\n', eF(1)/max(eF(2),1));
        else
            fprintf('   [D не лучше]\n');
        end
    end
end

fprintf('\n=== K0 завершено ===\n');

end

% ----------------------------------------------------------------------
function Pi = pi_metric(r2, EsN0, mode)
% Мягкие вероятности символов. log I0(x) вычисляется через масштабированный
% бессель: log(besseli(0,x,1)) + x.
q  = size(r2,3);
x  = 2*sqrt(EsN0)*sqrt(r2);
switch mode
    case 'A_nominal'
        lw = log(besseli(0, x, 1)) + x;
    case 'D_adapt'
        % оценка дисперсии на символ: (полная энергия - сигнал)/q
        e_i  = sum(r2, 3) - EsN0;                      % n x 1 (для кадра 1 x n x q)
        v2   = max(e_i/q, 0.05);
        xx   = 2*sqrt(EsN0)*sqrt(r2)./v2;
        lw   = log(besseli(0, xx, 1)) + xx;
    otherwise
        error('pi_metric: неизвестный режим %s', mode);
end
% нормировка по тонам
if ndims(lw) == 3
    lw = lw - max(lw, [], 3);
    Pi = exp(lw);
    Pi = Pi ./ sum(Pi, 3);
else
    lw = lw - max(lw, [], 2);
    Pi = exp(lw);
    Pi = Pi ./ sum(Pi, 2);
end
end
