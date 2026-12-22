function out = m2_decode_frame(ctx, r2, mode)
%M2_DECODE_FRAME Один кадр в одном из режимов разложения Delta_tot.
%   out = m2_decode_frame(ctx, r2, mode)
%
%   Режимы (см. sec_neutral.tex / sec_exp.tex):
%     'B' - базовый: ОДИН слой, номинальная метрика (v = 1, N0 = 1),
%           кратность lam = sched(end). Бюджет поиска как у последнего
%           слоя каскада, но без обмена.
%     'F' - тот же каскад слоёв и тот же обмен, но оценка \hat\psi
%           ЗАМОРОЖЕНА на номинале (v = 1). Это изолирует поисковый
%           выигрыш Delta_ext = theta_B - theta_F.
%     'P' - полный контур: \hat\psi пересчитывается EM на КАЖДОМ слое
%           по апостериорным вероятностям тонов (по списку декодера, а
%           если список пуст - по мягким выходам демодулятора).
%           Delta_inf = theta_F - theta_P.
%     'E' - оценка по энергии без контура: один слой, v = m2_vhat_energy.
%           Контрольная точка соответствия K0 (M1-lite).
%     'O' - оракул: v = истинная дисперсия канала (ctx.vtrue). Верхняя
%           граница "комнаты" theta_B - theta_O, недостижимая на практике.
%
%   ctx: L, G, n, k, q, EsN0, sched, mmax, mu, Ts, vmode ('pos'|'tone'),
%        vfloor, alpha, vinit ('one'|'energy'), vtrue (для режима 'O').
%
%   out: best, layers, cost, vfin, vmean, vmin, vmax, nupd (число
%        выполненных обновлений \hat\psi).

n = ctx.n; q = ctx.q; k = ctx.k;
L = ctx.L; G = ctx.G;
rf  = reshape(r2, n, q);
r3  = reshape(r2, 1, n, q);
amp = sqrt(ctx.EsN0);

% ---- начальная метрика -------------------------------------------------
switch mode
    case {'B','F'}
        v   = 1;
        Lam = m2_metric(rf, amp, v);
    case 'E'
        v   = m2_vhat_energy(r3, amp, ctx.vmode, ctx.vfloor);
        Lam = m2_metric(rf, amp, v);
    case 'P'
        if strcmpi(ctx.vinit,'energy')
            v = m2_vhat_energy(r3, amp, ctx.vmode, ctx.vfloor);
        else
            v = 1;
        end
        Lam = m2_metric(rf, amp, v);
    case 'O'
        v   = ctx.vtrue;
        Lam = m2_metric(rf, amp, v);
    otherwise
        error('m2_decode_frame: неизвестный режим "%s"', mode);
end

% ---- расписание кратностей --------------------------------------------
if any(strcmp(mode, {'B','E'}))
    sched = ctx.sched(end);
else
    sched = ctx.sched;
end

Pi = Lam;
best = []; prev = []; used = 0; cost = 0; nupd = 0;
for t = 1:numel(sched)
    lam = sched(t);
    M   = L.kv_prop(G, Pi, lam, ctx.mmax);
    cost = cost + sum(M(:).*(M(:)+1)/2);
    if exist('kv_dec_M_mex','file') == 3
        [bst, Ls, sc] = kv_dec_M_mex(G, n, k, Pi, M);
    else
        [bst, Ls, sc] = L.kv_dec_M(G, n, k, Pi, M);
    end
    used = t;

    if isempty(Ls)
        % список не построен: для обновления берём мягкие выходы демодулятора
        qpost = Pi;
        nb    = [];
    else
        qpost = list_post(Ls, sc, n, q, ctx.Ts);
        [~, im] = max(sc);
        nb = Ls(im,:);
    end

    if ~isempty(nb)
        if ~isempty(prev) && isequal(nb, prev)
            best = nb;
            break;                      % решение не меняется - сходимость
        end
        best = nb; prev = nb;
    elseif isempty(best)
        best = bst;
    end

    if t == numel(sched), break; end    % последнему слою обновление не нужно

    if strcmp(mode,'P')
        v   = m2_vhat_em(r3, amp, qpost, ctx.vmode, ctx.vfloor, v, ctx.alpha);
        Lam = m2_metric(rf, amp, v);
        nupd = nupd + 1;
    end
    Pi = (1-ctx.mu)*Lam + ctx.mu*qpost;
    Pi = Pi ./ max(sum(Pi,2), 1e-300);
end

out = struct();
out.best   = best;
out.layers = used;
out.cost   = cost;
out.nupd   = nupd;
out.vfin   = v;
out.vmean  = mean(v(:));
out.vmin   = min(v(:));
out.vmax   = max(v(:));
end

% ----------------------------------------------------------------------
function P = list_post(Ls, sc, n, q, Ts)
% апостериорные вероятности символов по списку: веса w_s = exp((s_s-max)/Ts)
w = exp((sc - max(sc))/Ts);
P = zeros(n, q);
for s = 1:size(Ls,1)
    for i = 1:n
        P(i, Ls(s,i)+1) = P(i, Ls(s,i)+1) + w(s);
    end
end
P = P ./ max(sum(P,2), 1e-300);
end
