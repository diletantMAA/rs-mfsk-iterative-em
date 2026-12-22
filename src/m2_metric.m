function [Pi, LLR] = m2_metric(r2, amp, v)
%M2_METRIC Мягкие вероятности тонов при известной дисперсии помехи.
%   [Pi, LLR] = m2_metric(r2, amp, v)
%
%   r2  - |r_{i,j}|^2: N x n x q либо n x q
%   amp - амплитуда сигнала, sqrt(EsN0)
%   v   - дисперсия помехи: скаляр | вектор длины n (по позициям, M1)
%         | n x q (профиль по тонам, M2) | N x n | N x n x q
%
%   Некогерентная ортогональная M-FSK: при гипотезе "передан тон j0" сигнал
%   складывается с шумом ИМЕННО В ТОНЕ j0, поэтому
%       p(r_i1..r_iq | j0) = C * exp(-sum_j |r_ij|^2/v_ij)
%                            * exp(-amp^2/v_ij0) * I0(2*amp*|r_ij0|/v_ij0),
%   и общий множитель exp(-sum_j |r_ij|^2/v_ij) от гипотезы не зависит.
%   Отсюда логарифм отношения правдоподобия тона j
%       L_ij = log I0(2*amp*|r_ij|/v_ij) - amp^2/v_ij.
%
%   При v = 1 второе слагаемое одинаково по j и в softmax выпадает - это и
%   есть формула pi_from_r2.m. При v, зависящей от ТОНА (сценарий M2,
%   узкополосная помеха), оно вычитает из тона с большой дисперсией ровно
%   ту мощность, которая в этом тоне была бы бесполезна.
%
%   ВНИМАНИЕ: |r_ij|^2 в метрику НЕ входит (кроме как через |r_ij|):
%   распространённая запись -|r_ij|^2/v_ij + log I0(...) относится к
%   плотности одиночного отсчёта, а не к отношению правдоподобия гипотез
%   о номере тона, и приводит к выбору самого ТИХОГО тона.
%
%   LLR возвращается позиционно нормированным (максимум по тонам = 0),
%   так что Pi = exp(LLR) и sum_j Pi_ij = 1. Внешнее сообщение
%   демодулятора L_ext = log Pi - log A отличается от LLR только
%   позиционной константой -log Z_i (см. теорему нейтральности).

d3 = (ndims(r2) == 3);
if d3
    [N, n, q] = size(r2);
else
    [n, q] = size(r2);
    N = 1;
    r2 = reshape(r2, 1, n, q);
end

v   = m2_bcast_v(v, N, n, q);
x   = 2*amp*sqrt(r2)./v;
LLR = logI0s(x) - amp^2./v;

% позиционная нормировка: мягкий максимум по тонам
LLR = LLR - max(LLR, [], 3);
Pi  = exp(LLR);
Pi  = Pi ./ sum(Pi, 3);

if ~d3
    Pi  = reshape(Pi,  n, q);
    LLR = reshape(LLR, n, q);
end
end

% ----------------------------------------------------------------------
function v = m2_bcast_v(v, N, n, q)
% приведение v к полному массиву N x n x q
if isscalar(v)
    v = v*ones(N,n,q);
    return
end
sz = size(v);
if isequal(sz, [N n q])
    % как есть
elseif isequal(sz, [n 1]) || (numel(v) == n && isvector(v))
    v = reshape(v, 1, n, 1);                       % по позициям (M1)
elseif isequal(sz, [1 1 q]) || (numel(v) == q && isvector(v))
    v = reshape(v, 1, 1, q);                       % по тонам (M2)
elseif isequal(sz, [n q])
    v = reshape(v, 1, n, q);
elseif isequal(sz, [N n])
    v = reshape(v, N, n, 1);
else
    error('m2_metric: неподдерживаемый размер v = %s (n=%d, q=%d)', ...
          mat2str(sz), n, q);
end
v = v + zeros(N,n,q);
v = max(v, 1e-6);
end

% ----------------------------------------------------------------------
function y = logI0s(x)
% log I0(x) через масштабированный бессель: устойчиво при больших x
y = x + log(besseli(0, x, 1));
end
