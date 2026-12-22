function res = k2_norm(frames)
%K2_NORM Контрольная точка K2: артефакт нормировки мягкой информации.
%
%   Проверяется, что:
%   (1) решение по максимуму Pi инвариантно к умножению строк Pi на
%       произвольные c_i (это следует из позиционной нормировки);
%   (2) НАЗНАЧЕНИЕ КРАТНОСТЕЙ не инвариантно: M = floor(lam*Pi) при
%       ненормированных строках меняется, причём часть позиций теряет все
%       условия интерполяции. Это и есть источник ложного "выигрыша",
%       который не имеет отношения к информации;
%   (3) после приведения строк к единичной сумме матрица кратностей
%       совпадает ПОБИТОВО, а значит и FER не меняется.
%
%   Запуск: k2_norm        (40 кадров)
%           k2_norm(80)

if nargin < 1, frames = 40; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); addpath(fileparts(mfilename('fullpath')));

L = rslib(); G = L.gf_init(32,37);
n = 31; k = 15; q = 32;
EsN0 = 10^(3.0/10)*log2(q)*(k/n);
amp  = sqrt(EsN0);
Minv = rs_inv_eval_matrix(L, G, n, k);
prm  = struct('p',0.05,'T',10,'burst',4);
lam  = 4; mmax = 4;

fprintf('\n=== K2: нормировка строк мягкой информации, %d кадров ===\n', frames);
fprintf('канал: impulsive L=4 p=0.05 T=10, Eb/N0 = 3.0 дБ, lam = %d\n', lam);

rng(303);
nDec = 0; nEq = 0; nEqRho = 0;
sLam = 0; sLamS = 0; sSkip = 0; sSkipS = 0;
eN = 0; eS = 0; eR = 0;
for f = 1:frames
    msg = randi(q,1,k)-1;
    cw  = L.encode(G, n, k, msg);
    [r2, st] = ch2_gen('impulsive', prm, cw, EsN0, q);
    Pi  = reshape(m2_metric(r2, amp, 1), n, q);      % n x q, строки нормированы
    c   = exp(0.5*randn(n,1));                       % произвольный масштаб строк
    Pis = Pi .* c;                                   % "как есть", без нормировки
    Pir = Pis ./ sum(Pis, 2);                        % после нормировки

    % (1) решение
    [~, b1] = max(Pi,  [], 2);
    [~, b2] = max(Pis, [], 2);
    if isequal(b1,b2), nDec = nDec + 1; end

    % (2) кратности
    M1 = L.kv_prop(G, Pi,  lam, mmax);
    M2 = L.kv_prop(G, Pis, lam, mmax);
    M3 = L.kv_prop(G, Pir, lam, mmax);
    sLam  = sLam  + mean(sum(M1,2));                 % кратность на позицию
    sLamS = sLamS + mean(sum(M2,2));
    sSkip  = sSkip  + mean(sum(M1,2) == 0);
    sSkipS = sSkipS + mean(sum(M2,2) == 0);

    % (3) эквивалентность после нормировки и через отношение правдоподобия
    if isequal(M1, M3), nEq = nEq + 1; end
    A0  = ones(n,q)/q;
    rho = Pi ./ A0;  rho = rho ./ sum(rho,2);        % внешнее сообщение - отношение
    M4  = L.kv_prop(G, rho, lam, mmax);
    if isequal(M1, M4), nEqRho = nEqRho + 1; end

    % FER при трёх вариантах бюджета
    eN = eN + frame_err(L, G, Minv, n, k, Pi,  M1, msg);
    eS = eS + frame_err(L, G, Minv, n, k, Pis, M2, msg);
    eR = eR + frame_err(L, G, Minv, n, k, Pir, M3, msg);
end

fprintf('\n(1) совпадение решения argmax:            %d / %d\n', nDec, frames);
fprintf('(2) средняя кратность lam_eff: норм. %.3f | без норм. %.3f\n', sLam/frames, sLamS/frames);
fprintf('    доля позиций без условий:  норм. %.3f | без норм. %.3f\n', sSkip/frames, sSkipS/frames);
fprintf('(3) побитовое совпадение M после нормировки:      %d / %d\n', nEq, frames);
fprintf('    побитовое совпадение M через отношение rho:   %d / %d\n', nEqRho, frames);
fprintf('\nFER: нормировано %.4f | без нормировки %.4f | после нормировки %.4f\n', ...
        eN/frames, eS/frames, eR/frames);

fprintf('\nВывод K2: решение и назначение кратностей должны считаться по\n');
fprintf('нормированным строкам; передавать в контур нужно отношение rho = Pi/A,\n');
fprintf('а не разность логарифмов с позиционной константой -log Z_i.\n');

res = struct('frames',frames, 'dec_same',nDec, 'M_same',nEq, 'M_same_rho',nEqRho, ...
             'lam_norm',sLam/frames, 'lam_scaled',sLamS/frames, ...
             'skip_norm',sSkip/frames, 'skip_scaled',sSkipS/frames, ...
             'fer_norm',eN/frames, 'fer_scaled',eS/frames, 'fer_renorm',eR/frames);
save(fullfile(fileparts(mfilename('fullpath')), 'res_k2.mat'), 'res');
end

% ----------------------------------------------------------------------
function e = frame_err(L, G, Minv, n, k, Pi, M, msg)
if exist('kv_dec_M_mex','file') == 3
    best = kv_dec_M_mex(G, n, k, Pi, M);
else
    best = L.kv_dec_M(G, n, k, Pi, M);
end
e = 1;
if ~isempty(best)
    mh = rs_gf_matvec(G, Minv, best(1:k)');
    if isequal(mh, msg), e = 0; end
end
end
