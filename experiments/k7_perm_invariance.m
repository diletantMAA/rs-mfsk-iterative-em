function res = k7_perm_invariance(nfr)
%K7_PERM_INVARIANCE Проверка инвариантности процедуры M2 к перестановке
% таблицы частотного отображения phi: GF(q) <-> {0..M-1}.

if nargin < 1 || isempty(nfr), nfr = 200; end

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'src'));

L = rslib(); G = L.gf_init(32, 37);
n = 31; k = 15; q = 32;
EsN0 = 10^(4.0/10)*log2(q)*(k/n);
amp  = sqrt(EsN0);

rng(7070);
cw_match   = 0;
ubar_match = 0;
max_u_err  = 0;

for f = 1:nfr
    msg = randi(q, 1, k) - 1;
    cw  = L.encode(G, n, k, msg);
    [r2, ~] = ch2_gen('nbi', struct('JSR', 0, 'df', 0), cw, EsN0, q);
    rf = reshape(r2, n, q);

    % Случайная перестановка частотных каналов (таблицы phi)
    perm = randperm(q);
    inv_perm = zeros(1, q); inv_perm(perm) = 1:q;

    % В переставленной сетке символ a отображается в тон perm(a+1)
    rf_perm = rf(:, perm);

    % Декодирование в исходной сетке
    ubar1 = mean(rf, 1) - EsN0/q;
    v1 = ones(1, q);
    [um1, jh1] = max(ubar1);
    if um1 > 1 + 2.5*sqrt(2/n), v1(jh1) = um1; end
    Pi1 = m2_metric(rf, amp, reshape(v1, 1, 1, q));
    M1  = L.kv_prop(G, Pi1, 4, 4);
    if exist('kv_dec_M_mex','file') == 3
        b1 = kv_dec_M_mex(G, n, k, Pi1, M1);
    else
        b1 = L.kv_dec_M(G, n, k, Pi1, M1);
    end

    % Декодирование при переставленном отображении phi (с обратным отображением в GF(q))
    ubar2_tone = mean(rf_perm, 1) - EsN0/q;
    v2_tone = ones(1, q);
    [um2, jh2] = max(ubar2_tone);
    if um2 > 1 + 2.5*sqrt(2/n), v2_tone(jh2) = um2; end
    % Возврат от частотных индексов к элементам поля GF(q) через inv_perm
    rf_demap = rf_perm(:, inv_perm);
    v2_demap = v2_tone(inv_perm);
    Pi2 = m2_metric(rf_demap, amp, reshape(v2_demap, 1, 1, q));
    M2  = L.kv_prop(G, Pi2, 4, 4);
    if exist('kv_dec_M_mex','file') == 3
        b2 = kv_dec_M_mex(G, n, k, Pi2, M2);
    else
        b2 = L.kv_dec_M(G, n, k, Pi2, M2);
    end

    err_u = max(abs(ubar2_tone(inv_perm) - ubar1));
    max_u_err = max(max_u_err, err_u);
    if err_u < 1e-14, ubar_match = ubar_match + 1; end
    if isequal(b1, b2), cw_match = cw_match + 1; end
end

fprintf('\n=== K7: Инвариантность к перестановке таблицы тонов phi (%d кадров) ===\n', nfr);
fprintf('Совпадение переставленных оценок ubar_a: %d / %d (макс. разность %.2e)\n', ...
        ubar_match, nfr, max_u_err);
fprintf('Побитовое совпадение декодированных слов: %d / %d\n', cw_match, nfr);

res = struct('frames', nfr, 'ubar_match', ubar_match, ...
             'cw_match', cw_match, 'max_u_err', max_u_err);
end
