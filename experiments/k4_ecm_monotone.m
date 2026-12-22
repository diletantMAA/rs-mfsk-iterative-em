function res = k4_ecm_monotone(nfr, n_inner)
%K4_ECM_MONOTONE Проверка неубывания функционала полных данных Psi^(t)
% во внутреннем цикле ECM при фиксированном апостериорном распределении qpost.

if nargin < 1 || isempty(nfr),     nfr = 200; end
if nargin < 2 || isempty(n_inner), n_inner = 5; end

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'src'));

L = rslib(); G = L.gf_init(32, 37);
n = 31; k = 15; q = 32;
EsN0 = 10^(3.0/10)*log2(q)*(k/n);
amp  = sqrt(EsN0);
prm  = struct('p', 0.05, 'T', 10, 'burst', 4);

rng(4040);
psi_traj = zeros(nfr, n_inner);
violations = 0;

for f = 1:nfr
    msg = randi(q, 1, k) - 1;
    cw  = L.encode(G, n, k, msg);
    [r2, ~] = ch2_gen('impulsive', prm, cw, EsN0, q);
    rf = reshape(r2, n, q);
    r3 = reshape(r2, 1, n, q);

    % Начальное распределение от первого слоя декодера при v = 1
    Pi0 = m2_metric(rf, amp, 1);
    M0  = L.kv_prop(G, Pi0, 3, 4);
    if exist('kv_dec_M_mex','file') == 3
        [~, Ls, sc] = kv_dec_M_mex(G, n, k, Pi0, M0);
    else
        [~, Ls, sc] = L.kv_dec_M(G, n, k, Pi0, M0);
    end
    if ~isempty(Ls)
        w = exp(sc - max(sc));
        qpost = zeros(n, q);
        for s = 1:size(Ls,1)
            for i = 1:n, qpost(i, Ls(s,i)+1) = qpost(i, Ls(s,i)+1) + w(s); end
        end
        qpost = qpost ./ sum(qpost, 2);
    else
        qpost = Pi0;
    end

    % Внутренний цикл ECM при фиксированном qpost: шаг от v = 1 к стационарной оценке
    v = ones(n, 1);
    for it = 1:n_inner
        % Вычисление функционала полных данных Psi(v; qpost)
        e_mat = rf - 2*amp*sqrt(rf).*qpost + amp^2*qpost;
        e_pos = mean(e_mat, 2);
        psi_val = -q * sum(log(v) + e_pos ./ v);
        psi_traj(f, it) = psi_val;

        % Покоординатный M-шаг с релаксацией alpha = 0.6
        v = m2_vhat_em(r3, amp, qpost, 'pos', 0.05, v, 0.6);
    end
    if any(diff(psi_traj(f, :)) < -1e-10)
        violations = violations + 1;
    end
end

mean_psi = mean(psi_traj, 1);
min_step = min(diff(psi_traj, 1, 2), [], 1);

fprintf('\n=== K4: Монотонность внутреннего цикла ECM (%d кадров, %d шагов) ===\n', nfr, n_inner);
fprintf('Средние значения Psi^(t): '); fprintf(' %9.2f', mean_psi); fprintf('\n');
fprintf('Мин. приращение dPsi:     '); fprintf(' %9.4e', min_step); fprintf('\n');
fprintf('Нарушений монотонности (dPsi < -1e-10): %d / %d\n', violations, nfr);

res = struct('frames', nfr, 'n_inner', n_inner, 'mean_psi', mean_psi, ...
             'min_step', min_step, 'violations', violations);
end
