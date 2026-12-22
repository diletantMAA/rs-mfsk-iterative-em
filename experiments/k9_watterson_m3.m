function res_m3 = k9_watterson_m3(nfr_m3)
%K9_WATTERSON_M3 Моделирование класса M3: коррелированные рэлеевские
% замирания на интервале кадра без внешней пилот-оценки (Таблица 5 статьи).

if nargin < 1 || isempty(nfr_m3), nfr_m3 = 1000; end

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'src'));

L = rslib(); G = L.gf_init(32, 37);
n = 31; k = 15; q = 32;
Minv = rs_inv_eval_matrix(L, G, n, k);
EbN0_m3 = [8 10 12 14];
prm_w = struct('fd', 1.5, 'tau', 0, 'Ts', 1/93.75);

fprintf('\n=== K9 (Таблица 5): Замирания без внешней оценки (класс M3, fd=1.5 Гц, %d кадров) ===\n', nfr_m3);
res_m3 = struct('EbN0', EbN0_m3, 'frames', nfr_m3);
for ie = 1:numel(EbN0_m3)
    EbN0 = EbN0_m3(ie);
    EsN0 = 10^(EbN0/10)*log2(q)*(k/n);
    rng(900 + ie);
    eB = 0; eF = 0; eP = 0; eO = 0;
    for f = 1:nfr_m3
        msg = randi(q,1,k) - 1;
        cw  = L.encode(G, n, k, msg);
        [r2, st] = ch2_gen('watterson', prm_w, cw, EsN0, q);
        rf = reshape(r2, n, q);
        g_true = abs(st.g(:)).^2;

        % Режим B
        x0 = 2*sqrt(EsN0)*sqrt(rf);
        lw0 = x0 + log(besseli(0, x0, 1));
        lw0 = lw0 - max(lw0, [], 2);
        Pi0 = exp(lw0); Pi0 = Pi0 ./ sum(Pi0, 2);
        bB = dec_kv(L, G, n, k, Pi0, 5);
        if isempty(bB) || ~isequal(rs_gf_matvec(G, Minv, bB(1:k)'), msg), eB = eB + 1; end

        % Режим F
        Pi = Pi0; bestF = []; prevF = [];
        for t = 1:3
            [~, Ls, sc] = dec_kv_list(L, G, n, k, Pi, t+2);
            if ~isempty(Ls)
                qpost = post_from_list(Ls, sc, n, q);
                [~, im] = max(sc); nb = Ls(im,:);
                if ~isempty(prevF) && isequal(nb, prevF), bestF = nb; break; end
                bestF = nb; prevF = nb;
            else
                qpost = Pi;
            end
            Pi = 0.3*Pi0 + 0.7*qpost; Pi = Pi ./ sum(Pi, 2);
        end
        if isempty(bestF) || ~isequal(rs_gf_matvec(G, Minv, bestF(1:k)'), msg), eF = eF + 1; end

        % Режим P
        ghat = max((sum(rf, 2) - q) / EsN0, 0.02);
        ghat = movmean(ghat, 3);
        xg = 2*sqrt(EsN0 * ghat).*sqrt(rf);
        lwg = xg + log(besseli(0, xg, 1)); lwg = lwg - max(lwg, [], 2);
        Lam = exp(lwg); Lam = Lam ./ sum(Lam, 2);
        Pi = Lam; bestP = []; prevP = [];
        for t = 1:3
            [~, Ls, sc] = dec_kv_list(L, G, n, k, Pi, t+2);
            if ~isempty(Ls)
                qpost = post_from_list(Ls, sc, n, q);
                [~, im] = max(sc); nb = Ls(im,:);
                if ~isempty(prevP) && isequal(nb, prevP), bestP = nb; break; end
                bestP = nb; prevP = nb;
            else
                qpost = Pi;
            end
            if t < 3
                gnew = max((sum(qpost .* rf, 2) - 1) / EsN0, 0.02);
                ghat = 0.5*ghat + 0.5*movmean(gnew, 3);
                xg = 2*sqrt(EsN0 * ghat).*sqrt(rf);
                lwg = xg + log(besseli(0, xg, 1)); lwg = lwg - max(lwg, [], 2);
                Lam = exp(lwg); Lam = Lam ./ sum(Lam, 2);
            end
            Pi = 0.3*Lam + 0.7*qpost; Pi = Pi ./ sum(Pi, 2);
        end
        if isempty(bestP) || ~isequal(rs_gf_matvec(G, Minv, bestP(1:k)'), msg), eP = eP + 1; end

        % Режим O
        xo = 2*sqrt(EsN0 * max(g_true, 1e-4)).*sqrt(rf);
        lwo = xo + log(besseli(0, xo, 1)); lwo = lwo - max(lwo, [], 2);
        PiO = exp(lwo); PiO = PiO ./ sum(PiO, 2);
        bO = dec_kv(L, G, n, k, PiO, 5);
        if isempty(bO) || ~isequal(rs_gf_matvec(G, Minv, bO(1:k)'), msg), eO = eO + 1; end
    end
    res_m3.ferB(ie) = eB/nfr_m3; res_m3.ferF(ie) = eF/nfr_m3;
    res_m3.ferP(ie) = eP/nfr_m3; res_m3.ferO(ie) = eO/nfr_m3;
    res_m3.errB(ie) = eB; res_m3.errF(ie) = eF;
    res_m3.errP(ie) = eP; res_m3.errO(ie) = eO;
    fprintf('Eb/N0=%4.1f дБ: B=%.4f(%3d) | F=%.4f(%3d) | P=%.4f(%3d) | O=%.4f(%3d) | eta_ext=%.2f | eta_inf=%.2f | eta_or=%.2f\n', ...
        EbN0, res_m3.ferB(ie), eB, res_m3.ferF(ie), eF, res_m3.ferP(ie), eP, res_m3.ferO(ie), eO, ...
        eB/max(eF,1), eF/max(eP,1), eB/max(eO,1));
end
end

function b = dec_kv(L, G, n, k, Pi, lam)
M = L.kv_prop(G, Pi, lam, 4);
if exist('kv_dec_M_mex','file') == 3
    b = kv_dec_M_mex(G, n, k, Pi, M);
else
    b = L.kv_dec_M(G, n, k, Pi, M);
end
end

function [b, Ls, sc] = dec_kv_list(L, G, n, k, Pi, lam)
M = L.kv_prop(G, Pi, lam, 4);
if exist('kv_dec_M_mex','file') == 3
    [b, Ls, sc] = kv_dec_M_mex(G, n, k, Pi, M);
else
    [b, Ls, sc] = L.kv_dec_M(G, n, k, Pi, M);
end
end

function qpost = post_from_list(Ls, sc, n, q)
w = exp(sc - max(sc));
qpost = zeros(n, q);
for s = 1:size(Ls,1)
    for ii = 1:n, qpost(ii, Ls(s,ii)+1) = qpost(ii, Ls(s,ii)+1) + w(s); end
end
qpost = qpost ./ sum(qpost, 2);
end
