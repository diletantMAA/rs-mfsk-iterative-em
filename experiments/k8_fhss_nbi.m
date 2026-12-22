function res = k8_fhss_nbi(nfr)
%K8_FHSS_NBI Моделирование узкополосной помехи при посимвольной ППРЧ по
% сетке радиоканалов (переход сценария из класса M2 в класс M1) и
% испытания высокоскоростного кода RS(31,25) (t = 3).

if nargin < 1 || isempty(nfr), nfr = 1000; end

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'src'));

L = rslib(); G = L.gf_init(32, 37);
n = 31; k = 15; q = 32;
EbN0 = 4.0;
EsN0 = 10^(EbN0/10)*log2(q)*(k/n);
amp  = sqrt(EsN0);
Minv = rs_inv_eval_matrix(L, G, n, k);

% Часть 1. ППРЧ: стационарная помеха в части частотных каналов сетки ППРЧ
% (вероятность попадания скачка на поражённую частоту p_hop = 0.15,
%  при попадании поражается случайный тон j_i с превышением J_hop = 20*N0)
p_hop = 0.15;
J_hop = 20;
Eb_list = [3.5 4.0 4.5];
fer_fh = zeros(numel(Eb_list), 3); % [R0, M2_tone, M1_pos]

fprintf('\n=== K8, часть 1: Узкополосная помеха при ППРЧ (p_hop=%.2f, J/N0=%g, %d кадров) ===\n', ...
        p_hop, J_hop, nfr);
for ie = 1:numel(Eb_list)
    Es = 10^(Eb_list(ie)/10)*log2(q)*(k/n);
    am = sqrt(Es);
    rng(8080 + ie);
    eR0 = 0; eM2 = 0; eM1 = 0;
    for f = 1:nfr
        msg = randi(q, 1, k) - 1;
        cw  = L.encode(G, n, k, msg);
        hit = rand(n, 1) < p_hop;
        v2  = 1 + J_hop * hit;
        sm  = zeros(n, q);
        for i = 1:n, sm(i, cw(i)+1) = 1; end
        nz  = sqrt(v2/2) .* (randn(n, q) + 1i*randn(n, q));
        rf  = abs(am*sm + nz).^2;

        % 1) R0 (номинальная метрика)
        Pi0 = m2_metric(rf, am, 1);
        b0  = dec_helper(L, G, n, k, Pi0, 4);
        if isempty(b0) || ~isequal(rs_gf_matvec(G, Minv, b0(1:k)'), msg), eR0 = eR0 + 1; end

        % 2) M2 (столбцовая оценка по тонам - неэффективна при ППРЧ)
        vt  = m2_vhat_energy(reshape(rf,1,n,q), am, 'tone', 0.05);
        Pi2 = m2_metric(rf, am, vt);
        b2  = dec_helper(L, G, n, k, Pi2, 4);
        if isempty(b2) || ~isequal(rs_gf_matvec(G, Minv, b2(1:k)'), msg), eM2 = eM2 + 1; end

        % 3) M1-lite (посимвольная нормировка на энергию скачка ППРЧ)
        vp  = m2_vhat_energy(reshape(rf,1,n,q), am, 'pos', 0.05);
        Pi1 = m2_metric(rf, am, vp);
        b1  = dec_helper(L, G, n, k, Pi1, 4);
        if isempty(b1) || ~isequal(rs_gf_matvec(G, Minv, b1(1:k)'), msg), eM1 = eM1 + 1; end
    end
    fer_fh(ie, :) = [eR0 eM2 eM1] / nfr;
    fprintf('Eb/N0=%.1f дБ: R0=%.4f | M2(по тонам)=%.4f | M1-lite(по позициям)=%.4f [выигрыш x%.2f]\n', ...
            Eb_list(ie), fer_fh(ie,1), fer_fh(ie,2), fer_fh(ie,3), fer_fh(ie,1)/max(fer_fh(ie,3),1/nfr));
end

% Часть 2. Высокоскоростной код RS(31,25) (t = 3, R = 0.806) при пачке L = 2
fprintf('\n=== K8, часть 2: Высокоскоростной код RS(31,25) (t=3, L=2, %d кадров) ===\n', nfr);
cfg25 = struct();
cfg25.ch     = struct('type','impulsive','prm',struct('p',0.04,'T',10,'burst',2));
cfg25.n      = 31; cfg25.k = 25; cfg25.q = 32;
cfg25.EbN0   = [4.5 5.0 5.5];
cfg25.frames = nfr;
cfg25.sched  = [3 4 5];
cfg25.modes  = {'B','F','P','O'};
cfg25.vmode  = 'pos'; cfg25.vfloor = 0.05;
cfg25.vinit  = 'energy'; cfg25.alpha = 0.5; cfg25.mu = 0.7;
cfg25.seed   = 606; cfg25.quiet = true; cfg25.out = '';
r25 = m2_run(cfg25);

res = struct('Eb_fh', Eb_list, 'fer_fh', fer_fh, 'rs25', r25);
end

function best = dec_helper(L, G, n, k, Pi, lam)
M = L.kv_prop(G, Pi, lam, 4);
if exist('kv_dec_M_mex','file') == 3
    best = kv_dec_M_mex(G, n, k, Pi, M);
else
    best = L.kv_dec_M(G, n, k, Pi, M);
end
end
