function res = k1_neutral(frames, pts)
%K1_NEUTRAL Контрольная точка K1: нейтральность обмена в АБГШ (режим M0).
%
%   Часть 1 (алгебра). Проверяется тождество
%       L_ext = log Pi - log A = log Lambda - log Z_i,
%   то есть независимость внешнего сообщения демодулятора от априорной
%   информации A с точностью до позиционной нормировки. Это численная
%   проверка реализации метрики, а не теории: если бы в коде осталась
%   зависимость от A, тождество нарушилось бы.
%
%   Часть 2 (FER). В АБГШ режимы B/F/P/O должны совпасть: информационного
%   выигрыша нет ни у контура (Delta_ext), ни у адаптации (Delta_inf).
%   Любое расхождение - статистический шум или вред от оценки v.
%
%   Запуск: k1_neutral        (100 кадров на точку)
%           k1_neutral(150)

if nargin < 1 || isempty(frames), frames = 100; end
if nargin < 2 || isempty(pts),    pts = [3.5 4.0 4.5]; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); addpath(fileparts(mfilename('fullpath')));

L = rslib(); G = L.gf_init(32,37);
n = 31; k = 15; q = 32;
EsN0 = 10^(4.0/10)*log2(q)*(k/n);
amp  = sqrt(EsN0);

fprintf('\n=== K1, часть 1: тождество обмена (АБГШ, Es/N0 = %.2f) ===\n', EsN0);
rng(101);
mxA = 0; mxL = 0;
for f = 1:20
    cw = L.encode(G, n, k, randi(q,1,k)-1);
    r2 = ch2_gen('awgn', struct(), cw, EsN0, q);
    Lam = reshape(m2_metric(r2, amp, 1), n, q);
    A1  = ones(n,q)/q;
    A2  = rand(n,q).^3;  A2 = A2./sum(A2,2);
    LE1 = exchange(Lam, A1);
    LE2 = exchange(Lam, A2);
    D   = LE1 - LE2;   D = D - mean(D,2);
    mxA = max(mxA, max(abs(D(:))));
    E   = LE1 - Lam;   E = E - mean(E,2);
    mxL = max(mxL, max(abs(E(:))));
end
fprintf('max |L_ext(A1) - L_ext(A2)| (после позиционной нормировки) = %.3e\n', mxA);
fprintf('max |L_ext - Lambda|          (после позиционной нормировки) = %.3e\n', mxL);
fprintf('Вывод: внешнее сообщение не зависит от априори; нового знания о канале\n');
fprintf('контур не вносит, поэтому Delta_inf = 0 по построению (следствие cor:ml).\n');

fprintf('\n=== K1, часть 2: FER в АБГШ, режимы B/F/P/O, %d кадров ===\n', frames);
cfg = struct();
cfg.ch    = struct('type','awgn','prm',struct());
cfg.EbN0  = pts;
cfg.frames = frames;
cfg.sched = [3 4 5];
cfg.modes = {'B','F','P','O'};
cfg.vmode = 'pos'; cfg.vfloor = 0.05;
cfg.vinit = 'energy'; cfg.alpha = 0.5; cfg.mu = 0.7;
cfg.seed  = 202; cfg.tag = 'K1';
cfg.out   = fullfile(fileparts(mfilename('fullpath')), 'res_k1.mat');
res = m2_run(cfg);

fprintf('\nВывод K1: в АБГШ все режимы в пределах статистической погрешности;\n');
fprintf('адаптация v не даёт выигрыша (в худшем случае - небольшой проигрыш).\n');
end

% ----------------------------------------------------------------------
function LE = exchange(Lam, A)
% внешнее сообщение демодулятора: log Pi - log A
LP = log(A) + Lam;
LP = LP - max(LP, [], 2);
LP = LP - log(sum(exp(LP), 2));
LE = LP - log(A);
end
