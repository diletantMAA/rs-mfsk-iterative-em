function L = rslib()
%RSLIB Библиотека моделирования: GF(2^m), РС-код (оценка в точках),
% декодеры (BDD, Chase, Кёттер-Варди), некогерентный M-FSK.
% Доступ через структуру хэндлов:  L = rslib();  G = L.gf_init(32,37);

L.gf_init   = @f_gf_init;
L.xpow      = @f_xpow;
L.encode    = @f_encode;
L.xorsum    = @f_xorsum;
L.bdd       = @f_bdd;
L.chase     = @f_chase;
L.kv_mult   = @f_kv_mult;
L.kv_prof   = @f_kv_prof;
L.kv_prop   = @f_kv_prop;
L.kv_interp = @f_kv_interp;
L.kv_dec    = @f_kv_dec;
L.kv_dec_M  = @f_kv_dec_M;
L.roots     = @f_roots;
L.conv      = @f_conv_trunc;
L.demod     = @f_demod;
L.ser       = @f_ser;
L.inv       = @f_inv;
L.polyval   = @f_polyval;
end

% =======================================================================
%                          ПОЛЕ Галуа GF(2^m)
% =======================================================================
function G = f_gf_init(q, prim)
m = round(log2(q));
G.q = q; G.m = m; G.nfull = q-1;
ex = zeros(1, 2*q+2);
lg = -ones(1, q);
e = 1;
for i = 1:q-1
    ex(i) = e;  lg(e+1) = i-1;
    e = 2*e;
    if e >= q, e = bitxor(e, prim); end
end
for i = q:(2*q+1)
    ex(i) = ex(i-(q-1));
end
G.exp = ex; G.log = lg;
mt = zeros(q,q);
for a = 2:q
    for b = 2:q
        mt(a,b) = ex(lg(a)+lg(b)+1);
    end
end
G.mulM = mt;
G.mul  = mt(:);
end

function y = f_inv(G, a)
if a == 0, y = 0; return; end
y = G.exp(mod(G.nfull - G.log(a+1), G.nfull) + 1);
end

function y = f_vmul(G, a, b)
% поэлементное умножение над GF(q)
a = a(:); b = b(:);
y = G.mul(a*G.q + b + 1);
end

function P = f_xpow(G, n, m)
% P(i+1,j) = x_i^(j-1), x_i = alpha^i, i = 0..n-1
ii = (0:n-1)';
jj = 0:(m-1);
P  = G.exp(mod(ii*jj, G.nfull)+1);
end

function y = f_polyval(G, p, x)
% значение многочлена p (p(1) - свободный член)
y = 0;
for i = numel(p):-1:1
    y = G.mulM(y+1, x+1);
    y = bitxor(y, p(i));
end
end

% =======================================================================
%                     КОДИРОВАНИЕ (оценка в точках)
% =======================================================================
function cw = f_encode(G, n, k, msg)
N = size(msg,1);
P = f_xpow(G, n, k);
cw = zeros(N, n);
for j = 1:k
    cw = bitxor(cw, G.mulM(msg(:,j)+1, P(:,j)'+1));
end
end

function s = f_xorsum(v)
v = reshape(v, 1, []);
while numel(v) > 1
    if mod(numel(v),2), v = [v 0]; end %#ok<AGROW>
    v = bitxor(v(1:2:end), v(2:2:end));
end
s = v;
end

% =======================================================================
%                        ЖЁСТКОЕ ДЕКОДИРОВАНИЕ (BDD)
% =======================================================================
function [cw, ok] = f_bdd(G, n, k, r)
t = floor((n-k)/2);
cw = r; ok = false;
if n-k < 1, ok = true; return; end
P = f_xpow(G, n, n-k+1);
S = zeros(1, n-k);
for j = 1:(n-k)
    S(j) = f_xorsum(f_vmul(G, r', P(:,j+1)));
end
if all(S == 0), ok = true; return; end

[lam, Ld] = f_bm(G, S);
if Ld > t || Ld == 0, return; end

pos = [];
lamp = lam(1:Ld+1);
for i = 0:n-1
    if f_polyval(G, lamp, G.exp(mod(-i, G.nfull)+1)) == 0
        pos(end+1) = i; %#ok<AGROW>
    end
end
if numel(pos) ~= Ld, return; end

A = zeros(Ld, Ld+1);
for j = 1:Ld
    A(j,1:Ld) = G.exp(mod(j*pos, G.nfull)+1);
    A(j,Ld+1) = S(j);
end
[x, sing] = f_gfsolve(G, A);
if sing, return; end
cw = r;
for kk = 1:Ld
    cw(pos(kk)+1) = bitxor(cw(pos(kk)+1), x(kk));
end
for j = 1:(n-k)
    if f_xorsum(f_vmul(G, cw', P(:,j+1))) ~= 0, return; end
end
ok = true;
end

function [lam, Ld] = f_bm(G, S)
% Берлекэмп-Месси (Лин-Костелло, индекс r 0-based)
N = numel(S);
lam = zeros(1, N+1); lam(1) = 1;
B   = zeros(1, N+1); B(1)   = 1;
Ld = 0; ms = 1; b = 1;
for r = 0:(N-1)
    d = S(r+1);
    for i = 1:Ld
        if lam(i+1) ~= 0 && S(r+1-i) ~= 0
            d = bitxor(d, G.mulM(lam(i+1)+1, S(r+1-i)+1));
        end
    end
    if d == 0
        ms = ms + 1;
        continue;
    end
    T  = lam;
    cf = G.mulM(d+1, f_inv(G,b)+1);
    for i = 1:(N+1-ms)
        if B(i) ~= 0
            lam(i+ms) = bitxor(lam(i+ms), G.mulM(cf+1, B(i)+1));
        end
    end
    if 2*Ld <= r
        Ld = r + 1 - Ld;
        B = T; b = d; ms = 1;
    else
        ms = ms + 1;
    end
end
end

function [x, sing] = f_gfsolve(G, A)
% решение A x = b над GF; A - расширенная матрица (n x n+1)
n = size(A,1); sing = false;
for c = 1:n
    idx = find(A(c:n, c) ~= 0, 1);
    if isempty(idx), sing = true; x = zeros(n,1); return; end
    idx = idx + c - 1;
    A([c idx],:) = A([idx c],:);
    if A(c,c) ~= 1
        A(c,:) = G.mulM(f_inv(G, A(c,c))+1, A(c,:)+1);
    end
    msk = true(n,1); msk(c) = false;
    if any(A(msk,c) ~= 0)
        A(msk,:) = bitxor(A(msk,:), G.mulM(A(msk,c)+1, A(c,:)+1));
    end
end
x = A(:, end);
end

% =======================================================================
%                  Chase-II (символьный, без стираний)
% =======================================================================
function [cw, ok] = f_chase(G, n, k, Pi, p)
[~, ord] = sort(Pi, 2, 'descend');
r = ord(:,1)' - 1;
rel = log(Pi(sub2ind(size(Pi), (1:n)', ord(:,1))) + 1e-300) - ...
      log(Pi(sub2ind(size(Pi), (1:n)', ord(:,2))) + 1e-300);
[~, worst] = sort(rel, 'ascend');
posw = worst(1:min(p,n));
alt  = ord(posw, 2) - 1;
ok = false; cw = r; best = -Inf;
for pat = 0:(2^numel(posw)-1)
    rt = r;
    for b = 1:numel(posw)
        if bitand(pat, 2^(b-1)), rt(posw(b)) = alt(b); end
    end
    [c, f] = f_bdd(G, n, k, rt);
    if f
        sc = f_score(Pi, c);
        if sc > best, best = sc; cw = c; ok = true; end
    end
end
end

function s = f_score(Pi, c)
n = numel(c);
s = sum(log(Pi(sub2ind(size(Pi), (1:n)', c(:)+1)) + 1e-300));
end

% =======================================================================
%                       КЁТТЕР - ВАРДИ
% =======================================================================
function M = f_kv_prof(G, Pi, m1, m2) %#ok<INUSD>
% Профильное назначение кратностей: m1 - лучшему символу позиции,
% m2 - второму, остальным 0. Бюджет s = (m1+m2)*n.
[n, q] = size(Pi);
M = zeros(n, q);
[~, ord] = sort(Pi, 2, 'descend');
for i = 1:n
    M(i, ord(i,1)) = m1;
    if m2 > 0 && q > 1, M(i, ord(i,2)) = m2; end
end
end

function M = f_kv_prop(G, Pi, lam, mmax) %#ok<INUSD>
% Пропорциональное назначение кратностей (КВ, алгоритм 1):
% m_ij = min(mmax, floor(lam * Pi_ij)). Средняя кратность ~ lam.
% Зависит от величин мягкой информации, поэтому чувствительно к её обновлению.
M = min(mmax, floor(lam*Pi));
end

function M = f_kv_mult(G, Pi, budget, mmax) %#ok<INUSD>
% Жадное назначение кратностей (КВ): budget шагов, цена (m+1)*Pi
[n, q] = size(Pi);
M = zeros(n,q);
nc = Pi;
for it = 1:budget
    [~, idx] = max(nc(:));
    M(idx) = M(idx) + 1;
    if M(idx) >= mmax
        nc(idx) = -Inf;
    else
        nc(idx) = (M(idx)+1)*Pi(idx);
    end
end
end

function [Qm, Rm, xv, mono] = f_kv_interp(G, n, k, M)
% Интерполяция с кратностями: ищем ненулевое Q(x,y) взвешенной степени
% (1,k-1) <= D, удовлетворяющее условиям Ассе во всех точках (x_i, alpha_j)
% с кратностью M(i,j). Реализация - линейная алгебра над GF(q).
[q, ~] = size(M);
Rm = []; xv = []; mono = []; Qm = [];

nCond = 0;
for i = 1:n
    for j = 1:q
        mm = M(i,j);
        if mm > 0, nCond = nCond + mm*(mm+1)/2; end
    end
end
if nCond == 0, return; end

cnt = @(D) sum(max(0, D - (k-1)*(0:floor(D/(k-1))) + 1));
D = 0;
while cnt(D) < nCond + 2, D = D + 1; end
A = []; B = [];
for b = 0:floor(D/(k-1))
    for a = 0:(D - (k-1)*b)
        A(end+1) = a; B(end+1) = b; %#ok<AGROW>
    end
end
nMono = numel(A);
Nmax = max([D, max(B)]) + 2;
bc = zeros(Nmax+1, Nmax+1);
bc(:,1) = 1;
for aa = 1:Nmax
    for uu = 1:aa
        bc(aa+1,uu+1) = mod(bc(aa,uu) + bc(aa,uu+1), 2);
    end
end

R = zeros(nCond, nMono);
row = 0;
for i = 1:n
    for j = 1:q
        mm = M(i,j);
        if mm <= 0, continue; end
        yv = j-1;
        for u = 0:mm-1
            for v = 0:mm-1-u
                row = row + 1;
                c1 = reshape(bc(A+1, u+1), 1, []) .* ...
                     reshape(G.exp(mod(A.*(i-1) - u*(i-1), G.nfull)+1), 1, []);
                c1(A < u) = 0;
                if yv == 0
                    c2 = double(B == v);
                else
                    c2 = reshape(bc(B+1, v+1), 1, []) .* ...
                         reshape(G.exp(mod(B.*G.log(yv+1) - v*G.log(yv+1), G.nfull)+1), 1, []);
                    c2(B < v) = 0;
                end
                R(row,:) = f_vmul(G, c1, c2);
            end
        end
    end
end

nR = size(R,1); nC = size(R,2);
rowp = 1; pivCol = zeros(1,nR);
for c = 1:nC
    idx = find(R(rowp:end, c) ~= 0, 1);
    if isempty(idx), continue; end
    idx = idx + rowp - 1;
    R([rowp idx],:) = R([idx rowp],:);
    if R(rowp,c) ~= 1
        R(rowp,:) = G.mulM(f_inv(G, R(rowp,c))+1, R(rowp,:)+1);
    end
    msk = true(nR,1); msk(rowp) = false;
    if any(R(msk,c) ~= 0)
        R(msk,:) = bitxor(R(msk,:), G.mulM(R(msk,c)+1, R(rowp,:)+1));
    end
    pivCol(rowp) = c;
    rowp = rowp + 1;
    if rowp > nR, break; end
end
pivCol = pivCol(1:rowp-1);
free = setdiff(1:nC, pivCol);
if isempty(free), return; end

% Из ядра берём элемент минимальной фактической взвешенной степени:
% произвольный элемент может быть вырожденным.
bestx = []; bestw = Inf;
wdeg = A + (k-1)*B;
for ff = free
    x = zeros(nC,1);
    x(ff) = 1;
    for r = numel(pivCol):-1:1
        acc = 0;
        for c = free
            if x(c) ~= 0 && R(r,c) ~= 0
                acc = bitxor(acc, G.mulM(R(r,c)+1, x(c)+1));
            end
        end
        x(pivCol(r)) = acc;
    end
    w = max(wdeg(x ~= 0));
    if w < bestw, bestw = w; bestx = x; end
end
xv = bestx;
Qm = zeros(D+1, max(B)+1);
for m = 1:nMono
    Qm(A(m)+1, B(m)+1) = xv(m);
end
if nargout > 1
    Rm = R; mono = [A(:) B(:)];
end
end

% --------------------- поиск корней (Рот-Рукенштейн) --------------------
function F = f_roots(G, Qm, k)
% Все f, deg f < k, с Q(x,f(x)) = 0. На каждом шаге подстановка
% y -> f_i + x*y и деление на x^e. Линеаризация по dQ/dy в GF(2^m) не
% годится: производная часто тождественно нулевая.
F = {};
if isempty(Qm), return; end
br = {Qm};
fc = {[]};
for i = 0:(k-1)
    nbr = {}; nfc = {};
    for s = 1:numel(br)
        Q  = br{s};
        p0 = Q(1,:);
        rts = [];
        for a = 0:G.q-1
            if f_polyval(G, p0, a) == 0, rts(end+1) = a; end %#ok<AGROW>
        end
        for a = rts
            Q2 = f_yshift(G, Q, a);
            Q3 = f_xdivide(G, Q2);
            if isempty(Q3), continue; end
            nbr{end+1} = Q3;                %#ok<AGROW>
            nfc{end+1} = [fc{s} a];         %#ok<AGROW>
        end
    end
    if isempty(nbr), return; end
    if numel(nbr) > 256, nbr = nbr(1:256); nfc = nfc(1:256); end
    br = nbr; fc = nfc;
end
for s = 1:numel(fc)
    if f_check_root(G, Qm, fc{s})
        F{end+1} = fc{s}; %#ok<AGROW>
    end
end
end

function Q2 = f_yshift(G, Q, a)
% Q(x, a + x*y)
[D, B1] = size(Q); B = B1-1;
Q2 = zeros(D+B, B1);
for j = 0:B
    col = zeros(D,1);
    for b = j:B
        if mod(nchoosek(b,j),2) == 0, continue; end
        pw = 1;
        for t = 1:(b-j), pw = G.mulM(pw+1, a+1); end
        if pw ~= 0 || (b == j)
            col = bitxor(col, f_vmul(G, Q(:,b+1), pw));
        end
    end
    Q2((1+j):(D+j), j+1) = col;
end
end

function Q3 = f_xdivide(G, Q) %#ok<INUSD>
% деление на x^e (e - минимальная эффективная степень)
[D, B1] = size(Q); B = B1-1;
if all(Q(:) == 0), Q3 = []; return; end
e = Inf;
for j = 0:B
    rw = find(Q(:,j+1) ~= 0, 1);
    if ~isempty(rw), e = min(e, rw-1); end
end
if isinf(e), Q3 = []; return; end
Q3 = zeros(D, B1);
for j = 0:B
    sh = e;
    if sh >= D, continue; end
    Q3(1:(D-sh), j+1) = Q((1:(D-sh))+sh, j+1);
end
end

function ok = f_check_root(G, Qm, fc)
% точная проверка Q(x,f) = 0
B = size(Qm,2);
Lf = numel(fc);
L = size(Qm,1) + Lf;
fb = cell(1,B);
fb{1} = 1;
for b = 2:B
    fb{b} = f_conv_trunc(G, fb{b-1}, fc, L);
end
R = 0;
for b = 1:B
    R = bitxor(R, f_conv_trunc(G, Qm(:,b)', fb{b}, L));
end
ok = all(R == 0);
end

function c = f_conv_trunc(G, a, b, L)
% произведение многочленов над GF с усечением до степени L-1
n1 = numel(a); n2 = numel(b);
c = zeros(1, L);
for j = 1:n2
    if b(j) == 0, continue; end
    if j > L, break; end
    t = G.mulM(a(1:min(n1, L-j+1))'+1, b(j)+1)';
    c(j:j+numel(t)-1) = bitxor(c(j:j+numel(t)-1), t);
end
end

function [best, Ls, sc] = f_kv_dec_M(G, n, k, Pi, M)
% декодирование КВ при заданной матрице кратностей
Qm = f_kv_interp(G, n, k, M);
F  = f_roots(G, Qm, k);
Ls = zeros(numel(F), n);
sc = -Inf(1, numel(F));
for s = 1:numel(F)
    wv = f_encode(G, n, k, F{s});
    Ls(s,:) = wv;
    sc(s) = f_score(Pi, wv);
end
best = [];
if ~isempty(sc)
    [~, im] = max(sc);
    best = Ls(im,:);
end
end

function [best, Ls, sc] = f_kv_dec(G, n, k, Pi, budget, mmax)
M = f_kv_mult(G, Pi, budget, mmax);
[best, Ls, sc] = f_kv_dec_M(G, n, k, Pi, M);
end

% =======================================================================
%                    КАНАЛ: некогерентный M-FSK
% =======================================================================
function [Pi, LLR] = f_demod(G, n, q, EsN0, tx) %#ok<INUSD>
N = size(tx,1);
N0 = 1;
amp = sqrt(EsN0);
nz = sqrt(N0/2)*(randn(N,n,q) + 1i*randn(N,n,q));
r2 = abs(nz).^2;
idx = sub2ind([N n q], repmat((1:N)',1,n), repmat(1:n,N,1), tx+1);
r2(idx) = abs(amp + nz(idx)).^2;
x = 2*amp*sqrt(r2)/N0;
lw = x + log(besseli(0, x, 1));
lw = lw - max(lw, [], 3);
Pi = exp(lw);
Pi = Pi ./ sum(Pi, 3);
LLR = lw;
end

function Ps = f_ser(M, g)
% точная вероятность ошибки символа некогерентного ортогонального M-FSK
if g <= 1e-12, Ps = (M-1)/M; return; end
f = @(y) exp(-(sqrt(y)-sqrt(g)).^2).*besseli(0, 2*sqrt(g*y), 1).*(1-exp(-y)).^(M-1);
hi = g + 12*sqrt(g+1) + 60;
Pc = integral(f,0,g,'AbsTol',1e-15,'RelTol',1e-11) + ...
     integral(f,g,hi,'AbsTol',1e-15,'RelTol',1e-11);
Ps = min(max(1-Pc,0), (M-1)/M);
end
