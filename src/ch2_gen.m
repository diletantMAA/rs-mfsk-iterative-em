function [r2, st] = ch2_gen(type, prm, tx, EsN0, q)
%CH2_GEN Реализация канала M-FSK вместе со скрытым состоянием помехи.
%   [r2, st] = ch2_gen(type, prm, tx, EsN0, q)
%
%   tx  - 1 x n индексы переданных символов (0..q-1) либо N x n
%   r2  - N x n x q, |r_{i,j}|^2 (квадраты модулей корреляционных выходов)
%
%   Отличие от rs_channels.m: помимо r2 возвращает ИСТИННОЕ состояние
%   канала, которое нужно для контрольных точек K1-K8 второй статьи:
%     st.v2   - истинная дисперсия помехи: N x n (по позициям, M1)
%               либо N x n x q (по тонам, M2);
%     st.hit  - маска поражённых позиций (N x n), импульсный канал;
%     st.jcol - номер поражённого тона (N x 1), узкополосная помеха (M2);
%     st.df   - положение помехи в шагах сетки тонов (N x 1);
%     st.c    - профиль sinc-утечки помехи по тонам (N x q);
%     st.amp  - амплитуда сигнала sqrt(EsN0);
%     st.type - имя сценария.
%
%   Средняя мощность шума нормирована к единице (как в rs_channels), так что
%   при v2 = 1 метрика совпадает с pi_from_r2.
%
%   Сценарии: 'awgn', 'impulsive' (prm.p, prm.T, prm.burst),
%   'nbi' (prm.JSR дБ, prm.df), 'watterson' (prm.fd, prm.tau, prm.Ts).
%
%   См. sec_exp.tex, контрольные точки K1-K8.

if isvector(tx) && ~isempty(tx), tx = reshape(tx, 1, []); end
[N, n] = size(tx);
amp = sqrt(EsN0);
st  = struct('type', lower(type), 'amp', amp);
sm  = idxmask2(tx, N, n, q);

st.hit  = false(N,n);
st.jcol = nan(N,1);
st.df   = nan(N,1);
st.c    = nan(N,q);

switch lower(type)
    case 'awgn'
        nz = (randn(N,n,q) + 1i*randn(N,n,q))/sqrt(2);
        r2 = abs(amp*sm + nz).^2;
        st.v2 = ones(N,n);

    case 'impulsive'
        p   = rs_getf(prm,'p',0.05);
        T   = rs_getf(prm,'T',10);
        Lb  = rs_getf(prm,'burst',1);
        sg2 = 1/(1 + p*T);                     % сохранение средней мощности
        hit = burstmask2(N, n, p, Lb);
        v2  = sg2*(1 + T*hit);
        nz  = sqrt(v2/2).*(randn(N,n,q) + 1i*randn(N,n,q));
        r2  = abs(amp*sm + nz).^2;
        st.hit = hit;
        st.v2  = v2;

    case 'nbi'
        JSR = rs_getf(prm,'JSR',6);
        J   = 10^(JSR/10);
        df  = rs_getf(prm,'df',[]);
        if isempty(df), df = q*rand(N,1); end
        if isscalar(df), df = df*ones(N,1); end
        fj  = 0:(q-1);
        c   = zeros(N, q);
        for f = 1:N, c(f,:) = msinc2(fj - df(f)); end
        th  = 2*pi*rand(N,1);
        gc  = amp*sqrt(J)*reshape(exp(1i*th),N,1,1).*reshape(c,N,1,q);
        nz  = (randn(N,n,q) + 1i*randn(N,n,q))/sqrt(2);
        r2  = abs(amp*sm + gc + nz).^2;
        st.v2   = 1 + J*reshape(c.^2, N, 1, q).*ones(N,n,q);
        st.jcol = mod(round(df), q) + 1;        % ближайший тон сетки (1-based)
        st.df   = df;
        st.c    = c;

    case {'watterson','rayleigh'}
        Ts  = rs_getf(prm,'Ts',1/93.75);
        fd  = rs_getf(prm,'fd',1.0);
        tau = rs_getf(prm,'tau',0);
        rho = exp(-2*pi^2*fd^2*Ts^2);
        h1  = ar1_2(rho, N, n);
        if tau > 0
            h2 = ar1_2(rho, N, n);
            fj = (0:(q-1))/Ts;
            g  = (h1 + reshape(exp(-2i*pi*tau*fj),1,1,q).*h2)/sqrt(2);
        else
            g  = h1;
        end
        nz = (randn(N,n,q) + 1i*randn(N,n,q))/sqrt(2);
        r2 = abs(amp*g.*sm + nz).^2;
        st.v2 = ones(N,n);
        st.g  = g;

    otherwise
        error('ch2_gen: неизвестный тип канала "%s"', type);
end
end

% ---------------------------------------------------------------- утилиты
function s = idxmask2(tx, N, n, q)
s = zeros(N,n,q);
s(sub2ind([N n q], repmat((1:N)',1,n), repmat(1:n,N,1), tx+1)) = 1;
end

function y = msinc2(x)
y = ones(size(x));
k = abs(x) > 1e-12;
y(k) = sin(pi*x(k))./(pi*x(k));
end

function h = ar1_2(rho, N, n)
h = zeros(N,n);
h(:,1) = (randn(N,1) + 1i*randn(N,1))/sqrt(2);
s = sqrt(max(1-rho^2,0));
for t = 2:n
    h(:,t) = rho*h(:,t-1) + s*(randn(N,1) + 1i*randn(N,1))/sqrt(2);
end
end

function hit = burstmask2(N, n, p, L)
if L <= 1
    hit = rand(N,n) < p;
    return;
end
pon = min(max(p,1e-4), 1-1e-4);
a = 1/max(L,1);
b = pon/(1-pon)*a;
hit = false(N,n);
st = rand(N,1) < pon;
for t = 1:n
    if t > 1
        u  = rand(N,1);
        st = (st & (u >= a)) | (~st & (u < b));
    end
    hit(:,t) = st;
end
end
