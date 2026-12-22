function [r2, gi] = rs_channels(type, prm, tx, EsN0, q)
%RS_CHANNELS Квадраты модулей корреляционных выходов тонов M-FSK.
%   [r2, gi] = rs_channels(type, prm, tx, EsN0, q)
%   tx  - N x n индексы переданных символов (0..q-1)
%   r2  - N x n x q  |r_{i,j}|^2  (N - кадров, n - позиций, q - тонов)
%   gi  - служебная информация о реализации канала
%
%   Сценарии (средняя мощность шума нормирована к 1, Es/N0 = EsN0):
%     'awgn'      - АБГШ
%     'impulsive' - импульсные помехи: класс A (Бернулли-Гаусс),
%                   prm.p - вероятность поражения, prm.T - отношение
%                   дисперсий, prm.burst - средняя длина пачки (1 = без памяти)
%     'nbi'       - узкополосная помеха: prm.JSR (дБ), prm.df - частотное
%                   положение (в шагах сетки тонов), случайное на кадр
%     'watterson' - канал Уоттерсона: prm.fd (Гц, СКВ доплеровского
%                   рассеяния), prm.tau (с, разнесение двух лучей, 0 - плоский),
%                   prm.Ts (с, длительность символа)

[N, n] = size(tx);
amp = sqrt(EsN0);
gi  = struct();
sm  = idxmask(tx, N, n, q);

switch lower(type)
    case 'awgn'
        nz = (randn(N,n,q) + 1i*randn(N,n,q))/sqrt(2);
        r2 = abs(amp*sm + nz).^2;

    case 'impulsive'
        p  = rs_getf(prm,'p',0.05);
        T  = rs_getf(prm,'T',10);
        Lb = rs_getf(prm,'burst',1);
        sg2 = 1/(1 + p*T);                    % сохранение средней мощности
        hit = burstmask(N, n, p, Lb);
        v2  = sg2*(1 + T*hit);
        nz  = sqrt(v2/2).*(randn(N,n,q) + 1i*randn(N,n,q));
        r2  = abs(amp*sm + nz).^2;
        gi.hit = mean(hit(:));

    case 'nbi'
        JSR = rs_getf(prm,'JSR',6);
        J   = 10^(JSR/10);
        df  = rs_getf(prm,'df',[]);
        if isempty(df), df = q*rand(N,1); end       % случайное положение на кадр
        if isscalar(df), df = df*ones(N,1); end     % фиксированное положение
        fj  = 0:(q-1);
        c   = zeros(N, q);
        for f = 1:N, c(f,:) = msinc(fj - df(f)); end
        th  = 2*pi*rand(N,1);
        gc  = amp*sqrt(J)*reshape(exp(1i*th),N,1,1).*reshape(c,N,1,q);
        nz  = (randn(N,n,q) + 1i*randn(N,n,q))/sqrt(2);
        r2  = abs(amp*sm + gc + nz).^2;

    case {'watterson','rayleigh'}
        Ts  = rs_getf(prm,'Ts',1/93.75);
        fd  = rs_getf(prm,'fd',1.0);
        tau = rs_getf(prm,'tau',0);
        rho = exp(-2*pi^2*fd^2*Ts^2);
        h1  = ar1(rho, N, n);
        if tau > 0
            h2 = ar1(rho, N, n);
            fj = (0:(q-1))/Ts;
            g  = (h1 + reshape(exp(-2i*pi*tau*fj),1,1,q).*h2)/sqrt(2);
        else
            g  = h1;
        end
        nz = (randn(N,n,q) + 1i*randn(N,n,q))/sqrt(2);
        r2 = abs(amp*g.*sm + nz).^2;
        gi.gmean = mean(abs(g(:)).^2);

    otherwise
        error('rs_channels: неизвестный тип канала "%s"', type);
end
end

% ---------------------------------------------------------------- утилиты
function s = idxmask(tx, N, n, q)
s = zeros(N,n,q);
s(sub2ind([N n q], repmat((1:N)',1,n), repmat(1:n,N,1), tx+1)) = 1;
end

function y = msinc(x)
y = ones(size(x));
k = abs(x) > 1e-12;
y(k) = sin(pi*x(k))./(pi*x(k));
end

function h = ar1(rho, N, n)
% комплексный гауссов процесс единичной мощности, корреляция rho по времени
h = zeros(N,n);
h(:,1) = (randn(N,1) + 1i*randn(N,1))/sqrt(2);
s = sqrt(max(1-rho^2,0));
for t = 2:n
    h(:,t) = rho*h(:,t-1) + s*(randn(N,1) + 1i*randn(N,1))/sqrt(2);
end
end

function hit = burstmask(N, n, p, L)
% маска поражённых символов: Бернулли (L<=1) или Гилберт-Эллиотт
if L <= 1
    hit = rand(N,n) < p;
    return;
end
pon = min(max(p,1e-4), 1-1e-4);
a = 1/max(L,1);              % on  -> off
b = pon/(1-pon)*a;           % off -> on (стационарная доля on = pon)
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
