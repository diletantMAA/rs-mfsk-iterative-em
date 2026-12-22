function res = k3_split(pts, frames, tag)
%K3_SPLIT Контрольная точка K3: разложение Delta_tot = Delta_ext + Delta_inf.
%
%   Режимы (на одних и тех же реализациях канала):
%     B - один слой, номинальная метрика (v = 1);
%     F - каскад слоёв, метрика заморожена на номинале;
%     P - каскад слоёв + оценка v по энергии и EM-уточнение;
%     E - один слой с оценкой v по энергии (M1-lite без контура);
%     O - оракул (истинная дисперсия).
%
%   Разложение при фиксированном ОСШ:
%     Delta_ext = FER(B)/FER(F),   Delta_inf = FER(F)/FER(P),
%     комната    = FER(B)/FER(O).
%
%   Запуск: k3_split                 (точки 3.0/3.5/4.0 дБ, 150 кадров)
%           k3_split(3.0, 150)       (одна точка)

if nargin < 1 || isempty(pts),    pts = [3.0 3.5 4.0]; end
if nargin < 2 || isempty(frames), frames = 150; end
if nargin < 3 || isempty(tag),    tag = 'main'; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); addpath(fileparts(mfilename('fullpath')));

cfg = struct();
cfg.ch     = struct('type','impulsive','prm',struct('p',0.05,'T',10,'burst',4));
cfg.EbN0   = pts;
cfg.frames = frames;
cfg.sched  = [3 4 5];
cfg.modes  = {'B','E','F','P','O'};
cfg.vmode  = 'pos'; cfg.vfloor = 0.05;
cfg.vinit  = 'energy'; cfg.alpha = 0.5; cfg.mu = 0.7;
cfg.seed   = 404;
cfg.tag    = ['K3-' tag];
cfg.out    = fullfile(fileparts(mfilename('fullpath')), ['res_k3_' tag '.mat']);

res = m2_run(cfg);

fprintf('\n=== K3: разложение выигрыша, RS(31,15), impulsive L=4 p=0.05 T=10 ===\n');
fprintf('%6s %8s %8s %8s %8s %8s %8s %8s\n', ...
        'Eb/N0','FER_B','FER_F','FER_P','FER_O','ext','inf','room');
for ie = 1:numel(cfg.EbN0)
    b = res.B.fer(ie); fF = res.F.fer(ie); p = res.P.fer(ie); o = res.O.fer(ie);
    fprintf('%6.2f %8.4f %8.4f %8.4f %8.4f %8.2f %8.2f %8.2f\n', ...
            cfg.EbN0(ie), b, fF, p, o, r(b,fF), r(fF,p), r(b,o));
end
fprintf('\nстоимость (условий интерполяции на кадр): B %.0f | F %.0f | P %.0f | O %.0f\n', ...
        mean(res.B.cost), mean(res.F.cost), mean(res.P.cost), mean(res.O.cost));
fprintf('слоёв на кадр: F %.2f | P %.2f\n', mean(res.F.layers), mean(res.P.layers));
fprintf('\nЕсли ext ~ 1, поисковый выигрыш в этом канале отсутствует и весь\n');
fprintf('выигрыш информационный: inf совпадает с "комнатой" room.\n');
end

% ----------------------------------------------------------------------
function y = r(a,b)
if b <= 0 || isnan(b) || isnan(a), y = NaN; else, y = a/b; end
end
