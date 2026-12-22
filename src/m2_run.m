function res = m2_run(cfg)
%M2_RUN Кривые FER для режимов B/F/P/O на ОБЩИХ реализациях канала.
%   res = m2_run(cfg)
%
%   Все режимы декодируют ОДИН И ТОТ ЖЕ кадр (то же r2, та же реализация
%   помехи), поэтому сравнение парное. Последовательность случайных чисел
%   фиксируется на точку Eb/N0.
%
%   cfg: ch (type,prm), EbN0, frames, n, k, q, modes, sched, mmax, mu,
%        Ts, vmode, vfloor, alpha, vinit, seed, out, tag, quiet
%
%   res.<mode>: fer, errs, frames, layers, cost, vmean, ms

def = struct('ch', struct('type','awgn','prm',struct()), ...
             'EbN0', 4, 'frames', 300, ...
             'n', 31, 'k', 15, 'q', 32, ...
             'modes', {{'B','F','P'}}, 'sched', [1 2 3], 'mmax', 4, ...
             'mu', 0.7, 'Ts', 1.0, ...
             'vmode', 'pos', 'vfloor', 0.05, 'alpha', 1.0, 'vinit', 'one', ...
             'seed', 11, 'out', '', 'tag', '', 'quiet', false);
if nargin < 1, cfg = struct(); end
cfg = merge_struct(def, cfg);

n = cfg.n; k = cfg.k; q = cfg.q;
L = rslib();
G = L.gf_init(q, 37);
Minv = rs_inv_eval_matrix(L, G, n, k);

res = struct();
res.EbN0 = cfg.EbN0(:)';
res.cfg   = cfg;
res.hdr   = sprintf('RS(%d,%d)/GF(%d), канал %s, режимы %s', ...
                    n, k, q, cfg.ch.type, strjoin(cfg.modes, '/'));

for md = cfg.modes
    m = md{1};
    res.(m) = struct('fer', nan(1,numel(cfg.EbN0)), 'errs', nan(1,numel(cfg.EbN0)), ...
                     'frames', nan(1,numel(cfg.EbN0)), 'layers', nan(1,numel(cfg.EbN0)), ...
                     'cost', nan(1,numel(cfg.EbN0)), 'vmean', nan(1,numel(cfg.EbN0)), ...
                     'nupd', nan(1,numel(cfg.EbN0)), 'ms', nan(1,numel(cfg.EbN0)));
end

t00 = tic;
for ie = 1:numel(cfg.EbN0)
    EbN0 = cfg.EbN0(ie);
    EsN0 = 10^(EbN0/10)*log2(q)*(k/n);
    rng(cfg.seed*1000 + round(EbN0*100));

    ctx = struct('L',L, 'G',G, 'n',n, 'k',k, 'q',q, 'EsN0',EsN0, ...
                 'sched',cfg.sched, 'mmax',cfg.mmax, 'mu',cfg.mu, 'Ts',cfg.Ts, ...
                 'vmode',cfg.vmode, 'vfloor',cfg.vfloor, 'alpha',cfg.alpha, ...
                 'vinit',cfg.vinit, 'vtrue',1);

    acc = struct();
    for md = cfg.modes
        acc.(md{1}) = struct('eF',0,'nF',0,'sL',0,'sC',0,'sV',0,'sU',0,'sT',0);
    end

    for f = 1:cfg.frames
        msg = randi(q,1,k) - 1;
        cw  = L.encode(G, n, k, msg);
        [r2, st] = ch2_gen(cfg.ch.type, cfg.ch.prm, cw, EsN0, q);
        ctx.vtrue = st.v2;
        for md = cfg.modes
            m = md{1};
            t1  = tic;
            out = m2_decode_frame(ctx, r2, m);
            dt  = toc(t1);
            s = acc.(m);
            s.nF = s.nF + 1;
            s.sT = s.sT + dt;
            s.sL = s.sL + out.layers;
            s.sC = s.sC + out.cost;
            s.sV = s.sV + out.vmean;
            s.sU = s.sU + out.nupd;
            if ~isempty(out.best)
                mh = rs_gf_matvec(G, Minv, out.best(1:k)');
                if ~isequal(mh, msg), s.eF = s.eF + 1; end
            else
                s.eF = s.eF + 1;
            end
            acc.(m) = s;
        end
        if ~cfg.quiet && mod(f,50) == 0
            fprintf('  [%s] %.1f дБ: %4d/%d кадров:', cfg.tag, EbN0, f, cfg.frames);
            for md = cfg.modes
                s = acc.(md{1});
                fprintf(' %s=%.3f', md{1}, s.eF/s.nF);
            end
            fprintf('\n');
        end
    end

    for md = cfg.modes
        m = md{1}; s = acc.(m);
        res.(m).errs(ie)   = s.eF;
        res.(m).frames(ie) = s.nF;
        res.(m).fer(ie)    = s.eF/max(s.nF,1);
        res.(m).layers(ie) = s.sL/max(s.nF,1);
        res.(m).cost(ie)   = s.sC/max(s.nF,1);
        res.(m).vmean(ie)  = s.sV/max(s.nF,1);
        res.(m).nupd(ie)   = s.sU/max(s.nF,1);
        res.(m).ms(ie)     = 1000*s.sT/max(s.nF,1);
    end
    res.elapsed = toc(t00);
    if ~isempty(cfg.out), save(cfg.out, 'res'); end
end
res.total = toc(t00);
if ~isempty(cfg.out), save(cfg.out, 'res'); end

% ---- сводка ------------------------------------------------------------
fprintf('\n=== %s ===\n', res.hdr);
fprintf('%8s', 'Eb/N0');
for md = cfg.modes, fprintf('%10s', md{1}); end
fprintf('%10s%10s%10s\n', 'F/B', 'F/P', 'ms/P');
for ie = 1:numel(cfg.EbN0)
    fprintf('%8.2f', cfg.EbN0(ie));
    for md = cfg.modes, fprintf('%10.4f', res.(md{1}).fer(ie)); end
    b = res.(cfg.modes{1}).fer(ie);
    fm = 'F'; pm = 'P';
    if any(strcmp(cfg.modes,'F')), fF = res.F.fer(ie); else, fF = NaN; end
    if any(strcmp(cfg.modes,'P')), fP = res.P.fer(ie); else, fP = NaN; end
    fprintf('%10.2f%10.2f%10.0f\n', rat(b,fF), rat(fF,fP), res.(cfg.modes{end}).ms(ie));
end
fprintf('кадров на точку: %d; время %.0f c\n', cfg.frames, res.total);
end

% ----------------------------------------------------------------------
function r = rat(a, b)
if isnan(a) || isnan(b) || b <= 0, r = NaN; else, r = a/b; end
end

function s = merge_struct(def, cfg)
s = def;
f = fieldnames(cfg);
for i = 1:numel(f), s.(f{i}) = cfg.(f{i}); end
end
