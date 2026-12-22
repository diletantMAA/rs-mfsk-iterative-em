function v = m2_vhat_em(r2, amp, qpost, vmode, vfloor, vold, alpha)
%M2_VHAT_EM M-шаг EM: пересчёт дисперсии помехи по апостериорным
% вероятностям тонов, то есть С ИСПОЛЬЗОВАНИЕМ кодового ограничения.
%   v = m2_vhat_em(r2, amp, qpost, vmode, vfloor, vold, alpha)
%
%   qpost - n x q, апостериорные вероятности тонов (после декодера),
%           sum_j qpost(i,j) = 1
%
%   Скрытая переменная - номер переданного тона a_i. Полные данные:
%       E[|n_ij|^2 | q] = |r_ij|^2 - 2*amp*|r_ij|*q_ij + amp^2*q_ij
%   (фаза некогерентного приёма неизвестна и усреднена, поэтому берётся
%   модуль, а не Re r_ij).
%
%   M-шаг:
%     vmode='pos'  (M1): v_i = mean_j e_ij
%     vmode='tone' (M2): v_j = mean_i e_ij
%   Сглаживание с предыдущей оценкой: v = (1-alpha)*vold + alpha*vnew.
%
%   Отличие от m2_vhat_energy: qpost содержит вклад декодера (кодового
%   ограничения), поэтому оценка точнее - это и есть механизм
%   информационного выигрыша Delta_inf.

[n, q] = size(qpost);
[N, n2, q2] = size(r2);
if N ~= 1 || n2 ~= n || q2 ~= q
    error('m2_vhat_em: ожидается r2 размера 1 x %d x %d', n, q);
end
rf = reshape(r2, n, q);

e = rf - 2*amp*sqrt(rf).*qpost + amp^2*qpost;    % n x q

switch vmode
    case 'pos'
        vnew = mean(e, 2);                        % n x 1
        vnew = reshape(max(vnew, vfloor), n, 1);
    case 'tone'
        vnew = mean(e, 1);                        % 1 x q
        vnew = reshape(max(vnew, vfloor), 1, 1, q);
    otherwise
        error('m2_vhat_em: неизвестный режим "%s"', vmode);
end

if isempty(vold)
    v = vnew;
else
    if numel(vold) == 1
        vold = vold*ones(size(vnew));
    elseif numel(vold) == numel(vnew)
        vold = reshape(vold, size(vnew));
    else
        error('m2_vhat_em: vold (%s) не согласована с vnew (%s)', ...
              mat2str(size(vold)), mat2str(size(vnew)));
    end
    v = (1-alpha)*vold + alpha*vnew;
end
v = max(v, vfloor);
end
