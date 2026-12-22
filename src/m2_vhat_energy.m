function v = m2_vhat_energy(r2, amp, vmode, vfloor)
%M2_VHAT_ENERGY Оценка дисперсии помехи по энергии - БЕЗ кодового ограничения.
%   v = m2_vhat_energy(r2, amp, vmode, vfloor)
%
%   Нижняя ступень оценивания \hat\psi: не использует ни кодовое
%   ограничение, ни априорную информацию. Именно такая оценка даёт
%   "комнату" информационного выигрыша, измеренную в K0.
%
%   vmode = 'pos'  (M1, поражённость позиции):
%       v_i = max( (sum_j |r_ij|^2 - amp^2)/q , vfloor )
%     т.к. E sum_j |r_ij|^2 = amp^2 + q*v_i.
%
%   vmode = 'tone' (M2, профиль по тонам):
%       v_j = max( (sum_i |r_ij|^2 - n*amp^2/q)/n , vfloor )
%     т.к. каждый тон оказывается переданным с вероятностью 1/q.

[N, n, q] = size(r2);
switch vmode
    case 'pos'
        v = max((sum(r2,3) - amp^2)/q, vfloor);          % N x n
    case 'tone'
        % E|r_ij|^2 = v_j + amp^2/q (каждый тон передаётся с вероятностью 1/q)
        e = sum(sum(r2,1),2) - N*n*amp^2/q;              % 1 x 1 x q
        v = max(reshape(e,1,1,q)/(N*n), vfloor);         % 1 x 1 x q
    otherwise
        error('m2_vhat_energy: неизвестный режим "%s"', vmode);
end
end
