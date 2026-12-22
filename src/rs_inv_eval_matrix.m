function M = rs_inv_eval_matrix(L, G, n, k)
%RS_INV_EVAL_MATRIX Обратная матрица к A(i,j)=x_i^(j-1), i,j<=k (над GF(q)).
P  = L.xpow(G, n, k);
AA = [P(1:k,:) eye(k)];
for c = 1:k
    idx = find(AA(c:k,c) ~= 0, 1);
    if isempty(idx), M = eye(k); return; end
    idx = idx + c - 1;
    AA([c idx],:) = AA([idx c],:);
    if AA(c,c) ~= 1
        AA(c,:) = G.mulM(L.inv(G,AA(c,c))+1, AA(c,:)+1);
    end
    msk = true(k,1); msk(c) = false;
    if any(AA(msk,c) ~= 0)
        AA(msk,:) = bitxor(AA(msk,:), G.mulM(AA(msk,c)+1, AA(c,:)+1));
    end
end
M = AA(:, k+1:end);
end
