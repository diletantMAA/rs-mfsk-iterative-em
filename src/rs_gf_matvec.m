function y = rs_gf_matvec(G, M, v)
%RS_GF_MATVEC Произведение матрицы на вектор над GF(q).
[k, kk] = size(M);
y = zeros(1, kk);
for c = 1:k
    if v(c) ~= 0
        y = bitxor(y, G.mulM(M(c,:)'+1, v(c)+1)');
    end
end
end
