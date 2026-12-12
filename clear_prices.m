function a = clear_prices(V, M, P, mode)
Nq = P.Nq; Nt = P.Nt; K = P.K; dq = P.dq;
Vn1 = V(:, 2:Nt+1);
Pg = zeros(Nq, Nt);
Pg(2:end-1,:) = (Vn1(3:end,:) - Vn1(1:end-2,:))/(2*dq);
Pg(1,:) = 0;
Pg(end,:) = (Vn1(end,:) - Vn1(end-1,:))/dq;
Mn = M(:, 1:Nt);
aLo = tier_prices(zeros(Nt, K), P, mode);
aHi = max(aLo, repmat(max(Pg, [], 1).', 1, K) + 1e-6);
for it = 1:P.nBisect
    aMid = 0.5*(aLo + aHi);
    Ub = zeros(Nt, K);
    for k = 1:K
        uk = (Pg - repmat(aMid(:,k).', Nq, 1))/P.b(k);
        uk = min(max(uk, 0), repmat(P.umax(:,k).', Nq, 1));
        Ub(:,k) = sum(Mn.*uk, 1).';
    end
    G = aMid - tier_prices(Ub, P, mode);
    pos = G > 0;
    aHi(pos) = aMid(pos);
    aLo(~pos) = aMid(~pos);
end
a = 0.5*(aLo + aHi);
end
