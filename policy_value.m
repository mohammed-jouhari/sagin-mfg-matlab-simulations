function V = policy_value(U, a, P)
Nq = P.Nq; Nt = P.Nt; K = P.K; q = P.q;
V = zeros(Nq, Nt+1);
V(:,Nt+1) = P.wT*q;
I = speye(Nq);
for n = Nt:-1:1
    u = reshape(U(n,:,:), [Nq, K]);
    drift = P.lambda - sum(u, 2);
    A = build_generator(drift, P);
    L = P.wq*q + u*a(n,:).' + 0.5*(u.^2)*P.b(:);
    V(:,n) = (I/P.dt - A) \ (V(:,n+1)/P.dt + L);
end
end
