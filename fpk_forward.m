function [M, Ubar, drop] = fpk_forward(U, P)
Nq = P.Nq; Nt = P.Nt; K = P.K;
M = zeros(Nq, Nt+1);
M(:,1) = P.m0;
Ubar = zeros(Nt, K);
drop = zeros(Nt, 1);
I = speye(Nq);
Dq = 0.5*P.sigma^2/P.dq;
for n = 1:Nt
    u = reshape(U(n,:,:), [Nq, K]);
    m = M(:,n);
    Ubar(n,:) = m.'*u;
    drift = P.lambda - sum(u, 2);
    drop(n) = m(end)*(max(drift(end), 0) + Dq);
    A = build_generator(drift, P);
    mn = (I - P.dt*A.') \ m;
    mn = max(mn, 0);
    M(:,n+1) = mn/sum(mn);
end
end
