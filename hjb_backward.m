function [U, V] = hjb_backward(a, P)
Nq = P.Nq; Nt = P.Nt; K = P.K; dq = P.dq; q = P.q;
U = zeros(Nt, Nq, K);
V = zeros(Nq, Nt+1);
V(:,Nt+1) = P.wT*q;
I = speye(Nq);
for n = Nt:-1:1
    Vn1 = V(:,n+1);
    p = zeros(Nq,1);
    p(2:end-1) = (Vn1(3:end) - Vn1(1:end-2))/(2*dq);
    p(1) = 0;
    p(end) = (Vn1(end) - Vn1(end-1))/dq;
    u = zeros(Nq, K);
    for k = 1:K
        u(:,k) = min(max((p - a(n,k))/P.b(k), 0), P.umax(n,k));
    end
    drift = P.lambda - sum(u, 2);
    A = build_generator(drift, P);
    L = P.wq*q + u*a(n,:).' + 0.5*(u.^2)*P.b(:);
    V(:,n) = (I/P.dt - A) \ (Vn1/P.dt + L);
    U(n,:,:) = reshape(u, [1, Nq, K]);
end
end
