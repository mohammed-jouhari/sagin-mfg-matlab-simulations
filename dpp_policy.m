function [U, a] = dpp_policy(P, nu)
Nq = P.Nq; Nt = P.Nt; K = P.K;
U = zeros(Nt, Nq, K);
a = zeros(Nt, K);
I = speye(Nq);
r0 = P.rho_max;
fin = ~isinf(P.cap0);
PG = repmat(nu*P.q, 1, K);
B = repmat(P.b, Nq, 1);
m = P.m0;
for n = 1:Nt
    UM = repmat(P.umax(n,:), Nq, 1);
    c = max(P.cap(n,:), 1e-9);
    base = P.eps(n,:) + P.tau(n,:);
    aLo = base + P.s;
    aHi = max(aLo, max(PG(:)) + 1e-6);
    for it = 1:P.nBisect
        aMid = 0.5*(aLo + aHi);
        u = min(max((PG - repmat(aMid, Nq, 1))./B, 0), UM);
        r = zeros(1, K);
        r(fin) = (m.'*u(:,fin))./c(fin);
        D = P.s./(1 - min(r, r0));
        hi = r > r0;
        D(hi) = P.s(hi)/(1 - r0) + P.s(hi)/(1 - r0)^2.*(r(hi) - r0);
        pos = aMid - (base + D) > 0;
        aHi(pos) = aMid(pos);
        aLo(~pos) = aMid(~pos);
    end
    a(n,:) = 0.5*(aLo + aHi);
    u = min(max((PG - repmat(a(n,:), Nq, 1))./B, 0), UM);
    U(n,:,:) = reshape(u, [1, Nq, K]);
    A = build_generator(P.lambda - sum(u, 2), P);
    m = (I - P.dt*A.') \ m;
    m = max(m, 0);
    m = m/sum(m);
end
end
