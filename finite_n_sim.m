function out = finite_n_sim(U, P, N, nRuns, UbarMF, seed)
if nargin < 6, seed = 1; end
rng(seed);
Nq = P.Nq; Nt = P.Nt; K = P.K; dq = P.dq;
nSub = 4;
h = P.dt/nSub;
r0 = P.rho_max;
fin = ~isinf(P.cap0);
cdf = cumsum(P.m0(:));
out.J = zeros(nRuns, 1);
out.err = zeros(nRuns, 1);
out.drop = zeros(nRuns, 1);
out.a = zeros(Nt, K);
for r = 1:nRuns
    xi = rand(N, 1);
    [~, idx0] = max(repmat(cdf.', N, 1) >= repmat(xi, 1, Nq), [], 2);
    q = P.q(idx0) + (rand(N,1) - 0.5)*dq;
    q = min(max(q, 0), P.Qmax);
    cost = zeros(N, 1);
    dropped = 0;
    UbarN = zeros(Nt, K);
    for n = 1:Nt
        Un = reshape(U(n,:,:), [Nq, K]);
        UM = repmat(P.umax(n,:), N, 1);
        c = max(P.cap(n,:), 1e-9);
        base = P.eps(n,:) + P.tau(n,:);
        for s = 1:nSub
            pos = q/dq;
            j = min(floor(pos) + 1, Nq - 1);
            w = repmat(pos - (j - 1), 1, K);
            u = min(max((1 - w).*Un(j,:) + w.*Un(j+1,:), 0), UM);
            ub = mean(u, 1);
            UbarN(n,:) = UbarN(n,:) + ub/nSub;
            rho = zeros(1, K);
            rho(fin) = ub(fin)./c(fin);
            D = P.s./(1 - min(rho, r0));
            hi = rho > r0;
            D(hi) = P.s(hi)/(1 - r0) + P.s(hi)/(1 - r0)^2.*(rho(hi) - r0);
            price = base + D;
            out.a(n,:) = out.a(n,:) + price/(nSub*nRuns);
            cost = cost + h*(P.wq*q + u*price.' + 0.5*(u.^2)*P.b(:));
            q = q + (P.lambda - sum(u, 2))*h + P.sigma*sqrt(h)*randn(N, 1);
            over = q > P.Qmax;
            dropped = dropped + sum(q(over) - P.Qmax);
            q = min(abs(q), P.Qmax);
        end
    end
    cost = cost + P.wT*q;
    out.J(r) = mean(cost)/P.T;
    out.drop(r) = dropped/(N*P.T*P.lambda);
    if ~isempty(UbarMF)
        out.err(r) = mean(sum(abs(UbarN - UbarMF), 2));
    end
end
out.Ubar = UbarN;
end
