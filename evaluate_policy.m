function R = evaluate_policy(U, P)
Nq = P.Nq; Nt = P.Nt; K = P.K;
for k = 1:K
    U(:,:,k) = min(max(U(:,:,k), 0), repmat(P.umax(:,k), 1, Nq));
end
[M, Ubar, drop] = fpk_forward(U, P);
[~, lat, rho] = tier_prices(Ubar, P, 'MFG');
Jq = 0; Je = 0; Jd = 0;
Jt = zeros(Nt, 1);
for n = 1:Nt
    u = reshape(U(n,:,:), [Nq, K]);
    m = M(:,n);
    cq = P.wq*(m.'*P.q);
    ce = (m.'*u)*P.eps(n,:).' + 0.5*(m.'*(u.^2))*P.b(:);
    cd = (m.'*u)*lat(n,:).';
    Jq = Jq + P.dt*cq; Je = Je + P.dt*ce; Jd = Jd + P.dt*cd;
    Jt(n) = cq + ce + cd;
end
JT = P.wT*(M(:,end).'*P.q);
R.J = (Jq + Je + Jd + JT)/P.T;
R.Jq = (Jq + JT)/P.T;
R.Je = Je/P.T;
R.Jd = Jd/P.T;
R.Jt = Jt;
R.meanQ = mean(P.q.'*M(:,1:Nt));
R.delay = R.meanQ/P.lambda;
R.delayE2E = (R.meanQ + R.Jd)/P.lambda;
R.energy = Je/P.T;
R.dropRatio = mean(drop)/P.lambda;
R.Ubar = Ubar;
R.rho = rho;
R.peakRho = max(max(rho(:,2:3)));
R.M = M;
end
