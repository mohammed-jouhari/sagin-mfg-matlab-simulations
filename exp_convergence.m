function Res = exp_convergence(outDir)
if nargin < 1, outDir = 'results'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
P0 = sagin_params();
S0 = mfg_solve(P0, 'MFG');
R0 = evaluate_policy(S0.U, P0);
Res.itAdaptive = S0.iters;
P = P0; P.adaptive = false; P.beta = 1; P.tol = 1e-7;
S = mfg_solve(P, 'MFG');
Res.resClear = S.res;
fprintf('price clearing, fixed beta = 1: residual %.1e at i = %d\n', S.res(end), S.iters);
for b = [0.1 0.3]
    P = P0; P.solver = 'classic'; P.adaptive = false; P.beta = b; P.maxIter = 80; P.tol = 0;
    S = mfg_solve(P, 'MFG');
    Res.(sprintf('resDamp%02d', round(10*b))) = S.res;
    fprintf('load damping, beta = %.1f: r_80 = %.3f, i = 31-80: %.3f-%.3f\n', b, S.res(end), min(S.res(31:80)), max(S.res(31:80)));
end
Sg = mfg_solve(P0, 'GRD');
Ucap = P0.cap; Ucap(:,1) = 0;
a0 = {tier_prices(zeros(P0.Nt, P0.K), P0, 'MFG'), tier_prices(Ucap, P0, 'MFG'), ...
      tier_prices(2*Ucap, P0, 'MFG'), tier_prices(Sg.Ubar, P0, 'MFG'), ...
      3*tier_prices(zeros(P0.Nt, P0.K), P0, 'MFG')};
dA = 0; dJ = 0;
for i = 2:numel(a0)
    P = P0; P.a0 = a0{i};
    S = mfg_solve(P, 'MFG');
    R = evaluate_policy(S.U, P0);
    dA = max(dA, max(abs(S.a(:) - S0.a(:))));
    dJ = max(dJ, abs(R.J - R0.J));
    fprintf('initial price path %d: %d iterations, max price difference %.1e, cost difference %.1e\n', i, S.iters, max(abs(S.a(:) - S0.a(:))), abs(R.J - R0.J));
end
Res.dA = dA; Res.dJ = dJ;
Sso = mfg_solve(P0, 'MFC');
for v = 1:2
    if v == 1, V = S0.V; M = S0.M; nm = 'MFG'; else, V = Sso.V; M = Sso.M; nm = 'SO'; end
    Pg = zeros(P0.Nq, P0.Nt);
    Vn1 = V(:, 2:end);
    Pg(2:end-1,:) = (Vn1(3:end,:) - Vn1(1:end-2,:))/(2*P0.dq);
    Pg(end,:) = (Vn1(end,:) - Vn1(end-1,:))/P0.dq;
    dP = diff(Pg, 1, 1);
    qFirst = P0.Qmax;
    massAbove = 0;
    for n = 1:P0.Nt
        j = find(dP(:,n) < -1e-12, 1);
        if ~isempty(j)
            qFirst = min(qFirst, P0.q(j+1));
            massAbove = max(massAbove, sum(M(j+1:end, n)));
        end
    end
    fprintf('%s: p nondecreasing for q < %.2f Mbit, largest decrease %.2f per step, max p %.2f, mass above %.1e\n', ...
        nm, qFirst, max(0, -min(dP(:))), max(Pg(:)), massAbove);
    Res.(['mono' nm]) = [qFirst, max(0, -min(dP(:))), max(Pg(:)), massAbove];
end
save('-v7', fullfile(outDir, 'convergence.mat'), 'Res');
end
