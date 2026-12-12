function S = mfg_solve(P, mode)
if nargin < 2, mode = 'MFG'; end
if ~isfield(P, 'solver'), P.solver = 'clear'; end
tic;
if isfield(P, 'a0') && ~isempty(P.a0)
    a = P.a0;
else
    a = tier_prices(zeros(P.Nt, P.K), P, 'MFG');
end
[U, V] = hjb_backward(a, P);
[M, Ubar] = fpk_forward(U, P);
if strcmpi(mode, 'GRD')
    S = struct('U', U, 'V', V, 'M', M, 'Ubar', Ubar, 'a', a, 'res', 0, 'iters', 1, 'time', toc);
    return;
end
if ~isfield(P, 'adaptive'), P.adaptive = true; end
res = zeros(P.maxIter, 1);
UbarMix = Ubar;
betaCur = P.beta;
it = 0;
for it = 1:P.maxIter
    if P.adaptive && it > 2
        if res(it-1) > 1.2*res(it-2)
            betaCur = max(0.5*betaCur, 0.05);
        elseif res(it-1) < res(it-2)
            betaCur = min(1.1*betaCur, P.beta);
        end
    end
    if P.useFP
        beta = 1/(it + 1);
    else
        beta = betaCur;
    end
    if strcmpi(P.solver, 'classic')
        UbarMix = (1 - beta)*UbarMix + beta*Ubar;
        a = tier_prices(UbarMix, P, mode);
    else
        aNew = clear_prices(V, M, P, mode);
        a = (1 - beta)*a + beta*aNew;
    end
    [U, V] = hjb_backward(a, P);
    UbarOld = Ubar;
    [M, Ubar] = fpk_forward(U, P);
    scale = max(max(abs(Ubar(:))), 1e-9);
    if strcmpi(P.solver, 'classic')
        res(it) = max(abs(Ubar(:) - UbarMix(:)))/scale;
    else
        res(it) = max(abs(Ubar(:) - UbarOld(:)))/(scale*beta);
    end
    if res(it) < P.tol
        break;
    end
end
S = struct('U', U, 'V', V, 'M', M, 'Ubar', Ubar, 'a', a, 'res', res(1:it), 'iters', it, 'time', toc);
end
