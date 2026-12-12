function out = run_all_methods(P, methods)
if nargin < 2, methods = {'MFG','MFC','DPP','GRD','PROP','LOC'}; end
out = struct();
for i = 1:numel(methods)
    name = upper(methods{i});
    switch name
        case {'MFG','MFC','GRD'}
            S = mfg_solve(P, name);
            U = S.U;
            R = evaluate_policy(U, P);
        case 'DPP'
            best = Inf;
            for nu = P.nuList
                [Ui, ai] = dpp_policy(P, nu);
                Ri = evaluate_policy(Ui, P);
                if Ri.J < best
                    best = Ri.J; U = Ui; R = Ri;
                    S = struct('iters', 0, 'time', 0, 'res', 0, 'nu', nu, 'a', ai);
                end
            end
        case {'PROP','LOC'}
            S = struct('iters', 0, 'time', 0, 'res', 0);
            U = heuristic_policy(P, name);
            R = evaluate_policy(U, P);
        otherwise
            error('run_all_methods: unknown method %s', name);
    end
    out.(name).U = U;
    out.(name).S = S;
    out.(name).R = R;
end
end
