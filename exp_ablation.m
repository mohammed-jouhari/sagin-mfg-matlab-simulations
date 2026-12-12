function Res = exp_ablation(outDir)
if nargin < 1, outDir = 'results'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
P0 = sagin_params();
o = run_all_methods(P0, {'MFG','GRD','LOC'});
J0 = o.MFG.R.J; JLO = o.LOC.R.J;
names = {'Without congestion awareness (CA)', 'Without satellite tier', 'Without aerial tier', 'Without link profile (mean eta)'};
Res.names = names; Res.J = zeros(4, 1); Res.iters = zeros(4, 1); Res.res = NaN(4, 1);
Res.J(1) = o.GRD.R.J;
en = {[1 1 0], [1 0 1]};
for v = 1:2
    S = mfg_solve(sagin_set(P0, 'enable', en{v}), 'MFG');
    R = evaluate_policy(S.U, sagin_set(P0, 'enable', en{v}));
    Res.J(v+1) = R.J; Res.iters(v+1) = S.iters; Res.res(v+1) = S.res(end);
end
S = mfg_solve(sagin_set(P0, 'linkMean', true), 'MFG');
Res.J(4) = evaluate_policy(S.U, P0).J;
for v = 1:4
    fprintf('%-34s %.3f c.u. (%+.1f%%)', names{v}, Res.J(v), 100*(Res.J(v)/J0 - 1));
    if ~isnan(Res.res(v)), fprintf(', %d iterations, residual %.2e', Res.iters(v), Res.res(v)); end
    fprintf('\n');
end
fprintf('tier-removal variants below the LO cost %.3f: %d\n', JLO, all(Res.J(2:3) < JLO));
P360 = sagin_set(P0, 'Bw', 360e3);
J360 = evaluate_policy(mfg_solve(P360, 'MFG').U, P360).J;
J360m = evaluate_policy(mfg_solve(sagin_set(P360, 'linkMean', true), 'MFG').U, P360).J;
fprintf('mean link profile with B = 360 kHz: %+.2f%%\n', 100*(J360m/J360 - 1));
Res.J0 = J0; Res.JLO = JLO; Res.inc360 = 100*(J360m/J360 - 1);
save('-v7', fullfile(outDir, 'ablation.mat'), 'Res');
end
