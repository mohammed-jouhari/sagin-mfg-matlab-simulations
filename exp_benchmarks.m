function Res = exp_benchmarks(outDir)
if nargin < 1, outDir = 'results'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
P0 = sagin_params();
meth = {'MFG','MFC','DPP','GRD','PROP','LOC'};
lamList = 0.4:0.1:1.1;
nL = numel(lamList); nM = numel(meth);
Res.lambda = lamList; Res.meth = meth;
Res.J = zeros(nL, nM); Res.delay = Res.J; Res.energy = Res.J; Res.peak = Res.J; Res.drop = Res.J;
Res.nu = zeros(nL, 1); Res.iters = zeros(nL, 1);
for i = 1:nL
    o = run_all_methods(sagin_set(P0, 'lambda', lamList(i)), meth);
    for j = 1:nM
        R = o.(meth{j}).R;
        Res.J(i,j) = R.J; Res.delay(i,j) = R.delayE2E; Res.energy(i,j) = R.energy;
        Res.peak(i,j) = R.peakRho; Res.drop(i,j) = R.dropRatio;
    end
    Res.nu(i) = o.DPP.S.nu;
    Res.iters(i) = o.MFG.S.iters;
    fprintf('lambda = %.1f: MFG %.3f SO %.3f DPP %.3f CA %.3f PS %.3f LO %.3f | nu %.1f | peak MFG %.3f CA %.3f | it %d\n', ...
        lamList(i), Res.J(i,:), Res.nu(i), Res.peak(i,1), Res.peak(i,4), Res.iters(i));
end
gCA = 100*(Res.J(:,4) - Res.J(:,1))./Res.J(:,4);
gPS = 100*(Res.J(:,5) - Res.J(:,1))./Res.J(:,5);
gDPP = 100*(Res.J(:,3) - Res.J(:,1))./Res.J(:,3);
gSO = 100*(Res.J(:,1) - Res.J(:,2))./Res.J(:,2);
i1 = find(abs(lamList - 1) < 1e-9);
fprintf('nominal: gain over CA %.1f%%, PS %.1f%%, DPP %.1f%%; delay MFG %.2f DPP %.2f CA %.2f s; LO drop %.1f%%\n', ...
    gCA(i1), gPS(i1), gDPP(i1), Res.delay(i1,1), Res.delay(i1,3), Res.delay(i1,4), 100*Res.drop(i1,6));
fprintf('range: CA %.1f-%.1f%%, DPP %.1f-%.1f%%, gap to SO <= %.1f%%\n', min(gCA), max(gCA), min(gDPP), max(gDPP), max(gSO));
fprintf('lambda = 1.1: gain over CA %.1f%%, CA peak %.2f, MFG peak %.3f, MFG drop %.1e\n', gCA(end), Res.peak(end,4), Res.peak(end,1), Res.drop(end,1));
Res.gCA = gCA; Res.gPS = gPS; Res.gDPP = gDPP; Res.gSO = gSO;
save('-v7', fullfile(outDir, 'benchmarks.mat'), 'Res');
end
