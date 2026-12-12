function Res = exp_fixed_capacity(outDir)
if nargin < 1, outDir = 'results'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
P0 = sagin_params();
NList = [1000 1500 2000 3000 5000];
N0 = 1000;
meth = {'MFG','MFC','DPP','GRD','LOC'};
Res.N = NList; Res.meth = meth;
Res.J = zeros(numel(NList), numel(meth));
Res.iters = zeros(numel(NList), 1); Res.res = Res.iters; Res.peak = Res.iters;
for i = 1:numel(NList)
    P = sagin_set(P0, 'capShared', P0.cap0(2:3)*N0/NList(i));
    o = run_all_methods(P, meth);
    for j = 1:numel(meth), Res.J(i,j) = o.(meth{j}).R.J; end
    Res.iters(i) = o.MFG.S.iters; Res.res(i) = o.MFG.S.res(end); Res.peak(i) = o.MFG.R.peakRho;
    fprintf('N = %d: MFG %.3f (%d it, r = %.1e, peak %.2f) SO %.3f DPP %.3f CA %.2f LO %.3f\n', NList(i), ...
        Res.J(i,1), Res.iters(i), Res.res(i), Res.peak(i), Res.J(i,2), Res.J(i,3), Res.J(i,4), Res.J(i,5));
end
save('-v7', fullfile(outDir, 'fixed_capacity.mat'), 'Res');
end
