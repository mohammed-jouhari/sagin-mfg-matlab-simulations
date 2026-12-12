function Res = exp_finite_n(outDir)
if nargin < 1, outDir = 'results'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
P0 = sagin_params();
meth = {'MFG','MFC','DPP','GRD','PROP','LOC'};
base = run_all_methods(P0, meth);
NList = [20 100 500 1000 5000];
% seed of each N = 100 + its index in this list (same seeds as the results of the letter)
NSeed = [20 50 100 200 500 1000 2000 5000];
nRuns = 10;
tq = 2.262;
Res.N = NList; Res.meth = meth;
Res.JMF = zeros(1, numel(meth));
Res.Jmean = NaN(numel(NList), numel(meth)); Res.Jci = Res.Jmean; Res.err = Res.Jmean;
Res.delta = NaN(numel(NList), 1);
for j = 1:numel(meth)
    b = base.(meth{j});
    Res.JMF(j) = b.R.J;
    for i = 1:numel(NList)
        if NList(i) < 100 && j > 1, continue; end
        o = finite_n_sim(b.U, P0, NList(i), nRuns, b.R.Ubar, 100 + find(NSeed == NList(i)));
        Res.Jmean(i,j) = mean(o.J);
        Res.Jci(i,j) = tq*std(o.J)/sqrt(nRuns);
        Res.err(i,j) = mean(o.err);
        if j == 1 && NList(i) >= 100
            Res.delta(i) = nash_gap(b.U, o.a, P0);
        end
        fprintf('%-4s N = %4d: J = %.4f +- %.4f (mean field %.4f, %.2f%%), e_load = %.4f\n', meth{j}, NList(i), ...
            Res.Jmean(i,j), Res.Jci(i,j), b.R.J, 100*abs(Res.Jmean(i,j) - b.R.J)/b.R.J, Res.err(i,j));
    end
end
Res.deltaMF = nash_gap(base.MFG.U, base.MFG.S.a, P0);
fprintf('delta_N: '); fprintf('%.1e ', Res.delta(2:end)); fprintf('(mean-field prices %.1e)\n', Res.deltaMF);
dev = 100*abs(Res.Jmean(2:end,:) - repmat(Res.JMF, numel(NList)-1, 1))./repmat(Res.JMF, numel(NList)-1, 1);
devMax = max(dev, [], 1);
fprintf('largest deviation from the mean field:');
for j = 1:numel(meth)
    fprintf(' %s %.1f%%', meth{j}, devMax(j));
end
fprintf('\n');
Res.devMax = devMax;
save('-v7', fullfile(outDir, 'finite_n.mat'), 'Res');
end
