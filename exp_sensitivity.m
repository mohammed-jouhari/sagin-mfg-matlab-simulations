function Res = exp_sensitivity(outDir)
if nargin < 1, outDir = 'results'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
P0 = sagin_params();
sigList = [0.2 0.4 0.6 0.8 1.0];
methS = {'MFG','DPP','GRD','PROP'};
Res.sig = sigList; Res.Jsig = zeros(numel(sigList), numel(methS));
for i = 1:numel(sigList)
    o = run_all_methods(sagin_set(P0, 'sigma', sigList(i)), methS);
    for j = 1:numel(methS), Res.Jsig(i,j) = o.(methS{j}).R.J; end
end
g = Res.Jsig(end,:) - Res.Jsig(1,:);
fprintf('cost growth sigma 0.2 -> 1: MFG %.2f DPP %.2f CA %.2f PS %.2f\n', g);
capList = [0.5 0.6 0.7 0.8 0.9];
methC = {'MFG','DPP','GRD'};
Res.cap = capList; Res.Jcap = zeros(numel(capList), numel(methC));
for i = 1:numel(capList)
    o = run_all_methods(sagin_set(P0, 'capA', capList(i)), methC);
    for j = 1:numel(methC), Res.Jcap(i,j) = o.(methC{j}).R.J; end
    fprintf('c_A = %.1f: gain over CA %.1f%%, over DPP %.1f%%\n', capList(i), ...
        100*(1 - Res.Jcap(i,1)/Res.Jcap(i,3)), 100*(1 - Res.Jcap(i,1)/Res.Jcap(i,2)));
end
q = P0.q;
cases = {'Gaussian (2, 1), nominal', P0;
         'Uniform on [0, Qmax]', sagin_set(P0, 'm0', ones(size(q)));
         'Empty (q = 0)', sagin_set(P0, 'm0', [1; zeros(numel(q)-1, 1)]);
         'Exponential (mean 2)', sagin_set(P0, 'm0', exp(-q/2));
         'w_q x 0.5', sagin_set(P0, 'wq', 0.5*P0.wq);
         'w_q x 2', sagin_set(P0, 'wq', 2*P0.wq);
         'w_T x 0.5', sagin_set(P0, 'wT', 0.5*P0.wT);
         'w_T x 2', sagin_set(P0, 'wT', 2*P0.wT);
         'b_k x 0.5', sagin_set(P0, 'b', 0.5*P0.b);
         'b_k x 2', sagin_set(P0, 'b', 2*P0.b)};
methM = {'MFG','MFC','DPP','GRD','PROP'};
Res.cases = cases(:,1); Res.Jcase = zeros(size(cases,1), numel(methM)); Res.peakCA = zeros(size(cases,1), 1);
for i = 1:size(cases,1)
    o = run_all_methods(cases{i,2}, methM);
    for j = 1:numel(methM), Res.Jcase(i,j) = o.(methM{j}).R.J; end
    Res.peakCA(i) = o.GRD.R.peakRho;
    J = Res.Jcase(i,:);
    fprintf('%-26s MFG %.3f SO %.3f DPP %.3f CA %.3f PS %.3f | gain CA %.1f%% DPP %.1f%% | CA peak %.2f\n', ...
        cases{i,1}, J, 100*(1 - J(1)/J(4)), 100*(1 - J(1)/J(3)), Res.peakCA(i));
end
J = Res.Jcase;
fprintf('ranges: CA %.1f-%.1f%%, PS %.1f-%.1f%%, DPP %.1f-%.1f%%, gap to SO %.1f-%.1f%%\n', ...
    100*min(1 - J(:,1)./J(:,4)), 100*max(1 - J(:,1)./J(:,4)), 100*min(1 - J(:,1)./J(:,5)), 100*max(1 - J(:,1)./J(:,5)), ...
    100*min(1 - J(:,1)./J(:,3)), 100*max(1 - J(:,1)./J(:,3)), 100*min(J(:,1)./J(:,2) - 1), 100*max(J(:,1)./J(:,2) - 1));
save('-v7', fullfile(outDir, 'sensitivity.mat'), 'Res');
end
