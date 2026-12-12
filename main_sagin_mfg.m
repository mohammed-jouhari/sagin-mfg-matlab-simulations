here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(here);
outDir = fullfile(here, 'results');
figDir = fullfile(here, 'figures');
tStart = tic;
exp_benchmarks(outDir);
exp_convergence(outDir);
exp_finite_n(outDir);
exp_fixed_capacity(outDir);
exp_sensitivity(outDir);
exp_ablation(outDir);
exp_link_profile(outDir);
exp_device_solver(outDir);
plot_benchmarks(fullfile(outDir, 'benchmarks.mat'), figDir);
fprintf('Total run time: %.1f min\n', toc(tStart)/60);
