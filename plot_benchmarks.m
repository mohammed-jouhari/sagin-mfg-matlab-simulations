function plot_benchmarks(resFile, figDir)
if nargin < 1, resFile = fullfile('results', 'benchmarks.mat'); end
if nargin < 2, figDir = 'figures'; end
if ~exist(figDir, 'dir'), mkdir(figDir); end
L = load(resFile);
Res = L.Res;
x = Res.lambda;
names = {'MFG-OR (proposed)', 'MFG-OR + Pigouvian price', 'Myopic congestion-aware (DPP)', ...
         'Congestion-agnostic', 'Proportional split', 'Local only'};
col = [0.16 0.44 0.80; 0.89 0.40 0.20; 0.46 0.33 0.80; 0.13 0.62 0.47; 0.93 0.65 0.10; 0.90 0.45 0.62];
sty = {'-', '-', ':', '--', '--', '-.'};
mk = {'o', 's', 'p', '^', 'd', 'v'};
data = {Res.J, Res.delay, Res.energy, Res.peak};
ttl = {'(a) Total cost', '(b) Delay per Mbit', '(c) Energy', '(d) Peak congestion'};
yl = {'Average cost per device (c.u.)', 'End-to-end delay (s)', 'Energy cost per device (c.u.)', 'Peak utilization'};
w = 7.16; hgt = 2.4;
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [0 0 w hgt]);
h = zeros(1, 6);
for p = 1:4
    ax = axes('Position', [0.065 + (p-1)*0.245, 0.19, 0.18, 0.56]);
    hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
    for j = 1:6
        if p == 4 && j == 6, continue; end
        h(j) = plot(ax, x, data{p}(:,j), 'LineStyle', sty{j}, 'Marker', mk{j}, 'Color', col(j,:), ...
            'MarkerFaceColor', col(j,:), 'MarkerSize', 3, 'LineWidth', 1);
    end
    if p == 2, set(ax, 'YScale', 'log'); end
    if p == 4, plot(ax, [x(1) x(end)], [1 1], 'k:', 'LineWidth', 1); end
    xlim(ax, [x(1) x(end)]);
    set(ax, 'FontSize', 6);
    title(ax, ttl{p}, 'FontWeight', 'normal', 'FontSize', 7);
    xlabel(ax, 'Arrival rate \lambda (Mbit/s)', 'FontSize', 6);
    ylabel(ax, yl{p}, 'FontSize', 6);
    if p == 1, ax1 = ax; end
end
lg = legend(ax1, h, names, 'Orientation', 'horizontal', 'FontSize', 6);
try
    set(lg, 'NumColumns', 3);
catch
end
set(lg, 'Units', 'normalized', 'Position', [0.2, 0.86, 0.6, 0.12]);
set(f, 'PaperUnits', 'inches', 'PaperSize', [w hgt], 'PaperPosition', [0 0 w hgt]);
print(f, fullfile(figDir, 'fig_benchmarks.pdf'), '-dpdf');
print(f, fullfile(figDir, 'fig_benchmarks.png'), '-dpng', '-r300');
close(f);
end
