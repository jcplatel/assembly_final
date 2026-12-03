function test_leo_3_cascade_une_roi(roi, dossier)
%TEST_LEO_3_CASCADE_UNE_ROI  (30 nov. 2026, demandé par l'utilisateur)
%   Une ROI de Léo sur tout le film, trois inférences CASCADE sur la même
%   trace : GC8m 7,5 Hz 100 ms (F0 percentile 10), GC8 7,5 Hz 200 ms (F0
%   percentile 10), GC8 7,5 Hz 200 ms (F0 = médiane glissante de F, 30 s).
%   Relit les caches de test_leo_rasters_cascade_findpeaks (à lancer avant).
%   roi = numéro suite2p (depuis 0). Écrit roi_choisies\film_entier_roi<roi>_3_cascade.png
if nargin < 2 || isempty(dossier), dossier = 'D:\leo\08-04-2026'; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '1_fonctionnel'));
sortie = fullfile(dossier, 'comparaison_cascade_findpeaks');
S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1);
i = find(garde - 1 == roi, 1);
if isempty(i), error('ROI %d pas iscell', roi); end
F = double(S.F(garde, :));
[DFF0, F0p] = baseline_calculation_glissante2(F, [], fs);   % toutes les cellules : même DFF0 que les caches
f = F(i, :); T = numel(f);
F0m = movmedian(f, round(30 * fs));
x = DFF0(i, :);
Tr = sgolayfilt(DFF0', 3, 7)';
pics = transient_detection_shot_theta2(Tr(i, :), 2, 3.09, 1:T, DFF0(i, :));

cfg = { ...
  'GC8m 7.5 Hz 100 ms, F0 10th pct', sortie, 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise', [0.93 0.69 0.13]; ...
  'GC8 7.5 Hz 200 ms, F0 10th pct', sortie, 'GC8_EXC_7.5Hz_smoothing200ms_high_noise', [0.85 0.33 0.10]; ...
  'GC8 7.5 Hz 200 ms, F0 median 30 s', fullfile(sortie, 'cache_F0mediane30'), 'GC8_EXC_7.5Hz_smoothing200ms_high_noise', [0.10 0.45 0.80]};
t0 = (0:T - 1) / fs; t_r = 0:1 / 7.5:t0(end);
io = min(T, round(t_r * fs) + 1);
M = sparse(1:numel(io), io, 1, numel(io), T);
npa = cell(1, 3); sp = cell(1, 3);
for m = 1:3
    C = load(fullfile(cfg{m, 2}, ['cascade_discrets_' cfg{m, 3} '_7.5Hz.mat']), 'n_pa');
    P = load(fullfile(cfg{m, 2}, ['cascade_' cfg{m, 3} '_7.5Hz.mat']), 'spike_prob');
    npa{m} = full(double(C.n_pa(i, :)) * M);
    p = double(P.spike_prob(i, :)); p(isnan(p)) = 0; sp{m} = p;
end
mins = T / fs / 60;

fig = figure('Color', 'w', 'Position', [20 50 3200 1500], 'Visible', 'off');
tl = tiledlayout(fig, 9, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
% F et les deux F0
ax0 = nexttile(tl, [2 1]); hold(ax0, 'on');
plot(ax0, t0, f, 'Color', [0.35 0.35 0.35], 'LineWidth', 0.4);
plot(ax0, t0, F0p(i, :), 'r-', 'LineWidth', 2);
plot(ax0, t0, F0m, 'Color', [0.10 0.45 0.80], 'LineWidth', 1.5);
legend(ax0, {'F (raw)', 'F0 10th percentile 120 s (pipeline)', 'F0 running median 30 s'}, ...
    'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 10);
ylabel(ax0, 'F (a.u.)'); ax0.XTickLabel = {}; ax0.FontSize = 9; box(ax0, 'off');
% trace + lignes de traits
ax = nexttile(tl, [4 1]); hold(ax, 'on');
nl = 4;
tr = (x - min(x)) / (max(x) - min(x));
plot(ax, t0, nl + 0.2 + 4 * tr, 'k-', 'LineWidth', 0.5);
lignes = [{double(pics)}, npa];
cols = [0.3 0.3 0.3; vertcat(cfg{:, 4})];
etiq = {sprintf('peaks (original)  %.1f/min', sum(pics) / mins)};
for m = 1:3
    etiq{end + 1} = sprintf('%s  %.1f frames/min', cfg{m, 1}, sum(npa{m} > 0) / mins); %#ok<AGROW>
end
for r = 1:nl
    y0 = nl - r; n = lignes{r}; j = find(n > 0); h = min(0.9, 0.25 * n(j));
    X = [t0(j); t0(j); nan(1, numel(j))];
    Y = [repmat(y0 + 0.05, 1, numel(j)); y0 + 0.05 + h; nan(1, numel(j))];
    plot(ax, X(:), Y(:), '-', 'Color', cols(r, :), 'LineWidth', 1.2);
    plot(ax, t0([1 end]), [y0 y0], ':', 'Color', [0.85 0.85 0.85]);
end
ax.YLim = [-0.1 nl + 4.4]; ax.YTick = (0:nl - 1) + 0.3; ax.YTickLabel = flip(etiq);
ax.XTickLabel = {}; ax.FontSize = 9; box(ax, 'off');
% probabilités
axp = gobjects(1, 3);
for m = 1:3
    axp(m) = nexttile(tl);
    area(axp(m), t_r, sp{m}, 'FaceColor', cols(m + 1, :), 'FaceAlpha', 0.5, 'EdgeColor', cols(m + 1, :));
    ylim(axp(m), [0 1.3]); ylabel(axp(m), {'spike prob.', cfg{m, 1}}, 'FontSize', 8);
    axp(m).FontSize = 8; box(axp(m), 'off');
    if m < 3, axp(m).XTickLabel = {}; else, xlabel(axp(m), 'Time (s)'); end
end
linkaxes([ax0 ax axp], 'x'); xlim(ax0, [0 t0(end)]);
title(tl, sprintf('Leo 08-04-2026 - ROI %d - whole movie (%.1f min): 3 CASCADE inferences on the same trace (dF/F shown with the pipeline F0). Tick height = number of spikes', ...
    roi, mins), 'FontSize', 12);
exportgraphics(fig, fullfile(sortie, 'roi_choisies', sprintf('film_entier_roi%03d_3_cascade.png', roi)), 'Resolution', 130);
close(fig);
end
