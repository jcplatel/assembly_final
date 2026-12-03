function R = creux_nouveau_suite2p(session_brute, sous_dossier, session_v4, fichier_png)
%CREUX_NOUVEAU_SUITE2P  ΔF/F médian en course de chaque cellule : ancien
%   suite2p (ΔF/F v4 de resultats_v4_calibre) contre suite2p refait avec
%   recalage (F du nouveau data_recording, même F0 v4 calculée ici, mêmes
%   périodes de repos / course et mêmes bad frames que l'analyse v4).
%   3 déc. 2026, demandé par l'utilisateur. Lecture seule.
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
V = load(fullfile(r, 'resultats_v4_calibre', session_v4, 'pretraitement.mat'), 'DFF0', 'WinRest', 'WinActive', 'bad_frames', 'sampling_rate');
nz = size(V.DFF0, 2); fs = V.sampling_rate;
repos = false(1, nz); repos(V.WinRest) = true;
course = false(1, nz); course(V.WinActive) = true; course = course & ~logical(V.bad_frames(:)');
D = load(fullfile(session_brute, sous_dossier, 'data_recording.mat')); F = D.data_recording.F;
F0 = baseline_repos_iteratif(F, repos, fs);
dff = F ./ F0 - 1;
c_old = median(double(V.DFF0(:, course)), 2, 'omitnan');
c_new = median(dff(:, course), 2, 'omitnan');
S = load(fullfile(session_brute, sous_dossier, 'Fall.mat'), 'stat', 'iscell', 'ops');
ic = find(S.iscell(:, 1) == 1); y = zeros(numel(ic), 1); x = y;
for k = 1:numel(ic), y(k) = median(double(S.stat{ic(k)}.ypix)); x(k) = median(double(S.stat{ic(k)}.xpix)); end
seuils = [-0.25 -0.4];
R = struct('n_old', numel(c_old), 'n_new', numel(c_new), ...
    'old_sous', arrayfun(@(s) sum(c_old < s), seuils), 'new_sous', arrayfun(@(s) sum(c_new < s), seuils), ...
    'min_old', min(c_old), 'min_new', min(c_new));
fig = figure('Visible', 'off', 'Position', [40 40 1400 480]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
title(tl, sprintf('%s : ΔF/F médian en course (hors bad frames), ancien contre nouveau suite2p', strrep(erase(session_v4, '_sans_indice'), '_', ' ')));
ax = nexttile(tl); hold(ax, 'on');
ed = -1:0.05:0.6;
histogram(ax, c_old, ed, 'FaceColor', [0.6 0.6 0.6]); histogram(ax, c_new, ed, 'FaceColor', [0.2 0.5 0.9], 'FaceAlpha', 0.6);
set(ax, 'YScale', 'log'); xlabel(ax, 'ΔF/F médian en course'); ylabel(ax, 'cellules');
legend(ax, {sprintf('ancien (%d)', numel(c_old)), sprintf('nouveau (%d)', numel(c_new))}); xline(ax, -0.25, 'r:');
ax = nexttile(tl);
scatter(ax, x, y, 14, c_new, 'filled'); axis(ax, 'ij', 'image'); xlim(ax, [0 S.ops.Lx]); ylim(ax, [0 S.ops.Ly]);
colormap(ax, flipud(parula)); clim(ax, [-0.8 0.2]); colorbar(ax); box(ax, 'on');
yr = double(S.ops.yrange); xr = double(S.ops.xrange);
rectangle(ax, 'Position', [xr(1) yr(1) diff(xr) diff(yr)], 'EdgeColor', 'r', 'LineStyle', '--');
title(ax, 'nouveau : position (couleur = creux) ; tirets = champ rogné');
ax = nexttile(tl);
[~, o] = sort(c_new); k = o(1);
t = (0:nz - 1) / fs; hold(ax, 'on');
w = t >= 594 & t <= 674;
plot(ax, t(w), dff(k, w), 'k'); ylabel(ax, 'ΔF/F'); xlabel(ax, 'temps (s)'); xlim(ax, [594 674]);
cc = bwconncomp(course(w)); tw = t(w);
for i = 1:cc.NumObjects, s = cc.PixelIdxList{i}; xregion(ax, tw(s(1)), tw(s(end)), 'FaceColor', [1 0.85 0.6]); end
title(ax, sprintf('cellule du nouveau la plus creusée (c%d, %.2f), 594-674 s', k, c_new(k)));
exportgraphics(fig, fichier_png, 'Resolution', 100); close(fig);
fprintf('%s : cellules sous -0,25 / -0,4 : ancien %d / %d (sur %d), nouveau %d / %d (sur %d) ; min %.2f -> %.2f\n', ...
    erase(session_v4, '_sans_indice'), R.old_sous, R.n_old, R.new_sous, R.n_new, R.min_old, R.min_new);
end
