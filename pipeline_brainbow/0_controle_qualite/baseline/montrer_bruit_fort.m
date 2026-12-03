function montrer_bruit_fort(seuil, n_max)
%MONTRER_BRUIT_FORT  Cellules d'A108 au bruit CASCADE le plus fort, sur les
%   34 sessions (1er déc. 2026, demandé par l'utilisateur).
%   Bruit CASCADE = médiane(|diff ΔF/F|) / √fs × 100 (ΔF/F = DFF0 d'A108).
%   Trace les cellules au-dessus de seuil (défaut 15), complétées par les
%   plus bruitées jusqu'à n_max (défaut 8).
%   Par cellule : F corrigé avec F0 A108 (bleu) et F0 v4 (rouge), axe de F
%   coupé au p99,9 ; ΔF/F A108 (axe -1 à 5) avec ses images avec PA (Raster).
%   Sorties : nocues\diagnostic_cascade\bruit_toutes_sessions.csv,
%   bruit_fort.png
if nargin < 1 || isempty(seuil), seuil = 15; end
if nargin < 2 || isempty(n_max), n_max = 8; end
racine = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
sortie = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\diagnostic_cascade';
addpath(fileparts(mfilename('fullpath')));
d = dir(racine); s = {d([d.isdir]).name}; s = s(endsWith(s, '_sans_indice'));
T = table();
for i = 1:numel(s)
    P = load(fullfile(racine, s{i}, 'pretraitement.mat'), 'DFF0', 'Fzero', 'Raster', 'WinRest', 'sampling_rate');
    X = double(P.DFF0); fs = P.sampling_rate;
    b = median(abs(diff(X, 1, 2)), 2, 'omitnan') / sqrt(fs) * 100;
    T = [T; table(repmat(s(i), size(X, 1), 1), (1:size(X, 1))', b, median(double(P.Fzero), 2), ...
        sum(P.Raster > 0, 2) / (numel(P.WinRest) / fs / 60), ...
        'VariableNames', {'session', 'cellule', 'bruit_cascade', 'F0_mediane', 'images_PA_min'})]; %#ok<AGROW>
end
writetable(T, fullfile(sortie, 'bruit_toutes_sessions.csv'));
fprintf('%d ROI, %d sessions\n', height(T), numel(s));
for q = [15 10 8 6], fprintf('bruit > %g : %d ROI\n', q, sum(T.bruit_cascade > q)); end
fprintf('Spearman bruit / F0 médiane : %.2f\n', corr(T.bruit_cascade, T.F0_mediane, 'type', 'Spearman'));
[~, o] = sort(T.bruit_cascade, 'descend');
o = o(1:max(n_max, sum(T.bruit_cascade > seuil)));
G = T(o, :);
disp(G);

fig = figure('Visible', 'off', 'Position', [20 20 1800 220 * 2 * height(G)]);
tl = tiledlayout(fig, 2 * height(G), 1, 'TileSpacing', 'tight', 'Padding', 'compact');
title(tl, {sprintf('Les %d ROI au bruit CASCADE le plus fort (34 sessions A108)', height(G)), ...
    'pour chaque ROI : F corrigé avec F0 A108 (bleu) et F0 v4 (rouge), axe coupé au p99,9 ; ΔF/F A108 (axe -1 à 5), traits rouges = images avec PA'});
for j = 1:height(G)
    P = load(fullfile(racine, G.session{j}, 'pretraitement.mat'), 'DFF0', 'Fzero', 'Raster', 'WinRest', 'WinActive', 'sampling_rate');
    c = G.cellule(j); fs = P.sampling_rate; nz = size(P.DFF0, 2); t = (0:nz - 1) / fs;
    repos = false(1, nz); repos(P.WinRest) = true;
    course = false(1, nz); course(P.WinActive) = true;
    x = double(P.DFF0(c, :)); F = double(P.Fzero(c, :)) .* (1 + x);
    F0v = baseline_repos_iteratif(F, repos, fs);
    nom = sprintf('%s c%d | bruit %.1f | F0 médiane %.0f | %.1f images avec PA / min de repos', ...
        strrep(erase(G.session{j}, '_sans_indice'), '_', ' '), c, G.bruit_cascade(j), G.F0_mediane(j), G.images_PA_min(j));
    ax = nexttile(tl); yl = [min(0, prctile(F, 0.1)), prctile(F, 99.9)];
    fond(ax, t, course, yl);
    plot(ax, t, F, 'Color', [0.35 0.35 0.35], 'LineWidth', 0.4);
    plot(ax, t, double(P.Fzero(c, :)), 'b', 'LineWidth', 1.2); plot(ax, t, F0v, 'r', 'LineWidth', 1.2);
    ylim(ax, yl); title(ax, nom, 'FontSize', 9, 'FontWeight', 'normal'); ylabel(ax, 'F');
    ax = nexttile(tl); fond(ax, t, course, [-1 5]);
    plot(ax, t, x, 'Color', [0.35 0.35 0.35], 'LineWidth', 0.4); yline(ax, 0, 'b:');
    kk = find(P.Raster(c, :) > 0);
    plot(ax, [t(kk); t(kk)], [4.6; 4.9] .* ones(1, numel(kk)), 'r-');
    ylim(ax, [-1 5]); ylabel(ax, 'ΔF/F');
    if j == height(G), xlabel(ax, 'temps (s)'); end
end
f = fullfile(sortie, 'bruit_fort.png');
exportgraphics(fig, f, 'Resolution', 100); close(fig);
fprintf('%s\n', f);
end

function fond(ax, t, course, yl)
hold(ax, 'on');
cc = bwconncomp(course);
for i = 1:cc.NumObjects
    s = cc.PixelIdxList{i};
    patch(ax, t(s([1 end end 1])), yl([1 1 2 2]), [1 0.85 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
end
xlim(ax, t([1 end])); box(ax, 'on');
end
