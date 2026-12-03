function montrer_detections_v4(session, cellules)
%MONTRER_DETECTIONS_V4  Traces de quelques cellules avec 3 détections
%   (1er déc. 2026, demandé par l'utilisateur) :
%     bleu   findpeaks (ancien pipeline : transient_detection_shot_theta2 sur
%            le ΔF/F d'A108 lissé SG 3/7, seuil 3,09 × bruit, MPD 2)
%     orange CASCADE d'A108 (PA discrets, F0 percentile 10) = Raster d'A108
%     rouge  nouvelle détection (F0 v4 + CASCADE calibré) = Raster de
%            resultats_v4_calibre
%   Traces : ΔF/F A108 (gris) et ΔF/F v4 (noir), même échelle pour toutes
%   les cellules (percentiles 0,1-99,9 de la session, pics coupés marqués
%   d'un triangle), barre d'échelle ; zoom de 60 s à droite.
%   cellules ([] = choix automatique) : 2 membres de l'assemblée la plus
%   biaisée d'A108 (p_minp le plus petit), la cellule qui perd le plus de PA,
%   celle qui en gagne le plus, la plus bruitée, une cellule médiane au hasard.
%   Sortie : resultats_v4_calibre\comparaison_A108\<session>_traces.png
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
dA = fullfile(r, 'resultats_cascade75_mpd6'); dN = fullfile(r, 'resultats_v4_calibre');
sortie = fullfile(dN, 'comparaison_A108');
A = load(fullfile(dA, session, 'pretraitement.mat'), 'DFF0', 'Raster', 'WinRest', 'WinActive', 'bad_frames', ...
    'sampling_rate', 'opts_utilisees');
N = load(fullfile(dN, session, 'pretraitement.mat'), 'DFF0', 'Raster', 'diagnostic');
fs = A.sampling_rate; [nc, nz] = size(A.DFF0); t = (0:nz - 1) / fs;
repos = false(1, nz); repos(A.WinRest) = true;
course = false(1, nz); course(A.WinActive) = true;
ou = A.opts_utilisees;
FP = transient_detection_shot_theta2(sgolayfilt(double(A.DFF0)', 3, ou.SG_window)', ou.MinPeakDistance, ...
    ou.threshold_peak, A.WinRest, A.DFF0, false);
min_repos = sum(repos) / fs / 60;
tx = @(R) sum(R > 0, 2) / min_repos;
tA = tx(A.Raster); tN = tx(N.Raster); tF = tx(FP);
bruit = 100 * median(abs(diff(double(N.DFF0), 1, 2)), 2, 'omitnan') / sqrt(fs);
exclues = [];
if isfield(N.diagnostic, 'roi_exclues_manuelles'), exclues = N.diagnostic.roi_exclues_manuelles; end
videes = find(tA == 0 & tN == 0);
pourquoi = {};
if nargin < 2 || isempty(cellules)
    cellules = []; ok = setdiff(1:nc, [exclues(:); videes(:)]);
    C = load(fullfile(dA, 'analyses', 'consensus_K8-14', session, 'clonal', 'stats_clonales.mat'), 'res_variantes');
    As = load(fullfile(dA, 'analyses', 'consensus_K8-14', session, 'consensus', 'assemblees.mat'), 'assemblyortho');
    T = C.res_variantes{1};
    [~, a] = min(T.p_minp);
    m = As.assemblyortho{T.assemblee(a)};
    m = m(ismember(m, ok)); m = m(randperm(numel(m), min(2, numel(m))));
    cellules = [cellules m(:)']; pourquoi = [pourquoi, repmat({sprintf('membre A108 a%d (p_minp %.3f)', T.assemblee(a), T.p_minp(a))}, 1, numel(m))];
    [~, k] = max((tA(ok) - tN(ok)) .* ~ismember(ok, cellules)'); cellules(end + 1) = ok(k); pourquoi{end + 1} = 'perd le plus de PA';
    [~, k] = max((tN(ok) - tA(ok)) .* ~ismember(ok, cellules)'); cellules(end + 1) = ok(k); pourquoi{end + 1} = 'gagne le plus de PA';
    b = bruit(ok); b(ismember(ok, cellules)) = -Inf; [~, k] = max(b); cellules(end + 1) = ok(k); pourquoi{end + 1} = 'la plus bruitée';
    rng(1); med = ok(abs(tA(ok)' - median(tA(ok))) < 0.2 * median(tA(ok)) & ~ismember(ok, cellules));
    cellules(end + 1) = med(randi(numel(med))); pourquoi{end + 1} = 'cellule ordinaire (taux médian)';
else
    pourquoi = repmat({''}, 1, numel(cellules));
end
xa = double(A.DFF0); xn = double(N.DFF0);
yl = [prctile([xa(:); xn(:)], 0.1), prctile([xa(:); xn(:)], 99.9)];
h = diff(yl); ylf = [yl(1), yl(2) + 0.32 * h];
fig = figure('Visible', 'off', 'Position', [20 20 1800 300 * numel(cellules)]);
tl = tiledlayout(fig, numel(cellules), 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, {sprintf('%s — détections', strrep(erase(session, '_sans_indice'), '_', ' ')), ...
    ['gris = ΔF/F A108 (F0 percentile 10) ; noir = ΔF/F v4 ; traits : bleu = findpeaks (F0 A108), ' ...
    'orange = CASCADE A108, rouge = nouvelle (F0 v4 + CASCADE calibré)'], ...
    sprintf('même échelle pour toutes les cellules (%.2f à %.2f ΔF/F) ; triangles = pics coupés ; orange pâle = course', yl)});
for j = 1:numel(cellules)
    c = cellules(j);
    etq = sprintf('c%d %s| images détectées / min de repos : findpeaks %.1f, CASCADE A108 %.1f, nouvelle %.1f | bruit %.1f', ...
        c, ternaire(isempty(pourquoi{j}), '', ['(' pourquoi{j} ') ']), tF(c), tA(c), tN(c), bruit(c));
    ax = nexttile(tl, [1 2]); dessiner(ax, t, xa(c, :), xn(c, :), FP(c, :), A.Raster(c, :), N.Raster(c, :), course, 1:nz, yl, ylf, j == 1);
    title(ax, etq, 'FontSize', 8.5, 'FontWeight', 'normal'); ylabel(ax, 'ΔF/F');
    d = movsum(double(xor(A.Raster(c, :) > 0, N.Raster(c, :) > 0)), round(60 * fs));
    if max(d) == 0, d = movsum(double(A.Raster(c, :) > 0), round(60 * fs)); end
    [~, k] = max(d); w = max(1, k - round(30 * fs)):min(nz, k + round(30 * fs));
    ax = nexttile(tl); dessiner(ax, t, xa(c, :), xn(c, :), FP(c, :), A.Raster(c, :), N.Raster(c, :), course, w, yl, ylf, false);
    title(ax, 'zoom : 60 s où A108 et la nouvelle détection diffèrent le plus', 'FontSize', 8.5, 'FontWeight', 'normal');
    if j == numel(cellules), xlabel(ax, 'temps (s)'); end
end
f = fullfile(sortie, [erase(session, '_sans_indice') '_traces.png']);
exportgraphics(fig, f, 'Resolution', 100); close(fig);
fprintf('%s\n', f);
end

function dessiner(ax, t, xa, xn, fp, ra, rn, course, w, yl, ylf, barre)
hold(ax, 'on'); h = diff(yl);
cc = bwconncomp(course(w));
for i = 1:cc.NumObjects
    s = w(cc.PixelIdxList{i});
    patch(ax, t(s([1 end end 1])), ylf([1 1 2 2]), [1 0.88 0.65], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
end
plot(ax, t(w), min(xa(w), yl(2)), 'Color', [0.62 0.62 0.62], 'LineWidth', 0.5);
plot(ax, t(w), min(xn(w), yl(2)), 'Color', [0 0 0], 'LineWidth', 0.45);
k = w(xn(w) > yl(2)); plot(ax, t(k), repmat(yl(2), size(k)), 'v', 'Color', [0.8 0 0], 'MarkerSize', 3);
yline(ax, 0, 'b:');
lignes = {fp, [0 0.45 0.9]; ra, [0.95 0.55 0]; rn, [0.85 0 0]};
for l = 1:3
    y = yl(2) + h * (0.07 + 0.08 * (l - 1));
    kk = w(lignes{l, 1}(w) > 0);
    plot(ax, [t(kk); t(kk)], [y - 0.03 * h; y + 0.03 * h] .* ones(1, numel(kk)), '-', 'Color', lignes{l, 2}, 'LineWidth', 1);
end
xlim(ax, t(w([1 end]))); ylim(ax, ylf); box(ax, 'on');
if barre        % barre d'échelle : 1 ΔF/F
    x0 = t(w(end)) - 0.01 * (t(w(end)) - t(w(1)));
    plot(ax, [x0 x0], [yl(1) + 0.1 * h, yl(1) + 0.1 * h + 1], 'k-', 'LineWidth', 2);
    text(ax, x0, yl(1) + 0.1 * h + 0.5, '1 ΔF/F ', 'HorizontalAlignment', 'right', 'FontSize', 8);
end
end

function v = ternaire(c, a, b)
if c, v = a; else, v = b; end
end
