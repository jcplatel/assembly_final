function montrer_traces_brutes(session, cellules, nom)
%MONTRER_TRACES_BRUTES  Pour quelques cellules : F brut (suite2p,
%   data_recording.F, lu sans rien écrire), F corrigé d'A108 (après
%   motion_correction_substraction2 : F = Fzero·(1 + DFF0)) avec la F0 A108
%   et la F0 v4, puis ΔF/F A108 et ΔF/F v4 avec les PA discrets de CASCADE.
%   1er déc. 2026, demandé par l'utilisateur. Nécessite
%   comparer_detection_f0 (detections.mat des deux F0).
%   Sortie : nocues\comparaison_detection_f0\<nom>.png
racine_A108 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
sortie = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\comparaison_detection_f0';
ici = fileparts(mfilename('fullpath'));
addpath(ici, fullfile(ici, '..', '..'), fullfile(ici, '..', '..', '1_fonctionnel'));

cfg = config_brainbow();
q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data'}, q.VariableNames), 'char');
T = readtable(cfg.fichier_sessions, q);
cle = strcat(T.id_animal, '_', T.id_session, '_', T.id_champ, '_', T.id_condition);
i = find(strcmp(cle, session));
assert(numel(i) == 1, 'session %s introuvable dans la table', session);
Rd = load(T.fichier_data{i}, 'data_recording');
Fbrut = double(Rd.data_recording.F);

P = load(fullfile(racine_A108, session, 'pretraitement.mat'), 'DFF0', 'Fzero', 'WinRest', 'WinActive', ...
    'bad_frames', 'sampling_rate');
assert(isequal(size(Fbrut), size(P.DFF0)), 'F brut %s et DFF0 %s de tailles différentes', ...
    mat2str(size(Fbrut)), mat2str(size(P.DFF0)));
fs = P.sampling_rate; nz = size(P.DFF0, 2); t = (0:nz - 1) / fs;
repos = false(1, nz); repos(P.WinRest) = true;
course = false(1, nz); course(P.WinActive) = true;
bad = false(1, nz); bad(P.bad_frames) = true;
D = cell(1, 2); f0s = {'A108', 'v4'};
for k = 1:2, D{k} = load(fullfile(sortie, session, ['f0_' f0s{k}], 'detections.mat'), 'R', 'DFF'); end
min_repos = sum(repos) / fs / 60;

fig = figure('Visible', 'off', 'Position', [20 20 1800 260 * 3 * numel(cellules)]);
tl = tiledlayout(fig, 3 * numel(cellules), 1, 'TileSpacing', 'tight', 'Padding', 'compact');
title(tl, {strrep(erase(session, '_sans_indice'), '_', ' '), ['pour chaque cellule : 1) F brut de suite2p ; ' ...
    '2) F corrigé A108 (correction de mouvement) avec F0 A108 (bleu) et F0 v4 (rouge) ; ' ...
    '3) ΔF/F A108 (gris) et ΔF/F v4 (noir), PA discrets au-dessus (foncé : A108, clair : v4)'], ...
    'orange pâle = course ; violet = bad frames'});
for j = 1:numel(cellules)
    c = cellules(j);
    Fc = double(P.Fzero(c, :)) .* (1 + double(P.DFF0(c, :)));
    F0v = Fc ./ (1 + double(D{2}.DFF(c, :)));            % F0 v4 retrouvée depuis son ΔF/F
    ax = nexttile(tl); fond(ax, t, course, bad, Fbrut(c, :));
    plot(ax, t, Fbrut(c, :), 'Color', [0.3 0.3 0.3], 'LineWidth', 0.5);
    title(ax, sprintf('c%d — F brut (suite2p)', c), 'FontSize', 9, 'FontWeight', 'normal'); ylabel(ax, 'F');
    ax = nexttile(tl); fond(ax, t, course, bad, Fc);
    plot(ax, t, Fc, 'Color', [0.45 0.45 0.45], 'LineWidth', 0.5);
    plot(ax, t, double(P.Fzero(c, :)), 'b', 'LineWidth', 1.3);
    plot(ax, t, F0v, 'r', 'LineWidth', 1.3);
    title(ax, sprintf('c%d — F corrigé A108, F0 A108 (bleu), F0 v4 (rouge)', c), 'FontSize', 9, 'FontWeight', 'normal');
    ylabel(ax, 'F');
    ax = nexttile(tl);
    xa = double(D{1}.DFF(c, :)); xv = double(D{2}.DFF(c, :));
    fond(ax, t, course, bad, [xa xv]);
    plot(ax, t, xa, 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
    plot(ax, t, xv, 'k', 'LineWidth', 0.4);
    yline(ax, 0, 'b:');
    yl = ylim(ax); h = diff(yl); ylim(ax, [yl(1), yl(2) + 0.25 * h]);
    for k = 1:2
        kk = find(D{k}.R.discrets(c, :) > 0);
        y = yl(2) + h * (0.06 + 0.1 * (2 - k));
        col = [0.85 0 0]; if k == 2, col = [1 0.55 0.55]; end
        plot(ax, [t(kk); t(kk)], [y - 0.03 * h; y + 0.03 * h] .* ones(1, numel(kk)), '-', 'Color', col);
    end
    title(ax, sprintf('c%d — ΔF/F A108 (gris) et v4 (noir) ; PA discrets / min de repos : A108 %.1f, v4 %.1f', c, ...
        sum(D{1}.R.discrets(c, :) > 0) / min_repos, sum(D{2}.R.discrets(c, :) > 0) / min_repos), ...
        'FontSize', 9, 'FontWeight', 'normal');
    ylabel(ax, 'ΔF/F');
    if j == numel(cellules), xlabel(ax, 'temps (s)'); end
end
f = fullfile(sortie, [nom '.png']);
exportgraphics(fig, f, 'Resolution', 100); close(fig);
fprintf('%s\n', f);
end

function fond(ax, t, course, bad, y)
hold(ax, 'on');
yl = [prctile(y, 0.2), max(y)]; yl = yl + [-0.05 0.05] * diff(yl);
zones = {course, [1 0.85 0.6]; bad, [0.8 0.6 1]};
for z = 1:2
    cc = bwconncomp(zones{z, 1});
    for i = 1:cc.NumObjects
        s = cc.PixelIdxList{i};
        patch(ax, t(s([1 end end 1])), yl([1 1 2 2]), zones{z, 2}, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    end
end
ylim(ax, yl); xlim(ax, t([1 end])); box(ax, 'on');
end
