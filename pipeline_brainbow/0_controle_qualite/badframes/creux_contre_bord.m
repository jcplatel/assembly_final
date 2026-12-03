function T = creux_contre_bord(session, fichier_png)
%CREUX_CONTRE_BORD  Profondeur du creux de F en course (médiane du ΔF/F v4
%   sur les images de course) selon la distance du masque suite2p au bord
%   de l'image. 3 déc. 2026, demandé par l'utilisateur. Lecture seule.
%   Suppose que les lignes du pipeline sont les ROI iscell dans l'ordre
%   (vérifié : même nombre).
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
f_table = fullfile(r, 'resultats_v4_calibre', 'sessions_v4_calibre.xlsx');
q = detectImportOptions(f_table);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p', 'fichier_colorcell'}, q.VariableNames), 'char');
S = readtable(f_table, q);
nom = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
i = find(strcmp(nom, session), 1);
d = S.dossier_suite2p{i}; if ~any(d(end) == '\/'), d = [d filesep]; end
X = lire_suite2p(d, {'ops', 'stat', 'iscell'});
V = load(fullfile(r, 'resultats_v4_calibre', session, 'pretraitement.mat'), 'DFF0', 'WinActive', 'bad_frames');
ic = find(X.iscell(:, 1) == 1);
nc = size(V.DFF0, 1);
assert(numel(ic) == nc, 'iscell %d, pipeline %d', numel(ic), nc);
Ly = double(X.ops.Ly); Lx = double(X.ops.Lx);
dist = zeros(nc, 1); cote = strings(nc, 1); my = zeros(nc, 1); mx = my;
for k = 1:nc
    st = X.stat{ic(k)}; yp = double(st.ypix(:)); xp = double(st.xpix(:));
    dd = [min(yp), Ly - 1 - max(yp), min(xp), Lx - 1 - max(xp)];
    [dist(k), j] = min(dd); noms_cotes = ["haut", "bas", "gauche", "droite"]; cote(k) = noms_cotes(j);
    my(k) = median(yp); mx(k) = median(xp);
end
course = false(1, size(V.DFF0, 2)); course(V.WinActive) = true;
creux = median(double(V.DFF0(:, course)), 2);
T = table((1:nc)', dist, cote, creux, my, mx, 'VariableNames', {'cellule', 'dist_bord_px', 'cote', 'dff_median_course', 'y', 'x'});
fig = figure('Visible', 'off', 'Position', [50 50 1300 520]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
title(tl, sprintf('%s : creux en course selon la distance au bord', strrep(erase(session, '_sans_indice'), '_', ' ')));
ax = nexttile(tl);
scatter(ax, dist, creux, 12, 'filled'); set(ax, 'XScale', 'log'); grid(ax, 'on');
xlabel(ax, 'distance du masque au bord le plus proche (px, log)'); ylabel(ax, 'ΔF/F v4 médian en course');
ax = nexttile(tl);
scatter(ax, mx, my, 18, creux, 'filled'); axis(ax, 'ij', 'image'); xlim(ax, [0 Lx]); ylim(ax, [0 Ly]);
colormap(ax, flipud(parula)); clim(ax, [-0.8 0.2]); cb = colorbar(ax); cb.Label.String = 'ΔF/F médian en course';
title(ax, 'position des cellules (couleur = creux)'); box(ax, 'on');
exportgraphics(fig, fichier_png, 'Resolution', 100); close(fig);
rho = corr(log(dist + 1), creux, 'Type', 'Spearman');
fprintf('%s : %d cellules ; Spearman(log distance, creux) = %.2f ; creux médian : <10 px %.2f (n=%d), 10-30 px %.2f (n=%d), >30 px %.2f (n=%d)\n', ...
    erase(session, '_sans_indice'), nc, rho, median(creux(dist < 10)), sum(dist < 10), ...
    median(creux(dist >= 10 & dist < 30)), sum(dist >= 10 & dist < 30), median(creux(dist >= 30)), sum(dist >= 30));
end
