function cq_figure_session(r, T, C, fichier)
%CQ_FIGURE_SESSION  Une page par session, pour juger à l'oeil.
%   r : ligne de la table T ; T : toutes les sessions ; C : cq_session.
rgb = [1 .15 .15; .1 .85 .1; .2 .4 1; .95 .9 0; 1 0 1; 0 .9 .9; 1 1 1; .45 .45 .45];
ncoul = {'R', 'G', 'B', 'RG', 'RB', 'GB'}; champs = {'pct_R', 'pct_V', 'pct_B', 'pct_RV', 'pct_RB', 'pct_VB'};
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [20 20 1900 1050]);
tl = tiledlayout(fig, 4, 6, 'TileSpacing', 'compact', 'Padding', 'compact');
tt = title(tl, sprintf('%s   |   %s', r.nom{1}, r.verdict{1}), 'Interpreter', 'none', 'FontWeight', 'bold');
if contains(r.verdict{1}, 'ROUGE'), tt.Color = [.8 0 0]; elseif contains(r.verdict{1}, 'ORANGE'), tt.Color = [.8 .45 0]; end
subtitle(tl, r.drapeaux{1}, 'Interpreter', 'none', 'FontSize', 8);

ax = nexttile(tl, 1, [2 2]);
montrer(ax, repmat(gris(C.meanImg), 1, 1, 3)); hold(ax, 'on');
for j = 1:numel(C.contour), plot(ax, C.contour{j}(:, 1), C.contour{j}(:, 2), 'Color', [1 .8 0], 'LineWidth', .4); end
title(ax, sprintf('meanImg + %d masks (%.1f um, contrast %.2f)', r.n_cellules, r.diam_um, r.contraste_masque));

ax = nexttile(tl, 3, [2 2]);
if ~isempty(C.comp), montrer(ax, C.comp); end
title(ax, sprintf('Brainbow composite  SNR R %.0f G %.0f B %.0f', r.snr_R, r.snr_V, r.snr_B));

ax = nexttile(tl, 5, [2 2]);
if ~isempty(C.comp), montrer(ax, C.comp / 2); end
hold(ax, 'on');
for j = 1:numel(C.contour)
    k = 8; if j <= numel(C.coul) && C.coul(j) >= 1 && C.coul(j) <= 8, k = C.coul(j); end
    plot(ax, C.contour{j}(:, 1), C.contour{j}(:, 2), 'Color', rgb(k, :), 'LineWidth', .9);
end
title(ax, sprintf('assigned colours: %.0f%% coloured (%s)', r.pct_colorees, r.source_couleur{1}), 'Interpreter', 'none');

ax = nexttile(tl, 13, [2 2]);
an = strcmp(T.id_animal, r.id_animal{1}); pl = an & strcmp(T.id_champ, r.id_champ{1});
[~, ~, ia] = unique(T.id_animal); X = T{:, champs};
G = nan(max(ia), 6); for a = 1:max(ia), G(a, :) = mean(X(ia == a, :), 1, 'omitnan'); end
b = bar(ax, [r{1, champs}; mean(X(pl, :), 1, 'omitnan'); mean(X(an, :), 1, 'omitnan'); mean(G, 1, 'omitnan')]', 'EdgeColor', 'k');
fonce = [0 .35 .65 1]; b(1).FaceColor = 'flat';
for k = 1:6, b(1).CData(k, :) = rgb(k, :); end
for q = 2:4, b(q).FaceColor = [1 1 1] * fonce(q) * .9; end
set(ax, 'XTickLabel', ncoul, 'Box', 'off', 'TickDir', 'out'); ylabel(ax, '% of coloured cells');
legend(ax, {'session', 'animal + plane', 'animal', 'all animals'}, 'Box', 'off', 'FontSize', 7);
title(ax, sprintf('excess deviation: plane %.0f, animal %.0f, global %.0f pts; same-cell agreement %.0f%%', ...
    r.exces_plan, r.exces_animal, r.exces_global, r.accord_couleur_pct), 'FontSize', 8);

t = (0:numel(C.v) - 1) / C.sr / 60;
ax1 = nexttile(tl, 15, [1 4]); plot(ax1, t, C.v, 'k', 'LineWidth', .5); ylabel(ax1, 'speed (cm/s)');
title(ax1, sprintf('running %.0f%% of time, %d bouts (%d > 2 s), %.0f m, %.0f laps, rest %.1f min', r.pct_course, ...
    r.n_courses, r.n_courses_2s, r.distance_m, r.n_tours, r.repos_min), 'FontSize', 8);
ax2 = nexttile(tl, 21, [1 2]); hold(ax2, 'on');
ecart = 3 * median(std(C.traces, 0, 2));
pas = 1:3:numel(t);
for i = 1:size(C.traces, 1), plot(ax2, t(pas), C.traces(i, pas) / max(ecart, eps) + i, 'LineWidth', .3, 'Color', [.15 .3 .5]); end
title(ax2, sprintf('15 most variable cells; %.1f large trans/cell/min (%.0f%% of cells), noise %.1f', r.grands_cell_min, r.pct_cell_grands, r.bruit_nu), 'FontSize', 8);
xlabel(ax2, 'min'); axis(ax2, 'tight');
ax3 = nexttile(tl, 23, [1 2]); hold(ax3, 'on'); plot(ax3, t(1:numel(C.SumAct)), C.SumAct, 'Color', [.3 .3 .3], 'LineWidth', .4);
if ~isempty(C.TRace), plot(ax3, t(C.TRace), C.SumAct(C.TRace), 'r.', 'MarkerSize', 6); end
title(ax3, sprintf('active cells at rest; %d SCE (%.0f chance, thr %d); CASCADE %.0f', r.n_SCE, r.SCE_hasard, r.SCE_seuil, r.casc_n_SCE), 'FontSize', 8);
xlabel(ax3, 'min'); axis(ax3, 'tight');
for a = [ax1 ax2 ax3], set(a, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7); xlim(a, [0 t(end)]); end
exportgraphics(fig, fichier, 'Resolution', 90);
close(fig);
end


function J = gris(I)
I = double(I); J = min(1, max(0, (I - prctile(I(:), 1)) / max(prctile(I(:), 99.5) - prctile(I(:), 1), eps)));
end


function montrer(ax, I)
image(ax, I); axis(ax, 'image', 'off'); set(ax, 'YDir', 'reverse');
end
