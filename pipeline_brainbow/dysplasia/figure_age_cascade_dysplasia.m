function T = figure_age_cascade_dysplasia(mesure, sortie, fenetre)
%FIGURE_AGE_CASCADE_DYSPLASIA  (3 déc. 2026, demandé par l'utilisateur)
%   Une métrique par cellule en fonction de l'âge, FCD vs sham, même mise en
%   page que plot_radar_metrics_by_type (dépôt leo-FCD) :
%     ligne FCD / ligne SHAM : gauche = médiane globale (toutes cellules) par
%     fenêtre de 'fenetre' jours +/- écart-type ; droite = médiane par animal
%     et par âge, reliée entre ses âges ;
%     bas : overlap des médianes globales par âge +/- écart-type.
%   mesure : champ par cellule de resultats.mat ('ev_min' par défaut) ou
%            d'un autre .mat de session (voir lire_mesure).
%   Âge = date d'enregistrement - date de naissance de la portée (lignée),
%   lue dans \\Crepel-7960\d\Imaging\{FCD,SHAM}\animal_date_list.mat (col. 7).
%   Date : dossier date (10 premiers caractères) ; si elle diffère de > 30 j
%   de la date du nom de TSeries (ex. 23-06-2029), la date TSeries est prise.
%   Sorties : cascade\age\age_<mesure>.png et ages_sessions.csv ; T = table
%   des sessions avec âge.
if nargin < 1 || isempty(mesure), mesure = 'ev_min'; end
if nargin < 2 || isempty(sortie), sortie = 'E:\Data\project dysplasia\analysis\cascade'; end
if nargin < 3 || isempty(fenetre), fenetre = 5; end
dage = fullfile(sortie, 'age'); if ~isfolder(dage), mkdir(dage); end
T = ages_sessions_dysplasia(sortie); n = height(T);   % âges (fonction commune, 3 déc. 2026)
% ---------- valeurs par cellule
V = cell(n, 1);
for s = 1:n
    V{s} = lire_mesure_dysplasia(char(T.dossier(s)), mesure);
end
[~, nom_mesure, unite] = lire_mesure_dysplasia('', mesure);
grp = ["FCD", "sham"]; titre_g = ["FCD", "SHAM"]; coul_g = [0.85 0.15 0.15; 0.15 0.40 0.75];
ok = ~isnan(T.age);
a0 = min(T.age(ok)); a1 = max(T.age(ok));
debuts = a0:fenetre:a1; xf = debuts + (fenetre - 1) / 2;
labf = arrayfun(@(x) sprintf('P%d-P%d', x, x + fenetre - 1), debuts, 'UniformOutput', false);
% limites y communes : médiane +/- SD des fenêtres et des âges
med = @(v) median(v, 'omitnan');
tous = vertcat(V{ok}); ylim_c = [min(0, prctile(tous, 1)), prctile(tous, 99)];
fig = figure('Color', 'w', 'Position', [20 20 1800 1500], 'Visible', 'off');
tl = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s - comparison between types (CASCADE, closest GC8 model, F0 v4)', nom_mesure), 'FontWeight', 'bold', 'FontSize', 16);
for g = 1:2
    mg = ok & T.groupe == grp(g);
    % gauche : fenêtres
    ax = nexttile(tl, (g - 1) * 2 + 1); hold(ax, 'on');
    [m, sd] = deal(nan(size(debuts)));
    for b = 1:numel(debuts)
        sb = find(mg & T.age >= debuts(b) & T.age < debuts(b) + fenetre);
        v = vertcat(V{sb});
        if ~isempty(v), m(b) = med(v); sd(b) = std(v, 'omitnan'); end
    end
    bande(ax, xf, m, sd, [0 0 0]);
    ax.XTick = xf; ax.XTickLabel = labf; ax.XTickLabelRotation = 45; ax.XLim = [a0 - 2, a1 + 2]; ax.YLim = ylim_c;
    title(ax, sprintf('%s | mediane globale par fenetre de %d jours +/- ecart-type', titre_g(g), fenetre));
    ylabel(ax, unite); xlabel(ax, 'Age'); grid(ax, 'on');
    % droite : par animal
    ax = nexttile(tl, (g - 1) * 2 + 2); hold(ax, 'on');
    cle = T.lignee(mg) + "_" + T.animal(mg); ua = unique(cle, 'stable'); idx = find(mg);
    cmap = turbo(numel(ua) + 2); cmap = cmap(2:end - 1, :); h = gobjects(numel(ua), 1);   % couleurs distinctes
    for k = 1:numel(ua)
        sk = idx(cle == ua(k)); ages = unique(T.age(sk)); ma = nan(size(ages));
        for j = 1:numel(ages), ma(j) = med(vertcat(V{sk(T.age(sk) == ages(j))})); end
        h(k) = plot(ax, ages, ma, '-o', 'Color', cmap(k, :), 'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', 'w');
    end
    legend(ax, h, ua, 'Location', 'eastoutside', 'Interpreter', 'none', 'FontSize', 7);
    ax.XLim = [a0 - 2, a1 + 2]; ax.YLim = ylim_c; tick_age(ax, unique(T.age(ok)));
    title(ax, sprintf('%s | medianes par animal', titre_g(g))); ylabel(ax, unite); xlabel(ax, 'Age'); grid(ax, 'on');
end
% bas : overlap par âge
ax = nexttile(tl, [1 2]); hold(ax, 'on'); h = gobjects(2, 1);
for g = 1:2
    mg = ok & T.groupe == grp(g); ages = unique(T.age(mg)); [m, sd] = deal(nan(size(ages)));
    for j = 1:numel(ages)
        v = vertcat(V{mg & T.age == ages(j)}); m(j) = med(v); sd(j) = std(v, 'omitnan');
    end
    h(g) = bande(ax, ages', m', sd', coul_g(g, :));
end
legend(ax, h, cellstr(titre_g), 'Location', 'eastoutside');
ax.XLim = [a0 - 2, a1 + 2]; ax.YLim = ylim_c; tick_age(ax, unique(T.age(ok)));
title(ax, 'Overlap des medianes globales par type'); ylabel(ax, unite); xlabel(ax, 'Age'); grid(ax, 'on');
exportgraphics(fig, fullfile(dage, sprintf('age_%s.png', mesure)), 'Resolution', 100);
close(fig);
fprintf('Figure : %s\n', fullfile(dage, sprintf('age_%s.png', mesure)));
end

function h = bande(ax, x, m, sd, c)
k = isfinite(m); x = x(k); m = m(k); sd = sd(k);
h = gobjects(1);
if isempty(x), return; end
if numel(x) > 1
    fill(ax, [x, fliplr(x)], [m - sd, fliplr(m + sd)], c, 'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
h = plot(ax, x, m, '-o', 'Color', c, 'LineWidth', 1.8, 'MarkerSize', 5, 'MarkerFaceColor', 'w');
end

function tick_age(ax, ages)
ax.XTick = ages; ax.XTickLabel = compose('P%d', ages); ax.XTickLabelRotation = 90; ax.FontSize = 8;
end
