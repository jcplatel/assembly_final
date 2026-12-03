function T = comparer_detection_peaks_cascade(dossier_sortie)
%COMPARER_DETECTION_PEAKS_CASCADE  (26 nov.) Sans indice : nombre
%   d'assemblées (toutes), testables (>= 15 cellules, >= 5 SCE) et biaisées
%   (testables, p_minp < 0,05, test champ_globale) avec la détection
%   classique des pics (findpeaks, réglage 1, A035) et avec CASCADE (A108,
%   analyse de référence).
%
%   Lit agregation\champ_globale\resultats_biais_clonal.mat (table R) des
%   deux analyses. Écrit comparaison_peaks_cascade.png/.pdf et .csv.
%
%   Attention : les deux analyses diffèrent aussi en aval de la détection
%   (MPD 4 / 6, hyperactives retirées / gardées, tous 95 / rang 90,
%   choix du K par silhouette / consensus K 8-14, v2 / v1).

if nargin < 1
    dossier_sortie = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\comparaison_detection';
end
if ~exist(dossier_sortie, 'dir'), mkdir(dossier_sortie); end

b = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\';
an = struct( ...
    'nom',   {'Pics, réglage 1 (A035)', 'Pics, réglages A108', 'CASCADE (A108)'}, ...
    'court', {'peaks_r1', 'peaks_a108', 'cascade'}, ...
    'dos',   {'resultats_reglage1\analyses\selection34_midp_tarone_v2', ...
              'resultats_peaks_mpd6\analyses\consensus_K8-14', ...
              'resultats_cascade75_mpd6\analyses\consensus_K8-14'});
% analyses pas encore faites : ignorées
garde = arrayfun(@(a) isfile(fullfile(b, a.dos, 'agregation', 'champ_globale', 'resultats_biais_clonal.mat')), an);
an = an(garde);
na = numel(an);

lignes = {};
for i = 1:numel(an)
    s = load(fullfile(b, an(i).dos, 'agregation', 'champ_globale', 'resultats_biais_clonal.mat'), 'R');
    R = s.R;
    biais = R.testable & R.p_minp < 0.05;
    animaux = unique(string(R.animal));
    for a = [animaux; "Total"]'
        if a == "Total", m = true(height(R), 1); else, m = string(R.animal) == a; end
        lignes(end+1, :) = {an(i).court, char(a), sum(m), sum(R.testable(m)), sum(biais(m))}; %#ok<AGROW>
    end
end
T = cell2table(lignes, 'VariableNames', {'detection', 'animal', 'n_assemblees', 'n_testables', 'n_biaisees'});
T.pct_biaisees = 100 * T.n_biaisees ./ T.n_testables;
writetable(T, fullfile(dossier_sortie, 'comparaison_peaks_cascade.csv'));

% ---------- figure ----------
palette = containers.Map({'peaks_r1', 'peaks_a108', 'cascade'}, ...
    {[0.70 0.70 0.70], [0.35 0.35 0.35], [0.85 0.33 0.10]});   % gris clair / gris foncé / orange
col = cell2mat(arrayfun(@(a) palette(a.court), an(:), 'UniformOutput', false));
fig = figure('Color', 'w', 'Position', [100 100 1400 480]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');

% A. Totaux
ax = nexttile(tl, 1);
tot = T([], :);
for k = 1:na, tot = [tot; T(T.animal == "Total" & T.detection == string(an(k).court), :)]; end %#ok<AGROW>
Y = [tot.n_assemblees, tot.n_testables, tot.n_biaisees]';
h = bar(ax, Y, 'grouped');
for k = 1:na, h(k).FaceColor = col(k, :); h(k).EdgeColor = 'none'; end
set(ax, 'XTickLabel', {'Toutes', 'Testables', 'Biaisées'}, 'FontSize', 11, 'Box', 'off');
ylabel(ax, 'Nombre d''assemblées');
for k = 1:na
    xt = h(k).XEndPoints; yt = h(k).YEndPoints;
    for j = 1:3
        lab = sprintf('%d', Y(j, k));
        if j == 3, lab = sprintf('%d/%d\n%.0f %%', Y(3, k), Y(2, k), tot.pct_biaisees(k)); end
        text(ax, xt(j), yt(j), lab, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
    end
end
ylim(ax, [0 max(Y(:)) * 1.15]);
legend(ax, {an.nom}, 'Location', 'northeast', 'Box', 'off');
title(ax, 'A. Sans indice, 7 animaux');

% B / C. Par animal : testables et biaisées
animaux = setdiff(unique(T.animal), {'Total'}, 'stable');
for p = 1:2
    ax = nexttile(tl, p + 1);
    champ = {'n_testables', 'n_biaisees'}; champ = champ{p};
    Y = zeros(numel(animaux), na);
    for k = 1:na
        for j = 1:numel(animaux)
            r = T.detection == string(an(k).court) & T.animal == string(animaux{j});
            if any(r), Y(j, k) = T.(champ)(r); end
        end
    end
    h = bar(ax, Y, 'grouped');
    for k = 1:na, h(k).FaceColor = col(k, :); h(k).EdgeColor = 'none'; end
    set(ax, 'XTick', 1:numel(animaux), 'XTickLabel', animaux, 'XTickLabelRotation', 45, 'FontSize', 10, 'Box', 'off');
    if p == 1, title(ax, 'B. Testables par animal'); else, title(ax, 'C. Biaisées par animal'); end
    ylabel(ax, 'Nombre d''assemblées');
    yticks(ax, 0:max(Y(:)));
end
title(tl, 'Détection classique des pics contre CASCADE (biais : p_{minp} < 0,05, champ global)', 'FontSize', 12);

exportgraphics(fig, fullfile(dossier_sortie, 'comparaison_peaks_cascade.png'), 'Resolution', 200);
exportgraphics(fig, fullfile(dossier_sortie, 'comparaison_peaks_cascade.pdf'), 'ContentType', 'vector');
close(fig);
end
