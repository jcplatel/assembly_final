function B = resumer_controle_inverse(fichiers, nom, sortie)
%RESUMER_CONTROLE_INVERSE  (30 nov. 2026) Synthèse du contrôle trace inversée.
%   fichiers : liste de cellules.csv (controle_trace_inversee) à réunir.
%   Par classe de bruit et par seuil k : taux d'événements sur la vraie
%   trace et sur la trace inversée (somme des cellules / nombre de
%   cellules), et fraction de fausses = inversée / vraie.
%   Deux règles : taille en PA discrets >= k ('pa') et masse de spike_prob
%   >= k ('sp'). Écrit <sortie>\resume_<nom>.csv et .png.
R = table();
for f = 1:numel(fichiers)
    t = readtable(fichiers{f}, 'TextType', 'string');
    t = t(:, ~ismember(t.Properties.VariableNames, {'session', 'roi_suite2p'}));
    R = [R; t]; %#ok<AGROW>
end
bornes = [0 2 3 4 5 6 8 Inf];
classe = discretize(R.bruit, bornes);
noms_cl = arrayfun(@(a, b) sprintf('%g-%g', a, b), bornes(1:end - 1), bornes(2:end), 'UniformOutput', false);
noms_cl{end} = sprintf('>=%g', bornes(end - 1));
lignes = {};
for r = {'pa', 'sp'}
    for k = 1:6
        for c = [1:numel(noms_cl) 0]
            if c == 0, m = true(height(R), 1); nc = 'toutes'; else, m = classe == c; nc = noms_cl{c}; end
            if ~any(m), continue; end
            vr = sum(R.(sprintf('ev_%s%d_reel', r{1}, k))(m));
            vi = sum(R.(sprintf('ev_%s%d_inverse', r{1}, k))(m));
            lignes(end + 1, :) = {r{1}, k, nc, sum(m), vr / sum(m), vi / sum(m), vi / max(eps, vr)}; %#ok<AGROW>
        end
    end
end
B = cell2table(lignes, 'VariableNames', {'regle', 'k', 'bruit', 'n_cellules', 'ev_min_reel', 'ev_min_inverse', 'frac_fausses'});
B.regle = string(B.regle); B.bruit = string(B.bruit);
writetable(B, fullfile(sortie, ['resume_' nom '.csv']));

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1300 450]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
titres = {'Event size >= k discrete spikes', 'Event mass of spike prob. >= k'};
regles = {'pa', 'sp'};
for p = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    co = parula(7);
    for k = 1:6
        b = B(B.regle == string(regles{p}) & B.k == k & B.bruit ~= "toutes", :);
        [~, o] = ismember(b.bruit, noms_cl);
        plot(ax, o, 100 * b.frac_fausses, '-o', 'Color', co(k, :), 'MarkerFaceColor', co(k, :), 'DisplayName', sprintf('k = %d', k));
    end
    yline(ax, 10, 'k:', 'HandleVisibility', 'off');
    ax.XTick = 1:numel(noms_cl); ax.XTickLabel = noms_cl; ax.XLim = [0.5 numel(noms_cl) + 0.5];
    xlabel(ax, 'CASCADE noise level'); ylabel(ax, 'false / real events (%)');
    title(ax, titres{p}); legend(ax, 'Location', 'northwest', 'Box', 'off'); box(ax, 'off');
    ylim(ax, [0 max(110, ax.YLim(2))]);
end
title(tl, sprintf('%s: CASCADE on the inverted trace (= false detections) / real trace', strrep(nom, '_', ' ')));
exportgraphics(fig, fullfile(sortie, ['resume_' nom '.png']), 'Resolution', 130);
close(fig);
end
