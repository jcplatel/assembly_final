function lancer_neuropile_biaisees(r)
%LANCER_NEUROPILE_BIAISEES  PSTH brut contre F - r (Fneu - Fneu0) aux SCE des
%   assemblées biaisées d'A108 (resultats_cascade75_mpd6, consensus_K8-14,
%   champ_globale, q <= 0,1), puis figure de synthèse.
%   Sortie : E:\Data\Aurelie\analysis\Final\neuropile\<session>\variations
%   et E:\Data\Aurelie\analysis\Final\neuropile\synthese_biaisees_r<r>.
if nargin < 1, r = 0.5; end
ici = fileparts(mfilename('fullpath'));
addpath(ici);
liste = {   % session (dossier A108), dossier suite2p, assemblée (p_minp < 0,05, testables)
    '443669_220614_plane0_sans_indice',   'E:\Data\Aurelie\data\nocues\443669\220614_plane0', 1
    '443669_220614_plane1_sans_indice',   'E:\Data\Aurelie\data\nocues\443669\220614_plane1', 2
    '443669_220616_plane0_sans_indice',   'E:\Data\Aurelie\data\nocues\443669\220616_plane0', 1
    '444119_220922_plane0_sans_indice',   'E:\Data\Aurelie\data\nocues\444119\220922_plane0', 1
    '444119_220923_plane0_sans_indice',   'E:\Data\Aurelie\data\nocues\444119\220923_plane0', 1
    '444175_221125_plane1_sans_indice',   'E:\Data\Aurelie\data\nocues\444175\221125_plane1', 2
    '446178_11062025_plane1_sans_indice', 'E:\Data\Aurelie\data\nocues\446178\250611_plane1', 1
    '446178_14062025_plane1_sans_indice', 'E:\Data\Aurelie\data\nocues\446178\250614_plane1', 2};
nL = size(liste, 1);
res = cell(nL, 1);
for i = 1:nL
    fprintf('\n===== %s, assemblée %d =====\n', liste{i, 1}, liste{i, 3});
    try
        res{i} = neuropile_variations(struct('session', liste{i, 1}, 'dossier_s2p', liste{i, 2}, ...
            'assemblee', liste{i, 3}, 'r', r));
    catch e
        fprintf('ÉCHEC : %s\n', e.message);
    end
end
ok = ~cellfun(@isempty, res);
res = res(ok); liste = liste(ok, :); nL = numel(res);
dossier = fullfile('E:\Data\Aurelie\analysis\Final\neuropile', sprintf('synthese_biaisees_r%02d', round(100 * r)));
if ~isfolder(dossier), mkdir(dossier); end

%% Tableau : hausse aux SCE de l'assemblée biaisée, par groupe
lignes = {};
for i = 1:nL
    Tb = res{i}.Tab(res{i}.Tab.assemblee == res{i}.assemblee, :);
    for j = 1:height(Tb)
        lignes(end + 1, :) = {res{i}.session, res{i}.assemblee, res{i}.n_SCE, Tb.groupe{j}, Tb.recrutees(j), ...
            Tb.n_paires(j), Tb.hausse_brut(j), Tb.hausse_corrigee(j), Tb.part_retiree(j)}; %#ok<AGROW>
    end
end
Syn = cell2table(lignes, 'VariableNames', {'session', 'assemblee', 'n_SCE', 'groupe', 'recrutees', 'n_paires', ...
    'hausse_brut', 'hausse_corrigee', 'part_retiree'});
writetable(Syn, fullfile(dossier, 'synthese_hausses.csv'));

%% Figure : une ligne par assemblée biaisée, 4 groupes en colonnes, même échelle par colonne
cols = {[1 1], [1 2], [2 2], [3 2]};   % [groupe, 1 = recrutées / 2 = non recrutées]
noms = {'members, recruited', 'members, not recruited', 'other assemblies, not recruited', 'not in assembly, not recruited'};
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 26 4.2 * nL + 3]);
tl = tiledlayout(fig, nL, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
axs = gobjects(nL, 4);
for i = 1:nL
    t = res{i}.t;
    for c = 1:4
        g = cols{c}(1); rr = cols{c}(2);
        ax = nexttile(tl); hold(ax, 'on'); axs(i, c) = ax;
        yline(ax, 0, '-', 'Color', [0.85 0.85 0.85]); xline(ax, 0, ':k');
        cb = res{i}.courbes{g, rr, 1}; cc = res{i}.courbes{g, rr, 2}; cr = res{i}.courbes{g, rr, 3};
        if ~isempty(cr), h3 = plot(ax, t, cr, '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.9); end
        if ~isempty(cb), h1 = plot(ax, t, cb, 'k', 'LineWidth', 1.2); end
        if ~isempty(cc), h2 = plot(ax, t, cc, 'Color', [0.85 0.1 0.1], 'LineWidth', 1.2); end
        xlim(ax, [-3 3]); set(ax, 'TickDir', 'out', 'FontSize', 6);
        text(ax, 0.98, 0.95, sprintf('n = %d', res{i}.n_paires(g, rr)), 'Units', 'normalized', ...
            'HorizontalAlignment', 'right', 'FontSize', 6);
        if i == 1, title(ax, noms{c}, 'FontSize', 7); end
        if c == 1
            ylabel(ax, sprintf('%s\nasm %d (%d SCEs)', strrep(strrep(res{i}.session, '_sans_indice', ''), '_', ' '), ...
                res{i}.assemblee, res{i}.n_SCE), 'FontSize', 6);
        end
        if i == nL, xlabel(ax, 'time from SCE (s)'); end
    end
end
for c = 1:4, linkaxes(axs(:, c), 'y'); end
lg = legend(axs(1, 1), [h1 h2 h3], {'raw F (current)', sprintf('F - %.1f (Fneu - Fneu_0)', r), 'part removed'}, ...
    'Box', 'off', 'FontSize', 7);
lg.Layout.Tile = 'south'; lg.NumColumns = 3;
title(tl, 'Biased assemblies of A108: mean \DeltaF/F_0 - baseline of cell x SCE pairs at the SCEs of the biased assembly', 'FontSize', 9);
exportgraphics(fig, fullfile(dossier, 'synthese_psth.png'), 'Resolution', 200);
exportgraphics(fig, fullfile(dossier, 'synthese_psth.pdf'), 'ContentType', 'vector');
close(fig);

%% Résumé console
fprintf('\n===== Synthèse (r = %.1f) =====\n', r);
for i = 1:nL
    fprintf('%s asm %d : F0 %.3f, bruit %.3f, Fneu/F %.2f, validation %.2g\n', res{i}.session, res{i}.assemblee, ...
        res{i}.rapport_F0, res{i}.rapport_bruit, res{i}.ratio_Fneu_F, res{i}.ecart_brut);
end
disp(Syn(:, {'session', 'groupe', 'recrutees', 'n_paires', 'hausse_brut', 'hausse_corrigee'}));
fprintf('Fichiers dans %s\n', dossier);
end
