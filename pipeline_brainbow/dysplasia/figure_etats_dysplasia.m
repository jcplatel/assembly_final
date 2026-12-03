function figure_etats_dysplasia(sortie, seuil_grand)
%FIGURE_ETATS_DYSPLASIA  (3 déc. 2026, demandé par l'utilisateur)
%   Diagnostic de l'hypothèse « deux types d'enregistrements FCD » (base vs
%   crises / interictaux), à partir de etats_sce_dysplasia :
%     A : bandes temporelles, une ligne par session (FCD puis sham, par
%         animal et âge) : taux de population par fenêtre de 10 s (log10),
%         points noirs = fenêtres avec un SCE >= seuil_grand % des cellules ;
%     B : distribution des taux par fenêtre, FCD vs sham (toutes fenêtres) ;
%     C : distribution de la taille des SCE (% cellules), FCD vs sham ;
%     D : une session = un point : taux de base (médiane des fenêtres) vs
%         grands SCE / min ; deux nuages = deux types d'enregistrements.
%   Sortie : <sortie>\etats\etats_diagnostic.png.
if nargin < 1 || isempty(sortie), sortie = 'E:\Data\project dysplasia\analysis\cascade'; end
if nargin < 2 || isempty(seuil_grand), seuil_grand = 20; end
de = fullfile(sortie, 'etats'); if ~isfolder(de), mkdir(de); end
S = ages_sessions_dysplasia(sortie);
R = readtable(fullfile(sortie, 'resume_sce.csv'), 'Delimiter', ';', 'TextType', 'string');
S.sce_grands_min = R.sce_grands_min; S.fen_taux_med = R.fen_taux_med; S.sce_min = R.sce_min;
S.ord = double(S.groupe == "sham");
S = sortrows(S, {'ord', 'lignee', 'animal', 'age'});
n = height(S); E = cell(n, 1);
for s = 1:n, E{s} = load(fullfile(char(S.dossier(s)), 'etats_sce.mat'), 'fen', 'taille', 'mins'); end
nwmax = max(cellfun(@(e) height(e.fen), E));
M = nan(n, nwmax); G = false(n, nwmax);
for s = 1:n
    f = E{s}.fen; M(s, 1:height(f)) = log10(f.taux + 0.1); G(s, 1:height(f)) = f.taille_max >= seuil_grand;
end
coul = [0.80 0.15 0.15; 0.15 0.40 0.80]; grp = ["FCD", "sham"];
fig = figure('Color', 'w', 'Position', [20 20 1900 1500], 'Visible', 'off');
tl = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf(['Recording states - population rate per 10 s window and SCE (FDR 0.2, no cell cap); ' ...
    '%d FCD, %d sham sessions'], sum(S.groupe == "FCD"), sum(S.groupe == "sham")), 'FontWeight', 'bold', 'FontSize', 14);
% A
ax = nexttile(tl, 1, [3 2]);
imagesc(ax, (0:nwmax - 1) * 10 / 60, 1:n, M, 'AlphaData', ~isnan(M)); hold(ax, 'on');
colormap(ax, turbo); cb = colorbar(ax); cb.Label.String = 'log10(events/min/cell + 0.1)';
[r, c] = find(G); plot(ax, (c - 1) * 10 / 60, r, 'k.', 'MarkerSize', 6);
ns = sum(S.groupe == "FCD"); yline(ax, ns + 0.5, 'w-', 'LineWidth', 2);
ax.YTick = 1:n; ax.YTickLabel = compose('%s %s %s P%d', S.groupe, S.lignee, S.animal, round(S.age));
ax.FontSize = 7; ax.TickLabelInterpreter = 'none';
xlabel(ax, 'Time (min)'); title(ax, sprintf('A - population rate per 10 s window; black dots = SCE >= %d%% of cells', seuil_grand), 'FontSize', 10);
% B
ax = nexttile(tl, 3); hold(ax, 'on'); be = linspace(-1, log10(200), 50);
for g = 1:2
    x = cell2mat(cellfun(@(e) e.fen.taux, E(S.groupe == grp(g)), 'UniformOutput', false));
    histogram(ax, log10(x + 0.1), be, 'Normalization', 'pdf', 'FaceColor', coul(g, :), 'FaceAlpha', 0.4, 'EdgeColor', 'none');
end
legend(ax, grp); xlabel(ax, 'log10(events/min/cell + 0.1) per window'); ylabel(ax, 'pdf'); title(ax, 'B - window population rate', 'FontSize', 10);
% C
ax = nexttile(tl, 6); hold(ax, 'on'); be = linspace(-0.5, 2, 40);
for g = 1:2
    x = cell2mat(cellfun(@(e) e.taille(:), E(S.groupe == grp(g)), 'UniformOutput', false));
    histogram(ax, log10(x), be, 'Normalization', 'pdf', 'FaceColor', coul(g, :), 'FaceAlpha', 0.4, 'EdgeColor', 'none');
end
xline(ax, log10(seuil_grand), 'k:'); ax.XTick = log10([0.5 1 2 5 10 20 50 100]); ax.XTickLabel = {'0.5', '1', '2', '5', '10', '20', '50', '100'};
xlabel(ax, 'SCE size (% of cells)'); ylabel(ax, 'pdf'); title(ax, 'C - SCE size (all SCE pooled)', 'FontSize', 10);
% D
ax = nexttile(tl, 9); hold(ax, 'on');
for g = 1:2
    m = S.groupe == grp(g);
    scatter(ax, S.fen_taux_med(m), S.sce_grands_min(m) + 0.01, 30, coul(g, :), 'filled', 'MarkerFaceAlpha', 0.7);
end
ax.YScale = 'log'; xlabel(ax, 'baseline rate (median of windows, ev/min/cell)');
ylabel(ax, sprintf('SCE >= %d%% cells per min (+0.01)', seuil_grand)); grid(ax, 'on');
title(ax, 'D - one dot per session', 'FontSize', 10);
[~, k] = maxk(S.sce_grands_min, 5);
text(ax, S.fen_taux_med(k), S.sce_grands_min(k) + 0.01, compose(' %s P%d', S.animal(k), round(S.age(k))), 'FontSize', 7);
exportgraphics(fig, fullfile(de, 'etats_diagnostic.png'), 'Resolution', 100);
close(fig);
fprintf('Figure : %s\n', fullfile(de, 'etats_diagnostic.png'));
end
