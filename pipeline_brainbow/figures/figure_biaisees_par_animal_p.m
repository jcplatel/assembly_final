function fig = figure_biaisees_par_animal_p(dossier_variante, fdr, alpha, nom_variante)
%FIGURE_BIAISEES_PAR_ANIMAL_P  Comme figure_biaisees_par_animal (mêmes ronds),
%   plus un carré pour chaque couleur enrichie avant correction seulement.
%   (17 nov., demandée par l'utilisateur ; dans l'étape 4 depuis le 25 nov.)
%
%   figure_biaisees_par_animal_p('E:\...\agregation\champ_globale')
%   (lancée aussi par l'étape 4 pour chaque variante)
%
%   Assemblées testables seulement. Écrit biased_assemblies_per_animal_p.png.
%     A. une colonne par animal :
%          rond plein   assemblée biaisée (q < fdr, test principal), couleur en excès
%          rond vide    p_minp < alpha (corrigée pour les 6 couleurs), pas après FDR
%          carré vide   p de la couleur < alpha, sans aucune correction, seulement
%                       (un carré par paire assemblée x couleur)
%          trait noir   nombre de paires attendu à p < alpha par hasard (calcul
%                       exact : loi hypergéométrique, composition de référence)
%     B. % de paires à p < alpha, observé contre attendu, par animal
%   p de la couleur : hypergéométrique en mid-p (25 nov. ; avant : p classique
%   p_brut), comme p_minp. Tarone ne change pas les carrés : une couleur qu'il
%   exclut ne peut pas atteindre alpha.
%   Avant le 25 nov., rond plein = FDR sur toutes les paires assemblée x couleur
%   (toujours dans paires_assemblee_couleur_FDR.csv).
%   Variante champ_blocs : p de la couleur (carrés, trait, B) = hypergéométrique
%   dans le champ, sans contrôle spatial ; seuls les ronds sont contrôlés.

if nargin < 2 || isempty(fdr), fdr = 0.10; end
if nargin < 3 || isempty(alpha), alpha = 0.05; end
if nargin < 4, nom_variante = ''; end
dossier_variante = regexprep(char(dossier_variante), '[\\/]+$', '');
S = load(fullfile(dossier_variante, 'resultats_biais_clonal.mat'), 'R');
R = S.R;
if isempty(nom_variante), [~, nom_variante] = fileparts(dossier_variante); end
noms_coul = {'R', 'G', 'B', 'RG', 'RB', 'GB'};
cols = [0.86 0.16 0.16; 0.16 0.66 0.22; 0.20 0.38 0.92; ...
        0.93 0.78 0.10; 0.82 0.22 0.80; 0.10 0.74 0.80];

Rt = R(R.testable, :);
P0 = Rt.p_brut;                                  % n x 6, p classique, NaN = couleur non testée
ok = ~isnan(P0);
[~, ic_dom] = ismember(Rt.couleur_dominante, noms_coul);

% mid-p de chaque couleur et nombre attendu de paires à mid-p < alpha (exact)
Kref = Rt.Kcol_urne;
if ismember('Kcol_ref', Rt.Properties.VariableNames)
    avec_ref = ~any(isnan(Rt.Kcol_ref), 2);
    Kref(avec_ref, :) = Rt.Kcol_ref(avec_ref, :);
end
P = nan(size(P0));
att_paire = zeros(size(P0));
for i = 1:height(Rt)
    N = sum(Kref(i, :)); n = Rt.n_colorees(i);
    for c = find(ok(i, :))
        k = 0:n;
        pc = hygecdf(k - 1, N, Kref(i, c), n, 'upper');     % p classique si on observe k cellules
        pc(1) = 1;
        pk = pc - 0.5 * hygepdf(k, N, Kref(i, c), n);       % mid-p : ex aequo comptés à moitié
        P(i, c) = pk(Rt.compte(i, c) + 1);
        if abs(pc(Rt.compte(i, c) + 1) - P0(i, c)) > 1e-6
            warning('figure_biaisees_par_animal_p : p recalculée différente de p_brut (%s %s assemblée %d, %s)', ...
                Rt.animal{i}, Rt.session{i}, Rt.assemblee(i), noms_coul{c});
        end
        att_paire(i, c) = sum(hygepdf(k(pk < alpha), N, Kref(i, c), n));
    end
end

animaux = unique(R.animal);
nA = numel(animaux);
fig = figure('Color', 'w', 'Position', [60 60 1400 600]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
n_q = 0; n_m = 0; n_s = 0;
n_t = zeros(nA, 1); n_paires = zeros(nA, 1); n_sig = zeros(nA, 1); n_att = zeros(nA, 1);

ax = nexttile(tl, [1 2]); hold(ax, 'on');
ymax = 1;
for a = 1:nA
    m = find(strcmp(Rt.animal, animaux{a}));
    n_t(a) = numel(m);
    n_paires(a) = sum(sum(ok(m, :)));
    n_att(a) = sum(sum(att_paire(m, :)));
    lst = zeros(0, 2);                           % [niveau couleur] ; 1 biaisée, 2 p_minp, 3 p seul
    for i = m(:)'
        for c = find(ok(i, :))
            if c == ic_dom(i) && Rt.q(i) < fdr, niv = 1;
            elseif c == ic_dom(i) && Rt.p_minp(i) < alpha, niv = 2;
            elseif P(i, c) < alpha, niv = 3;
            else, continue;
            end
            lst(end+1, :) = [niv c]; %#ok<AGROW>
        end
    end
    lst = sortrows(lst, [1 2]);
    n_sig(a) = sum(sum(P(m, :) < alpha));        % paires à p < alpha (trait noir, B)
    n_q = n_q + sum(lst(:, 1) == 1); n_m = n_m + sum(lst(:, 1) == 2); n_s = n_s + sum(lst(:, 1) == 3);
    for y = 1:size(lst, 1)
        c = cols(lst(y, 2), :);
        switch lst(y, 1)
            case 1, plot(ax, a, y, 'o', 'MarkerSize', 13, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
            case 2, plot(ax, a, y, 'o', 'MarkerSize', 12, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c, 'LineWidth', 2.2);
            case 3, plot(ax, a, y, 's', 'MarkerSize', 11, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c, 'LineWidth', 2.2);
        end
    end
    plot(ax, a + [-0.32 0.32], n_att(a) * [1 1], 'k-', 'LineWidth', 2);
    text(ax, a, -0.35, sprintf('n = %d', n_t(a)), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', 'FontSize', 8, 'Color', [0.35 0.35 0.35]);
    ymax = max([ymax, size(lst, 1), n_att(a)]);
end
set(ax, 'XTick', 1:nA, 'XTickLabel', animaux, 'XLim', [0.4 nA + 0.6], 'YLim', [-1.1 ymax + 1], ...
    'YTick', 0:max(1, ceil(ymax / 8)):ymax + 1, 'TickLabelInterpreter', 'none', 'FontSize', 10, 'TickDir', 'out');
ax.YGrid = 'on';
ylabel(ax, 'number of assembly x colour pairs');
title(ax, 'A. One symbol per enriched assembly x colour pair, in that Brainbow colour', 'FontSize', 10);
h = gobjects(0); t = {};
h(end+1) = plot(ax, nan, nan, 'o', 'MarkerSize', 11, 'MarkerFaceColor', [0.5 0.5 0.5], 'MarkerEdgeColor', 'k');
t{end+1} = sprintf('biased (FDR q < %g)', fdr);
h(end+1) = plot(ax, nan, nan, 'o', 'MarkerSize', 10, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.5 0.5 0.5], 'LineWidth', 2);
t{end+1} = sprintf('p_{minP} < %g (corrected for 6 colours)', alpha);
h(end+1) = plot(ax, nan, nan, 's', 'MarkerSize', 10, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.5 0.5 0.5], 'LineWidth', 2);
t{end+1} = sprintf('p of one colour < %g (mid-p), not corrected', alpha);
h(end+1) = plot(ax, nan, nan, 'k-', 'LineWidth', 2);
t{end+1} = sprintf('pairs expected at p < %g (not corrected) by chance', alpha);
for k = 1:6
    h(end+1) = plot(ax, nan, nan, 'o', 'MarkerSize', 9, 'MarkerFaceColor', cols(k, :), 'MarkerEdgeColor', 'none'); %#ok<AGROW>
    t{end+1} = noms_coul{k}; %#ok<AGROW>
end
legend(ax, h, t, 'Location', 'northoutside', 'Orientation', 'horizontal', 'NumColumns', 5, 'Box', 'off', 'FontSize', 8);
box(ax, 'off');

ax = nexttile(tl); hold(ax, 'on');
okA = n_paires > 0;
obs = 100 * n_sig ./ max(n_paires, 1); att = 100 * n_att ./ max(n_paires, 1);
for a = find(okA)'
    plot(ax, [1 2], [att(a) obs(a)], '-', 'Color', [0.7 0.7 0.7]);
end
scatter(ax, ones(sum(okA), 1), att(okA), 45, [0.45 0.45 0.45], 'filled');
scatter(ax, 2 * ones(sum(okA), 1), obs(okA), 45, [0.75 0.15 0.15], 'filled');
plot(ax, [0.8 1.2], mean(att(okA)) * [1 1], 'k-', 'LineWidth', 2);
plot(ax, [1.8 2.2], mean(obs(okA)) * [1 1], 'k-', 'LineWidth', 2);
p_w = signrank(obs(okA), att(okA), 'tail', 'right');
set(ax, 'XTick', [1 2], 'XTickLabel', {'expected', 'observed'}, 'XLim', [0.5 2.5], 'FontSize', 10, 'TickDir', 'out');
ylabel(ax, sprintf('%% of tested pairs at p < %g (no correction)', alpha));
title(ax, {'B. Each animal (one line)', sprintf('Wilcoxon one-sided on animals: p = %.3f', p_w)}, 'FontSize', 10);
box(ax, 'off');

ligne3 = texte_variante(nom_variante);
if contains(nom_variante, 'blocs')
    ligne3 = [ligne3 ' (circles only; squares, black lines and B: field reference)'];
end
title(tl, {sprintf('Enriched colours per animal: %d biased (FDR %g%%) + %d at p_{minP} < %g only + %d at p < %g before correction only', ...
    n_q, 100 * fdr, n_m, alpha, n_s, alpha), ...
    sprintf('%d pairs tested in %d testable assemblies: %d at p < %g before correction, %.1f expected by chance', ...
    sum(n_paires), sum(n_t), sum(n_sig), alpha, sum(n_att)), strrep(ligne3, '_', '\_')}, ...
    'FontWeight', 'bold', 'FontSize', 11, 'Interpreter', 'tex');
exportgraphics(fig, fullfile(dossier_variante, 'biased_assemblies_per_animal_p.png'), 'Resolution', 200);
end


function t = texte_variante(nom)
principal = contains(nom, 'PRINCIPAL');
base = strtrim(regexprep(nom, '\(.*\)', ''));
base = regexprep(base, '_PROVISOIRE$', '');
switch base
    case 'champ_globale',       t = 'field reference, colors shuffled across the field';
    case 'champ_blocs',         t = 'spatial control: colors shuffled only between nearby cells';
    case 'champ_territoire',    t = 'territory control: reference = colored cells within the assembly''s own area';
    case 'champ_activite',      t = 'activity control: colors shuffled between cells of similar activity';
    otherwise,                  t = base;
end
if principal, t = ['MAIN TEST: ' t]; end
end
