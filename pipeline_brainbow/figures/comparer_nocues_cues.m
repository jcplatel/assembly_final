function S = comparer_nocues_cues(dossier_nocues, dossier_cues, dossier_sortie, alpha)
%COMPARER_NOCUES_CUES  Compare le panneau a de clonal_bias_quantification
%   (figures_article.m) entre les sessions sans indice et avec indices.
%
%   comparer_nocues_cues()                        % analyses de référence
%   comparer_nocues_cues(dossier_nocues, dossier_cues, dossier_sortie)
%   dossier_nocues, dossier_cues : dossiers ...\agregation\champ_globale
%
%   Lit resultats_biais_clonal.mat (lecture seule, aucune assemblée
%   recalculée). Écrit dans dossier_sortie :
%   comparaison_nocues_cues.png / .pdf
%     a, b. le panneau a de chaque condition, à la même échelle
%     c.    % observé par animal, sans indice contre avec indices ; animal
%           commun relié ; losange = ensemble, IC en rééchantillonnant les animaux
%   comparaison_nocues_cues_tests.csv : les tests de la différence
%
%   Tests (bilatéraux) : GLMM binomial sig ~ condition, offset
%   logit(taux_nul), animal et session aléatoires (comme A2 de l'étape 4) ;
%   différence des excès, animaux rééchantillonnés (un animal commun garde
%   ses deux conditions) ; LMM sur score_minp (comme A5) ; Fisher dans
%   chaque animal commun. Sensibilité : sans les animaux de réglage.

base = 'E:\Data\Aurelie\analysis\Final\assembly';
if nargin < 1 || isempty(dossier_nocues)
    dossier_nocues = fullfile(base, 'nocues\resultats_cascade75_mpd6\analyses\consensus_K8-14\agregation\champ_globale');
end
if nargin < 2 || isempty(dossier_cues)
    dossier_cues = fullfile(base, 'cues\resultats_cascade75_mpd6_K8_14\agregation\champ_globale');
end
if nargin < 3 || isempty(dossier_sortie), dossier_sortie = fullfile(base, 'comparaison_nocues_cues'); end
if nargin < 4 || isempty(alpha), alpha = 0.05; end
if ~isfolder(dossier_sortie), mkdir(dossier_sortie); end

ANIMAUX_REGLAGE = {'443669', '444119', '446178'};
N_BOOT = 200000;          % différence entre conditions (animaux rééchantillonnés)
GRIS = [0.62 0.62 0.60];  ENCRE = [0.15 0.15 0.15];
COUL = [46 109 180; 200 40 62] / 255;          % sans indice, avec indices
NOMS = {'No cues', 'Cues'};
police = 'Arial';

%% ---------- données ----------
D(1) = charger(dossier_nocues, alpha, 1);
D(2) = charger(dossier_cues, alpha, 2);
for k = 1:2
    [D(k).obs, D(k).att, D(k).ic] = ensemble(D(k).A);
end
T = [D(1).T; D(2).T];
S = tester_difference(T, 'tous', N_BOOT);
S = [S; tester_difference(T(~ismember(T.animal, ANIMAUX_REGLAGE), :), 'sans animaux de reglage', N_BOOT)];
communs = intersect(D(1).A.animal, D(2).A.animal);
for i = 1:numel(communs)
    S = [S; fisher_animal(T(strcmp(T.animal, communs{i}), :), communs{i})]; %#ok<AGROW>
end
writetable(S, fullfile(dossier_sortie, 'comparaison_nocues_cues_tests.csv'));
disp(S);

%% ---------- figure ----------
f = figure('Color', 'w', 'Position', [40 40 1300 540], 'Visible', 'off');
try, theme(f, 'light'); catch, end
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, {'Clonal bias of assemblies: no cues vs cues', ...
    'MAIN TEST: field reference, colours shuffled across the field'}, ...
    'FontName', police, 'FontSize', 11, 'FontWeight', 'bold');
ymax = 1.12 * max([D(1).A.obs; D(2).A.obs; D(1).ic(2); D(2).ic(2)]);
ymax = 5 * ceil((ymax + 22) / 5);              % place pour le texte, en haut

% a, b. observé contre hasard
for k = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    A = D(k).A;
    for a = 1:height(A)
        plot(ax, [1 2], [A.att(a) A.obs(a)], '-', 'Color', [GRIS 0.8], 'LineWidth', 1);
    end
    scatter(ax, ones(height(A), 1), A.att, 16 + 2 * A.n, GRIS, 'filled', 'MarkerEdgeColor', 'w');
    scatter(ax, 2 * ones(height(A), 1), A.obs, 16 + 2 * A.n, GRIS, 'filled', 'MarkerEdgeColor', 'w');
    plot(ax, [1 2], [D(k).att D(k).obs], '-', 'Color', COUL(k, :), 'LineWidth', 2.2);
    plot(ax, [2 2], D(k).ic, '-', 'Color', COUL(k, :), 'LineWidth', 2.2);
    scatter(ax, [1 2], [D(k).att D(k).obs], 80, COUL(k, :), 'd', 'filled', 'MarkerEdgeColor', 'w');
    etiqueter(ax, 2.08, A, 'left', ENCRE, police);
    text(ax, 0.03, 0.985, texte_bilan(D(k)), 'Units', 'normalized', 'VerticalAlignment', 'top', ...
        'FontSize', 8, 'Color', ENCRE, 'FontName', police);
    set(ax, 'XTick', [1 2], 'XTickLabel', {'chance (exact)', 'observed'}, 'XLim', [0.6 2.75], 'YLim', [0 ymax]);
    style(ax, police);
    ylabel(ax, sprintf('%% of testable assemblies with p_{minP} < %g', alpha));
    lettre(ax, char('a' + k - 1), sprintf('%s: %d testable assemblies, %d animals', NOMS{k}, ...
        height(D(k).T), height(A)), police);
end

% c. comparaison directe
ax = nexttile(tl); hold(ax, 'on');
for i = 1:numel(communs)
    y1 = D(1).A.obs(strcmp(D(1).A.animal, communs{i}));
    y2 = D(2).A.obs(strcmp(D(2).A.animal, communs{i}));
    hp = plot(ax, [1 2], [y1 y2], '--', 'Color', ENCRE, 'LineWidth', 1.1);
end
for k = 1:2
    A = D(k).A;
    h_att = plot(ax, k + [-0.25 0.25], D(k).att * [1 1], ':', 'Color', ENCRE, 'LineWidth', 1.6);
    scatter(ax, k * ones(height(A), 1), A.obs, 16 + 2 * A.n, GRIS, 'filled', 'MarkerEdgeColor', 'w');
    xk = k + 0.12 * (2 * k - 3);               % ensemble, décalé vers l'extérieur
    plot(ax, [xk xk], D(k).ic, '-', 'Color', COUL(k, :), 'LineWidth', 2.2);
    scatter(ax, xk, D(k).obs, 80, COUL(k, :), 'd', 'filled', 'MarkerEdgeColor', 'w');
end
etiqueter(ax, 0.80, D(1).A, 'right', ENCRE, police);
etiqueter(ax, 2.20, D(2).A, 'left', ENCRE, police);
text(ax, 0.03, 0.985, texte_difference(S(1, :)), 'Units', 'normalized', 'VerticalAlignment', 'top', ...
    'FontSize', 8, 'Color', ENCRE, 'FontName', police);
h = h_att; n = {'chance (exact)'};
if ~isempty(communs), h = [h hp]; n{end+1} = 'same animal'; end
legend(ax, h, n, 'Location', 'east', 'Box', 'off', 'FontSize', 8);
set(ax, 'XTick', [1 2], 'XTickLabel', NOMS, 'XLim', [0.1 2.9], 'YLim', [0 ymax]);
style(ax, police);
ylabel(ax, sprintf('%% of testable assemblies with p_{minP} < %g', alpha));
lettre(ax, 'c', 'No cues vs cues, per animal', police);

sortie = fullfile(dossier_sortie, 'comparaison_nocues_cues');
exportgraphics(f, [sortie '.png'], 'Resolution', 300);
exportgraphics(f, [sortie '.pdf'], 'ContentType', 'vector');
fprintf('Figure écrite : %s.png\n', sortie);
end


%% ---------------------------------------------------------------------------
function d = charger(dossier, alpha, cond)
% assemblées testables (T), table par animal (A), bilan de l'étape 4
S = load(fullfile(dossier, 'resultats_biais_clonal.mat'), 'R', 'bilan');
R = S.R(logical(S.R.testable), :);
d.T = table(cellstr(R.animal), ...
    strcat(cellstr(R.animal), '_', cellstr(R.champ), '_', cellstr(R.session), '_', cellstr(R.condition)), ...
    double(R.p_minp < alpha), R.taux_nul, R.score_minp, repmat(cond - 1, height(R), 1), ...
    'VariableNames', {'animal', 'session', 'sig', 'taux_nul', 'score', 'cues'});
[G, animal] = findgroups(d.T.animal);
A = table(animal);
A.n   = splitapply(@numel, d.T.sig, G);
A.k   = splitapply(@sum, d.T.sig, G);
A.e   = splitapply(@sum, d.T.taux_nul, G);     % nombre attendu par hasard
A.obs = 100 * A.k ./ A.n;
A.att = 100 * A.e ./ A.n;
d.A = A;
d.bilan = S.bilan;
d.obs = NaN; d.att = NaN; d.ic = [NaN NaN];
% contrôle : mêmes effectifs que le bilan de l'étape 4
assert(height(d.T) == S.bilan.n_testables && sum(d.T.sig) == S.bilan.n_sig, ...
    'Effectifs différents du bilan de l''étape 4 : %s', dossier);
end

function [obs, att, ic] = ensemble(A)
% ensemble, IC 95 % en rééchantillonnant les animaux : toutes les nA^nA
% combinaisons (6^6 = 46656), donc sans bruit de tirage. figures_article.m en
% tire 5000 au hasard : ses bornes peuvent s'écarter d'environ 1 point.
obs = 100 * sum(A.k) / sum(A.n);
att = 100 * sum(A.e) / sum(A.n);
nA = height(A);
assert(nA <= 7, 'Trop d''animaux pour l''énumération : revenir à un tirage.');
tir = mod(floor((0:nA^nA - 1) ./ (nA .^ (0:nA - 1)')), nA) + 1;
boot = 100 * sum(reshape(A.k(tir), size(tir)), 1) ./ sum(reshape(A.n(tir), size(tir)), 1);
ic = prctile(boot, [2.5 97.5]);
end

function s = tester_difference(T, nom, nB)
% sans indice (cues = 0) contre avec indices (cues = 1)
s = ligne_vide(nom, T);
T.animal_c = categorical(T.animal);
T.session_c = categorical(T.session);
try
    g = fitglme(T, 'sig ~ 1 + cues + (1|animal_c) + (1|session_c)', 'Distribution', 'Binomial', ...
        'Offset', log(T.taux_nul ./ (1 - T.taux_nul)));
    c = g.Coefficients(strcmp(g.Coefficients.Name, 'cues'), :);
    % rapport des cotes sans indice / avec indices
    s.OR = exp(-c.Estimate); s.OR_bas = exp(-c.Upper); s.OR_haut = exp(-c.Lower); s.p_glmm = c.pValue;
catch err
    warning('GLMM impossible (%s) : %s', nom, err.message);
end
try
    l = fitlme(T(~isnan(T.score), :), 'score ~ 1 + cues + (1|animal_c) + (1|session_c)');
    [~, ~, c] = fixedEffects(l, 'DFMethod', 'satterthwaite');
    s.diff_score = -c.Estimate(2); s.p_lmm_score = c.pValue(2);
catch err
    warning('LMM impossible (%s) : %s', nom, err.message);
end
% différence des excès (points), animaux rééchantillonnés
[G, ~] = findgroups(T.animal);
nA = max(G);
som = @(v, c) accumarray(G(T.cues == c), v(T.cues == c), [nA 1]);
un = ones(height(T), 1);
d0 = som(T.sig - T.taux_nul, 0); n0 = som(un, 0);
d1 = som(T.sig - T.taux_nul, 1); n1 = som(un, 1);
s.diff_exces = 100 * (sum(d0) / sum(n0) - sum(d1) / sum(n1));
rng(1);
tir = randi(nA, nA, nB);
r = @(v) sum(reshape(v(tir), size(tir)), 1);
boot = 100 * (r(d0) ./ r(n0) - r(d1) ./ r(n1));
ic = prctile(boot(isfinite(boot)), [2.5 97.5]);   % tirages sans une condition : retirés
s.diff_bas = ic(1); s.diff_haut = ic(2);
end

function s = fisher_animal(T, animal)
s = ligne_vide(['animal ' animal], T);
[~, s.p_fisher] = fishertest([s.k_nocues, s.n_nocues - s.k_nocues; s.k_cues, s.n_cues - s.k_cues]);
end

function s = ligne_vide(nom, T)
m = T.cues == 0;
s = table({nom}, sum(T.sig(m)), sum(m), numel(unique(T.animal(m))), ...
    sum(T.sig(~m)), sum(~m), numel(unique(T.animal(~m))), ...
    NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, 'VariableNames', ...
    {'jeu', 'k_nocues', 'n_nocues', 'animaux_nocues', 'k_cues', 'n_cues', 'animaux_cues', ...
    'OR', 'OR_bas', 'OR_haut', 'p_glmm', 'diff_exces', 'diff_bas', 'diff_haut', ...
    'diff_score', 'p_lmm_score', 'p_fisher'});
end

function t = texte_bilan(d)
b = d.bilan;
t = {sprintf('all: %.1f%% vs %.1f%% by chance (%d/%d)', d.obs, d.att, sum(d.A.k), sum(d.A.n)), ...
    sprintf('95%% CI (animals): %.1f-%.1f%%', d.ic), ...
    sprintf('GLMM OR %.2f [%.2f-%.2f], p %s', b.OR, b.OR_ic, ptexte(b.p_glmm)), ...
    sprintf('Wilcoxon (animals) p %s', ptexte(b.p_wilcoxon)), ...
    sprintf('all p-values (animals) p %s', ptexte(b.p_wil_score)), ...
    sprintf('clonal assemblies >= %.0f%% [%.0f-%.0f]', 100 * b.pi1, 100 * b.pi1_ic)};
end

function t = texte_difference(s)
t = {'no cues vs cues:', ...
    sprintf('excess difference %.1f points', s.diff_exces), ...
    sprintf('95%% CI (animals): %.1f to %.1f', s.diff_bas, s.diff_haut), ...
    sprintf('GLMM OR ratio %.2f [%.2f-%.2f], p %s', s.OR, s.OR_bas, s.OR_haut, ptexte(s.p_glmm)), ...
    sprintf('all p-values (LMM) p %s', ptexte(s.p_lmm_score))};
end

function etiqueter(ax, x, A, cote, couleur, police)
% animal (k/n) ; les animaux à la même valeur sont regroupés sur une étiquette
[v, ~, g] = unique(A.obs);
for i = 1:numel(v)
    m = find(g == i);
    e = arrayfun(@(a) sprintf('%s (%d/%d)', A.animal{a}, A.k(a), A.n(a)), m, 'UniformOutput', false);
    va = 'middle'; if v(i) == 0, va = 'bottom'; end
    text(ax, x, v(i), e, 'FontSize', 7.5, 'Color', couleur, 'FontName', police, ...
        'HorizontalAlignment', cote, 'VerticalAlignment', va);
end
end

function style(ax, police)
box(ax, 'off');
ax.TickDir = 'out';
ax.FontName = police;
ax.FontSize = 8.5;
ax.YGrid = 'on';
ax.GridColor = [0.88 0.88 0.86]; ax.GridAlpha = 1;
end

function lettre(ax, l, titre, police)
title(ax, ['\bf' l '\rm   ' titre], 'FontName', police, 'FontSize', 10, 'FontWeight', 'normal');
ax.TitleHorizontalAlignment = 'left';
end

function t = ptexte(p)
if isempty(p) || isnan(p), t = '= NA'; elseif p < 0.001, t = '< 0.001'; else, t = sprintf('= %.3f', p); end
end
