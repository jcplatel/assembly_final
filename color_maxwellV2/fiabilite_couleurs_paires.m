%% =========================================================================
%  FIABILITE_COULEURS_PAIRES (2 déc., demandée par l'utilisateur) — étape 1
%  Contrôle indépendant du GT : la même cellule vue deux jours a-t-elle
%  plus souvent la même couleur quand le score de fiabilité est élevé ?
%  Score réduit = logistique (marge, log_somme) ajustée sur les 4 sessions
%  GT (scores_GT.csv de fiabilite_couleurs_GT) ; ces 4 sessions sont
%  exclues des paires. Paires et décalages : controle_qualite (P), mêmes
%  critères que cq_coherence_couleurs (>= 40 % appariées, >= 20 colorées,
%  images différentes, rayon 4 px, plus proches voisines mutuelles).
%  Couleurs : classe_triangle de couleurs_details_Auto.mat (population de
%  fiabilite_couleurs_GT). Rien n'est écrit dans data.
%  =========================================================================
sortie = 'E:\Data\Aurelie\analysis\Final\couleurs_fiabilite';
cq = 'E:\Data\Aurelie\analysis\Final\controle_qualite';
data = 'E:\Data\Aurelie\data';
marge_min = 0.05; rayon = 4;
gt = {'444119_220919_plane0', '444119_220923_plane0', '444175_221125_plane0', '411582_230331_plane0'};

% score réduit
G = readtable(fullfile(sortie, 'scores_GT.csv'));
% 3 déc. : log(marge + 0,02) au lieu de la marge (la marge linéaire surestimait les cellules
% proches d'une frontière : marge < 0,05, score moyen 0,49 pour 36 % d'accord avec le GT)
X = [log(G.marge + 0.02), G.log_somme]; mu = mean(X); sd = std(X);
mdl = fitglm((X - mu) ./ sd, G.y, 'Distribution', 'binomial');
beta = mdl.Coefficients.Estimate;
modele_reduit = struct('noms', {{'log_marge', 'log_somme'}}, 'mu', mu, 'sd', sd, 'beta', beta, ...
    'note', ['log_marge = log(marge + 0.02) ; log_somme = log(details.info_maxwell.somme + 1e-3) ; ' ...
    'P = 1 ./ (1 + exp(-[1 X] * beta))']);
save(fullfile(sortie, 'modele_fiabilite_reduit.mat'), 'modele_reduit');
fprintf('Modèle réduit : mu %.6f %.6f ; sd %.6f %.6f ; beta %.6f %.6f %.6f\n', mu, sd, beta);

S = load(fullfile(cq, 'qualite_sessions.mat'), 'P');
P = S.P;
P = P(P.pct_appariees >= 40 & P.n_colorees_2 >= 20 & P.images_identiques == 0, :);
P = P(~contains(P.session_1, gt) & ~contains(P.session_2, gt), :);

cache = containers.Map();
L = [];   % session paire, s1, s2, accord, marge1, marge2
lignes = table();
for p = 1:height(P)
    A1 = lire(P.session_1{p}, cq, data, cache, mu, sd, beta, marge_min);
    A2 = lire(P.session_2{p}, cq, data, cache, mu, sd, beta, marge_min);
    if isempty(A1) || isempty(A2), continue, end
    D = hypot(A1.cx - (A2.cx - P.dx(p))', A1.cy - (A2.cy - P.dy(p))');
    [d1, j] = min(D, [], 2); [~, i2] = min(D, [], 1);
    ap = find(d1 <= rayon & i2(j)' == (1:numel(j))');
    jp = j(ap);
    ok = A1.pop(ap) & A2.pop(jp);
    ap = ap(ok); jp = jp(ok);
    if numel(ap) < 10, continue, end
    acc = A1.classe(ap) == A2.classe(jp);
    L = [L; repmat(p, numel(ap), 1), A1.score(ap), A2.score(jp), acc, A1.marge(ap), A2.marge(jp)]; %#ok<AGROW>
    lignes = [lignes; table(string(P.session_1{p}), string(P.session_2{p}), numel(ap), mean(acc), ...
        mean(A1.score(ap) .* A2.score(jp)), 'VariableNames', {'session_1', 'session_2', 'n', 'accord', 'produit_scores'})]; %#ok<AGROW>
end
fprintf('%d paires de sessions, %d cellules appariées colorées des deux côtés\n', height(lignes), size(L, 1));
writetable(lignes, fullfile(sortie, 'paires_deux_jours.csv'));

prod_s = L(:, 2) .* L(:, 3); min_s = min(L(:, 2), L(:, 3)); min_m = min(L(:, 5), L(:, 6)); acc = L(:, 4);
[~, ~, ~, auc_p] = perfcurve(acc, prod_s, 1);
[~, ~, ~, auc_m] = perfcurve(acc, min_m, 1);
fprintf('AUC accord ~ produit des scores %.3f ; ~ min des marges %.3f\n', auc_p, auc_m);
% par quintile du produit
q = quantile(prod_s, 0:0.2:1); Q = table();
for i = 1:5
    m = prod_s >= q(i) & prod_s <= q(i + 1);
    Q = [Q; table(i, nnz(m), mean(prod_s(m)), mean(acc(m)), mean(min_m(m)), ...
        'VariableNames', {'quintile', 'n', 'produit_moyen', 'accord', 'marge_min_moy'})]; %#ok<AGROW>
end
disp(Q); writetable(Q, fullfile(sortie, 'paires_quintiles.csv'));
% 3 déc. : noires de marge (< 0,05) selon leur score. Chaque observation (un jour) est comparée à
% la couleur de l'autre jour quand celle-ci est sûre (marge >= 0,05 et score >= 0,5)
obs_s = [L(:, 2); L(:, 3)]; obs_m = [L(:, 5); L(:, 6)]; obs_acc = [L(:, 4); L(:, 4)];
ref_ok = [L(:, 6) >= marge_min & L(:, 3) >= 0.5; L(:, 5) >= marge_min & L(:, 2) >= 0.5];
grp = {'noire de marge, score >= 0.5', obs_m < marge_min & obs_s >= 0.5
       'noire de marge, score < 0.5', obs_m < marge_min & obs_s < 0.5
       'gardée, score >= 0.5', obs_m >= marge_min & obs_s >= 0.5
       'gardée, score < 0.5', obs_m >= marge_min & obs_s < 0.5};
Gn = table();
for i = 1:size(grp, 1)
    m = grp{i, 2} & ref_ok;
    Gn = [Gn; table(string(grp{i, 1}), nnz(m), mean(obs_acc(m)), 'VariableNames', {'groupe', 'n', 'accord_autre_jour'})]; %#ok<AGROW>
end
disp(Gn); writetable(Gn, fullfile(sortie, 'paires_noires_de_marge.csv'));
% par paire : accord dans le tiers haut contre tiers bas (signe par paire)
up = unique(L(:, 1)); dif = nan(numel(up), 1);
for i = 1:numel(up)
    m = L(:, 1) == up(i); v = prod_s(m); a = acc(m); t = quantile(v, [1/3 2/3]);
    if nnz(v >= t(2)) >= 5 && nnz(v <= t(1)) >= 5, dif(i) = mean(a(v >= t(2))) - mean(a(v <= t(1))); end
end
dif = dif(isfinite(dif));
p_sign = signrank(dif);
fprintf('Par paire (n = %d) : accord tiers haut - tiers bas, médiane %+.3f, %d/%d positives, signrank p = %.3g\n', ...
    numel(dif), median(dif), nnz(dif > 0), numel(dif), p_sign);
save(fullfile(sortie, 'paires_deux_jours.mat'), 'L', 'lignes', 'Q', 'dif', 'auc_p', 'auc_m', 'p_sign');

fig = figure('Visible', 'off', 'Position', [50 50 1000 420], 'Color', 'w');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
nexttile(tl); hold on
plot(Q.produit_moyen, Q.accord, '-o', 'Color', [0.85 0.2 0.1], 'MarkerFaceColor', [0.85 0.2 0.1], 'LineWidth', 1.5);
plot([0 1], [0 1], ':k');
xlabel('score_1 \times score_2 (quintiles)'); ylabel('same colour on both days'); axis([0 1 0 1]); axis square
title(sprintf('Same cell, two days (%d cells, AUC %.2f)', size(L, 1), auc_p));
nexttile(tl); hold on
histogram(dif, -0.6:0.1:0.6, 'FaceColor', [0.6 0.6 0.6]); xline(0, ':k');
xlabel('agreement, top third - bottom third of score'); ylabel('session pairs');
title(sprintf('Per pair: median %+.2f, %d/%d > 0, p = %.2g', median(dif), nnz(dif > 0), numel(dif), p_sign));
exportgraphics(fig, fullfile(sortie, 'fiabilite_couleurs_paires.png'), 'Resolution', 150);
close(fig);
fprintf('FIN\n');


function A = lire(nom, cq, data, cache, mu, sd, beta, marge_min)
if isKey(cache, nom), A = cache(nom); return, end
A = [];
c = load(fullfile(cq, 'cache', [nom '.mat']), 'c'); c = c.c;
t = split(nom, '_');           % animal_session_champ_condition
dd = {fullfile(data, 'nocues', t{1}, [t{2} '_' t{3}]), fullfile(data, 'cues', 'all', t{1}, [t{2} '_' t{3}])};
f = '';
for k = 1:2, if isfile(fullfile(dd{k}, 'couleurs_details_Auto.mat')), f = fullfile(dd{k}, 'couleurs_details_Auto.mat'); break, end, end
if isempty(f), cache(nom) = A; return, end
det = load(f, 'classe_triangle', 'colorcell', 'marge', 'info_maxwell');
n = numel(det.classe_triangle);
if numel(c.cx) ~= n, fprintf('%s : %d cellules cache, %d details (ignorée)\n', nom, numel(c.cx), n); cache(nom) = A; return, end
cl = det.classe_triangle(:); mg = det.marge(:); cc = det.colorcell(:);
ls = log(det.info_maxwell.somme(:) + 1e-3);
noire_autre = cc == 8 & ~(isnan(mg) | mg < marge_min);
A.pop = cl >= 1 & cl <= 6 & ~noire_autre;
A.classe = cl; A.marge = mg;
Z = ([log(mg + 0.02), ls] - mu) ./ sd;
A.score = 1 ./ (1 + exp(-(beta(1) + Z * beta(2:3))));
A.cx = c.cx(:); A.cy = c.cy(:);
cache(nom) = A;
end
