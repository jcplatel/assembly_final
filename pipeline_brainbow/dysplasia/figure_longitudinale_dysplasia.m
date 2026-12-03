function [S, M] = figure_longitudinale_dysplasia(mesure, sortie, opt)
%FIGURE_LONGITUDINALE_DYSPLASIA  (3 déc. 2026, demandé par l'utilisateur)
%   Une métrique par cellule (ev_min, corr_dff, corr_cascade, ...) en
%   fonction de l'âge, FCD vs sham. Conçue pour rester valable quand des sham
%   de tous âges seront ajoutés (tout est recalculé à partir des sessions).
%   Valeur d'une session = médiane de ses cellules ; animal = lignée_animal.
%     A : trajectoires par animal (FCD rouges, sham bleus), barre = IQR des
%         cellules, forme = fréquence (o 7,5 / ^ 10 / s 30 Hz). Fond :
%         référence sham glissante (médiane et IQR des animaux sham dans
%         +/- opt.demi_fenetre jours ; affichée si >= opt.min_animaux).
%     B : FCD vs sham par tranche d'âge (opt.tranches) : moyenne par animal,
%         Mann-Whitney si >= 2 animaux par groupe.
%     C : écart des sessions FCD au sham du même âge, z robuste =
%         (valeur - médiane sham) / (IQR sham / 1,349).
%   Statistique : fitlme(y ~ groupe*age_c + fs + (1|animal)) sur les
%   sessions (age_c = âge centré ; fs en catégorie si plusieurs modèles).
%   Sorties : <sortie>\longitudinal\long_<mesure>.png, _sessions.csv, _lme.csv.
%   S = table des sessions ; M = modèle mixte.
if nargin < 1 || isempty(mesure), mesure = 'ev_min'; end
if nargin < 2 || isempty(sortie), sortie = 'E:\Data\project dysplasia\analysis\cascade'; end
d = struct('demi_fenetre', 5, 'min_animaux', 2, 'tranches', [30 45 60 75 90 120]);
if nargin < 3, opt = struct(); end
for f = fieldnames(d)', if ~isfield(opt, f{1}), opt.(f{1}) = d.(f{1}); end, end
dl = fullfile(sortie, 'longitudinal'); if ~isfolder(dl), mkdir(dl); end
% ---------- sessions
S = ages_sessions_dysplasia(sortie);
S = S(isfinite(S.age), :); n = height(S);
[S.y, S.q1, S.q3, S.n_cell] = deal(nan(n, 1));
for s = 1:n
    try
        v = lire_mesure_dysplasia(char(S.dossier(s)), mesure);
    catch
        v = [];
    end
    if numel(v) >= 3, S.y(s) = median(v); q = prctile(v, [25 75]); S.q1(s) = q(1); S.q3(s) = q(2); S.n_cell(s) = numel(v);
    elseif isscalar(v) && strcmp(mesure, 'sce_min'), S.y(s) = v; S.n_cell(s) = 1; end   % mesure par session
end
S = S(isfinite(S.y), :); n = height(S);
[~, nom, unite] = lire_mesure_dysplasia('', mesure);
[~, S.fs_bin] = min(abs(log(S.fs ./ [7.5 10 30])), [], 2);
forme = {'o', '^', 's'}; lab_fs = {'7.5 Hz', '10 Hz', '30 Hz'};
fcd = S.groupe == "FCD"; sh = ~fcd;
coulg = [0.80 0.15 0.15; 0.15 0.40 0.80];
% ---------- référence sham glissante (unité = animal)
grille = floor(min(S.age)):ceil(max(S.age));
[ref_m, ref_q1, ref_q3, ref_n] = deal(nan(size(grille)));
for j = 1:numel(grille)
    m = sh & abs(S.age - grille(j)) <= opt.demi_fenetre;
    if ~any(m), continue; end
    [~, ~, ia] = unique(S.cle_animal(m)); ya = accumarray(ia, S.y(m), [], @mean);
    ref_n(j) = numel(ya);
    if ref_n(j) >= opt.min_animaux
        ref_m(j) = median(ya); q = prctile(ya, [25 75]); ref_q1(j) = q(1); ref_q3(j) = q(2);
    end
end
iqr_ref = max(ref_q3 - ref_q1, eps);
S.z = nan(n, 1);
for s = find(fcd)'
    j = find(grille == round(S.age(s)));
    if ~isempty(j) && isfinite(ref_m(j)), S.z(s) = (S.y(s) - ref_m(j)) / (iqr_ref(j) / 1.349); end
end
% ---------- modèle mixte
D = table(S.y, categorical(S.groupe, ["sham", "FCD"]), S.age - mean(S.age), categorical(S.fs_bin), ...
    categorical(S.cle_animal), 'VariableNames', {'y', 'groupe', 'age_c', 'fs', 'animal'});
if numel(unique(S.fs_bin)) > 1, frm = 'y ~ groupe*age_c + fs + (1|animal)'; else, frm = 'y ~ groupe*age_c + (1|animal)'; end
M = []; txt_lme = 'modele mixte non estime';
try
    M = fitlme(D, frm);
    C = M.Coefficients; nm = string(C.Name);
    lig = @(k) sprintf('%s = %.3g (p = %.2g)', strrep(strrep(nm(k), 'groupe_FCD', 'FCD'), 'age_c', 'age'), C.Estimate(k), C.pValue(k));
    k = find(ismember(nm, ["groupe_FCD", "age_c", "groupe_FCD:age_c"]));
    txt_lme = strjoin(arrayfun(lig, k, 'UniformOutput', false), ' ; ');
    writetable(dataset2table(C), fullfile(dl, sprintf('long_%s_lme.csv', mesure)), 'Delimiter', ';');
catch e
    txt_lme = ['modele mixte : ' e.message];
end
na_sh = numel(unique(S.cle_animal(sh))); na_f = numel(unique(S.cle_animal(fcd)));
avert = '';
if na_sh < 2 * numel(opt.tranches) || range(S.age(sh)) < 0.5 * range(S.age(fcd))
    avert = sprintf(' - ATTENTION : sham limites (%d animaux, P%d-P%d), effet age x groupe peu fiable', ...
        na_sh, round(min(S.age(sh))), round(max(S.age(sh))));
end
% ---------- figure
fig = figure('Color', 'w', 'Position', [20 20 1900 1350], 'Visible', 'off');
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s vs age - FCD (%d animals, %d sessions) vs sham (%d animals, %d sessions)', nom, ...
    na_f, sum(fcd), na_sh, sum(sh)), 'FontWeight', 'bold', 'FontSize', 15);
subtitle(tl, sprintf('Mixed model %s : %s%s', frm, txt_lme, avert), 'FontSize', 10, 'Interpreter', 'none');
xl = [min(S.age) - 3, max(S.age) + 3];
% A : trajectoires
ax = nexttile(tl, [1 2]); hold(ax, 'on');
bande(ax, grille, ref_q1, ref_q3, coulg(2, :));
plot(ax, grille, ref_m, '-', 'Color', coulg(2, :), 'LineWidth', 1.5, 'HandleVisibility', 'off');
for g = 1:2
    mg = fcd; if g == 2, mg = sh; end
    ua = unique(S.cle_animal(mg));
    if g == 1, cm = interp1([0; 1], [0.55 0.05 0.05; 1 0.55 0.45], linspace(0, 1, numel(ua))');
    else, cm = interp1([0; 1], [0.05 0.20 0.55; 0.45 0.70 1], linspace(0, 1, numel(ua))'); end
    for k = 1:numel(ua)
        sk = find(mg & S.cle_animal == ua(k)); [~, o] = sort(S.age(sk)); sk = sk(o);
        plot(ax, S.age(sk), S.y(sk), '-', 'Color', cm(k, :), 'LineWidth', 1.2, 'HandleVisibility', 'off');
        for s = sk'
            plot(ax, [S.age(s) S.age(s)], [S.q1(s) S.q3(s)], '-', 'Color', [cm(k, :) 0.35], 'LineWidth', 0.8, 'HandleVisibility', 'off');
            plot(ax, S.age(s), S.y(s), forme{S.fs_bin(s)}, 'Color', cm(k, :), 'MarkerFaceColor', cm(k, :), 'MarkerSize', 6, 'HandleVisibility', 'off');
        end
    end
end
h = [plot(ax, nan, nan, '-', 'Color', coulg(1, :), 'LineWidth', 2), plot(ax, nan, nan, '-', 'Color', coulg(2, :), 'LineWidth', 2), ...
     fill(ax, nan, nan, coulg(2, :), 'FaceAlpha', 0.2, 'EdgeColor', 'none')];
for b = 1:3, h(end + 1) = plot(ax, nan, nan, forme{b}, 'Color', [0.3 0.3 0.3], 'MarkerFaceColor', [0.3 0.3 0.3]); end %#ok<AGROW>
legend(ax, h, [{'FCD animal', 'sham animal', sprintf('sham reference (median, IQR of animals, +/-%d d, >=%d animals)', opt.demi_fenetre, opt.min_animaux)}, lab_fs], ...
    'Location', 'eastoutside', 'FontSize', 9);
ax.XLim = xl; xlabel(ax, 'Age (postnatal days)'); ylabel(ax, sprintf('%s (session median; bar = IQR of cells)', unite)); grid(ax, 'on');
title(ax, 'A - Trajectories per animal', 'FontWeight', 'normal');
% B : tranches
ax = nexttile(tl); hold(ax, 'on');
tr = opt.tranches; nt = numel(tr) - 1; labt = cell(1, nt); ht = gobjects(nt, 1);
for b = 1:nt
    labt{b} = sprintf('P%d-%d', tr(b), tr(b + 1) - 1);
    ya = cell(1, 2);
    for g = 1:2
        mg = fcd; if g == 2, mg = sh; end
        m = mg & S.age >= tr(b) & S.age < tr(b + 1);
        x0 = b + (g - 1.5) * 0.34;
        scatter(ax, x0 + 0.05 * randn(sum(m), 1), S.y(m), 14, coulg(g, :), 'filled', 'MarkerFaceAlpha', 0.3);
        if any(m)
            [~, ~, ia] = unique(S.cle_animal(m)); ya{g} = accumarray(ia, S.y(m), [], @mean);
            scatter(ax, x0 + zeros(size(ya{g})), ya{g}, 55, coulg(g, :), 'filled', 'MarkerEdgeColor', 'k');
            plot(ax, x0 + [-0.12 0.12], median(ya{g}) * [1 1], 'k-', 'LineWidth', 2);
        end
    end
    s1 = sprintf('%d/%d', numel(ya{1}), numel(ya{2}));
    if numel(ya{1}) >= 2 && numel(ya{2}) >= 2, s1 = sprintf('%s\np=%.2g', s1, ranksum(ya{1}, ya{2})); end
    ht(b) = text(ax, b, 1, s1, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 8);
end
yl = ax.YLim; for b = 1:nt, ht(b).Position = [b, yl(2), 0]; end
ax.XTick = 1:nt; ax.XTickLabel = labt; ax.XLim = [0.4 nt + 0.6]; ylabel(ax, unite); box(ax, 'off');
title(ax, 'B - FCD (red) vs sham (blue) by age bin; big dots = animals; n FCD/sham animals, Mann-Whitney', 'FontWeight', 'normal', 'FontSize', 10);
% C : écart au sham du même âge
ax = nexttile(tl); hold(ax, 'on');
patch(ax, [xl fliplr(xl)], [-2 -2 2 2], [0.85 0.85 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
plot(ax, xl, [0 0], 'k-');
ua = unique(S.cle_animal(fcd)); cm = interp1([0; 1], [0.55 0.05 0.05; 1 0.55 0.45], linspace(0, 1, numel(ua))');
for k = 1:numel(ua)
    sk = find(fcd & S.cle_animal == ua(k) & isfinite(S.z)); [~, o] = sort(S.age(sk)); sk = sk(o);
    plot(ax, S.age(sk), S.z(sk), '-o', 'Color', cm(k, :), 'MarkerFaceColor', cm(k, :), 'MarkerSize', 4);
end
couv = isfinite(ref_m);
if any(couv), xline(ax, grille(find(couv, 1)), ':'); xline(ax, grille(find(couv, 1, 'last')), ':'); end
ax.XLim = xl; xlabel(ax, 'Age (postnatal days)'); ylabel(ax, 'robust z vs age-matched sham'); grid(ax, 'on');
title(ax, sprintf('C - FCD sessions vs age-matched sham (%d/%d sessions with a sham reference); grey = |z|<2', ...
    sum(isfinite(S.z)), sum(fcd)), 'FontWeight', 'normal', 'FontSize', 10);
exportgraphics(fig, fullfile(dl, sprintf('long_%s.png', mesure)), 'Resolution', 100);
close(fig);
writetable(S(:, {'groupe', 'lignee', 'animal', 'date', 'tseries', 'age', 'fs', 'n_cell', 'y', 'q1', 'q3', 'z'}), ...
    fullfile(dl, sprintf('long_%s_sessions.csv', mesure)), 'Delimiter', ';');
fprintf('%s : %s\n%s\n', mesure, fullfile(dl, sprintf('long_%s.png', mesure)), txt_lme);
end

function bande(ax, x, lo, hi, c)
% bande par segments continus (trous là où la référence manque)
k = isfinite(lo) & isfinite(hi);
d = diff([0 k 0]); a = find(d == 1); b = find(d == -1) - 1;
for i = 1:numel(a)
    j = a(i):b(i);
    if numel(j) == 1, j = [j j]; end
    fill(ax, [x(j) fliplr(x(j))], [lo(j) fliplr(hi(j))], c, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
end
