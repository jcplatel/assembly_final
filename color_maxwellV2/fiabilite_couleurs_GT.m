%% =========================================================================
%  FIABILITE_COULEURS_GT (2 déc., demandée par l'utilisateur) — étape 1
%  Score P(couleur MaxwellAuto = couleur GT) par cellule, calibré sur les
%  4 sessions avec GT, validé en laissant une session de côté (LOSO).
%  Population : cellules que le triangle colore (classe_triangle 1-6), hors
%  noires pour d'autres raisons que la marge (rejets d'intensité, masques
%  trop gros). Bonne = classe_triangle == GT (GT noire = fausse).
%  Indices : indices_fiabilite_couleur. Rien n'est écrit dans data.
%  Sorties : E:\Data\Aurelie\analysis\Final\couleurs_fiabilite\
%  =========================================================================
racine = 'C:\Users\jcplatel\Desktop\matlab\assembly_final';
addpath(fullfile(racine, 'color_maxwellV2'), fullfile(racine, 'pipeline_brainbow', 'utilitaires'));
sortie = 'E:\Data\Aurelie\analysis\Final\couleurs_fiabilite';
if ~isfolder(sortie), mkdir(sortie); end
sessions = {
    'E:\Data\Aurelie\data\nocues\444119\220919_plane0', '444119 220919'
    'E:\Data\Aurelie\data\nocues\444119\220923_plane0', '444119 220923'
    'E:\Data\Aurelie\data\nocues\444175\221125_plane0', '444175 221125'
    'E:\Data\Aurelie\data\cues\all\411582\230331_plane0', '411582 230331 (bruitée)'};
ns = size(sessions, 1);
marge_min = 0.05;

%% indices (cache)
f_cache = fullfile(sortie, 'indices_GT.mat');
if isfile(f_cache)
    load(f_cache, 'Ts');
else
    Ts = cell(ns, 1);
    for s = 1:ns
        T = indices_fiabilite_couleur(sessions{s, 1}, 200, 1);
        g = load(fullfile(sessions{s, 1}, 'colorcell_GT.mat'), 'colorcell');
        g = double(g.colorcell(:));
        assert(numel(g) == height(T), '%s : GT %d, cellules %d', sessions{s, 2}, numel(g), height(T));
        T.GT = g; T.session = repmat(s, height(T), 1);
        fprintf('%s : %d cellules, écart max valeurs ROI vs details = %.2g\n', sessions{s, 2}, ...
            height(T), T.Properties.UserData.ecart_max_valeurs_ROI);
        Ts{s} = T;
    end
    save(f_cache, 'Ts', 'sessions');
end
A = vertcat(Ts{:});
writetable(A, fullfile(sortie, 'indices_GT.csv'));

%% population, issue
noire_autre = A.colorcell_auto == 8 & ~(isnan(A.marge) | A.marge < marge_min);
pop = A.classe_triangle >= 1 & A.classe_triangle <= 6 & ~noire_autre;
A = A(pop, :);
A.y = double(A.classe_triangle == A.GT);
A.log_contam = log1p(A.contamination);
A.log_npix = log(A.n_pixels);
noms = {'marge', 'p_boot', 'dist_anneau', 'contraste', 'log_contam', 'dispersion', 'log_somme', 'log_npix'};
fprintf('GT : valeurs %s\n', mat2str(unique(vertcat(Ts{:}).GT)'));

%% LOSO
score = nan(height(A), 1); score_m = nan(height(A), 1);
for s = 1:ns
    tr = A.session ~= s; te = ~tr;
    [Xtr, mu, sd, med] = preparer(A(tr, :), noms, [], [], []);
    Xte = preparer(A(te, :), noms, mu, sd, med);
    mdl = fitglm(Xtr, A.y(tr), 'Distribution', 'binomial');
    score(te) = predict(mdl, Xte);
    mdl_m = fitglm(Xtr(:, 1), A.y(tr), 'Distribution', 'binomial');
    score_m(te) = predict(mdl_m, Xte(:, 1));
end
A.score = score; A.score_marge = score_m;

%% résumé par session
res = table();
for s = 1:ns
    B = A(A.session == s, :);
    garde = B.marge >= marge_min; n_g = nnz(garde);
    [~, o] = sort(B.score, 'descend'); top = false(height(B), 1); top(o(1:n_g)) = true;
    r = table();
    r.session = string(sessions{s, 2});
    r.n_colorees_triangle = height(B);
    r.accord_toutes = mean(B.y);
    r.n_gardees_marge = n_g;
    r.accord_marge = mean(B.y(garde));
    r.accord_score_meme_n = mean(B.y(top));
    r.AUC_marge = auc(B.y, B.marge);
    r.AUC_score = auc(B.y, B.score);
    r.Brier_marge = mean((B.score_marge - B.y).^2);
    r.Brier_score = mean((B.score - B.y).^2);
    r.score_moyen = mean(B.score);
    res = [res; r]; %#ok<AGROW>
end
writetable(res, fullfile(sortie, 'resume_fiabilite.csv'));
disp(res);

% AUC univariées
U = nan(ns, numel(noms));
for s = 1:ns
    B = A(A.session == s, :);
    for f = 1:numel(noms), v = B.(noms{f}); ok = isfinite(v); U(s, f) = auc(B.y(ok), v(ok)); end
end
Ut = array2table(U, 'VariableNames', noms, 'RowNames', sessions(:, 2));
writetable(Ut, fullfile(sortie, 'AUC_univariees.csv'), 'WriteRowNames', true);
disp(Ut);

% calibration (LOSO, toutes sessions)
bords = [0 0.5 0.7 0.8 0.9 0.95 1];
cal = table();
for i = 1:numel(bords) - 1
    m = A.score >= bords(i) & A.score < bords(i + 1) + (i == numel(bords) - 1) * 1e-9;
    cal = [cal; table(bords(i), bords(i + 1), nnz(m), mean(A.score(m)), mean(A.y(m)), ...
        'VariableNames', {'de', 'a', 'n', 'predit', 'observe'})]; %#ok<AGROW>
end
writetable(cal, fullfile(sortie, 'calibration_LOSO.csv'));
disp(cal);

% modèle final (4 sessions) pour l'étape 2
[X, mu, sd, med] = preparer(A, noms, [], [], []);
mdl = fitglm(X, A.y, 'Distribution', 'binomial');
coefs = mdl.Coefficients; coefs.Properties.RowNames = [{'constante'}, noms];
disp(coefs);
modele = struct('noms', {noms}, 'mu', mu, 'sd', sd, 'mediane', med, 'beta', mdl.Coefficients.Estimate, ...
    'date', datestr(now, 'yyyy-mm-dd'), 'sessions', {sessions(:, 2)}, ...
    'note', 'X = (indice - mu) ./ sd, NaN -> mediane ; log_contam = log1p(contamination), log_npix = log(n_pixels)'); %#ok<DATST,TNOW1>
save(fullfile(sortie, 'modele_fiabilite.mat'), 'modele', 'coefs');
writetable(A, fullfile(sortie, 'scores_GT.csv'));

%% figures
fig = figure('Visible', 'off', 'Position', [50 50 1500 820], 'Color', 'w');
tl = tiledlayout(fig, 2, 4, 'TileSpacing', 'compact');
for s = 1:ns
    nexttile(tl); hold on
    B = A(A.session == s, :);
    courbe(B.y, B.marge, [0.5 0.5 0.5]); courbe(B.y, B.score, [0.85 0.2 0.1]);
    xline(nnz(B.marge >= marge_min) / height(B), ':k');
    title(sessions{s, 2}); xlabel('fraction of cells kept'); ylabel('agreement with GT'); ylim([0.4 1]);
    if s == 1, legend({'margin', 'reliability score (LOSO)', 'margin \geq 0.05'}, 'Location', 'southwest'); end
end
nexttile(tl, [1 2]); hold on
plot([0 1], [0 1], ':k');
c = lines(ns);
for s = 1:ns
    B = A(A.session == s, :); [p, o] = binner(B.score, B.y);
    plot(p, o, '-o', 'Color', c(s, :), 'MarkerFaceColor', c(s, :));
end
xlabel('predicted P(correct) (LOSO)'); ylabel('observed agreement'); title('Calibration'); axis([0.3 1 0.3 1]); axis square
legend([{'identity'}, sessions(:, 2)'], 'Location', 'southeast');
nexttile(tl, [1 2]);
bar(U'); set(gca, 'XTickLabel', strrep(noms, '_', '\_')); yline(0.5, ':k'); ylim([0.2 1]);
ylabel('AUC (correct vs wrong)'); title('Single-index AUC per session');
exportgraphics(fig, fullfile(sortie, 'fiabilite_couleurs_GT.png'), 'Resolution', 150);
close(fig);
fprintf('FIN\n');


function [X, mu, sd, med] = preparer(T, noms, mu, sd, med)
X = zeros(height(T), numel(noms));
for f = 1:numel(noms), X(:, f) = T.(noms{f}); end
if isempty(mu)
    med = median(X, 1, 'omitnan');
end
X = fillmissing(X, 'constant', med);
if isempty(mu), mu = mean(X, 1); sd = std(X, 0, 1); sd(sd == 0) = 1; end
X = (X - mu) ./ sd;
end

function a = auc(y, v)
if numel(unique(y)) < 2, a = NaN; return, end
[~, ~, ~, a] = perfcurve(y, v, 1);
end

function courbe(y, v, c)
[~, o] = sort(v, 'descend'); yy = y(o);
f = (1:numel(yy))' / numel(yy);
plot(f, cumsum(yy) ./ (1:numel(yy))', 'Color', c, 'LineWidth', 1.5);
end

function [p, o] = binner(s, y)
q = unique(quantile(s, linspace(0, 1, 6)));
p = []; o = [];
for i = 1:numel(q) - 1
    m = s >= q(i) & s <= q(i + 1);
    if nnz(m) >= 5, p(end + 1) = mean(s(m)); o(end + 1) = mean(y(m)); end %#ok<AGROW>
end
end
