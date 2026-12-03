function test_leo_cascade_calibre(dossier, lambda, mode, reech)
%TEST_LEO_CASCADE_CALIBRE  (1er déc. 2026, demandé par l'utilisateur)
%   Teste cascade_discrets_calibres sur Léo (GC8m 7,5 Hz 100 ms, F0 du
%   pipeline, toutes les images = repos ; caches du contrôle trace inversée).
%   Sorties dans <dossier>\comparaison_cascade_findpeaks\calibre :
%     cellules.csv, résumé dans la console, planches (12 cellules par page,
%     film entier) : vides, exemples (cellules déjà regardées), et 3 pages
%     de cellules tirées au hasard par niveau de bruit.
if nargin < 1 || isempty(dossier), dossier = 'D:\leo\08-04-2026'; end
if nargin < 2 || isempty(lambda), lambda = 0.05; end
if nargin < 3 || isempty(mode), mode = 'taux'; end
% reech (1er déc.) : false (défaut) = traces à fs d'origine, sans rééchantillonnage
if nargin < 4 || isempty(reech), reech = false; end
tag = sprintf('%s%g', mode, lambda);
if ~reech, tag = [tag '_sansreech']; end   % 'taux' : faux par min ; 'fdr' : faux / vrais
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '1_fonctionnel'));
base = fullfile(dossier, 'comparaison_cascade_findpeaks');
modele = 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise';
sortie = fullfile(base, 'calibre'); if ~isfolder(sortie), mkdir(sortie); end

S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1); roi = garde - 1;
DFF0 = baseline_calculation_glissante2(double(S.F(garde, :)), [], fs);
[N, T] = size(DFF0);
pics = transient_detection_shot_theta2(sgolayfilt(DFF0', 3, 7)', 2, 3.09, 1:T, DFF0);

if reech, hz = 7.5; sh = '_7.5Hz'; dci = fullfile(base, 'controle_inverse', modele);
else, hz = []; sh = ''; dci = fullfile(base, 'controle_inverse', [modele '_sans_reech']); end
[n_cal, info] = cascade_discrets_calibres(DFF0, fs, struct('modele', modele, 'hz', hz, ...
    'dossier', dci, 'mode', mode, 'lambda', lambda, 'alpha', lambda));
% PA bruts (même cache), aux images d'origine
C = load(fullfile(dci, 'reel', ['cascade_discrets_' modele sh '.mat']), 'n_pa');
t0 = (0:T - 1) / fs;
if reech
    t_r = 0:1 / 7.5:t0(end); io = min(T, round(t_r * fs) + 1);
    n_brut = full(double(C.n_pa) * sparse(1:numel(io), io, 1, numel(io), T));
else
    n_brut = double(C.n_pa);
end

mins = T / fs / 60;
bruit = 100 * median(abs(diff(DFF0, 1, 2)), 2) / sqrt(fs);
R = table(roi, bruit, sum(pics, 2) / mins, sum(n_brut > 0, 2) / mins, sum(n_cal > 0, 2) / mins, ...
    sum(n_brut, 2) / mins, sum(n_cal, 2) / mins, info.seuil_masse, info.faux_par_min_estime, info.evenements_gardes / mins, ...
    'VariableNames', {'roi_suite2p', 'bruit', 'findpeaks_min', 'images_PA_brut_min', 'images_PA_calibre_min', ...
    'PA_brut_min', 'PA_calibre_min', 'seuil_masse', 'faux_par_min_estime', 'evenements_min'});
writetable(R, fullfile(sortie, ['cellules_' tag '.csv']));

fprintf('%s : validation croisée (moitié test) : faux %.3f et %.3f /min/cellule ; faux/vrais %.1f %% et %.1f %%\n', ...
    tag, info.vc_faux_par_min, 100 * info.vc_faux_sur_vrais);
fprintf('événements gardés/min : med %.2f\n', median(R.evenements_min));
fprintf('seuil de masse : med %.2f [p10 %.2f p90 %.2f], %d cellules sans événement fiable (seuil infini)\n', ...
    median(R.seuil_masse(isfinite(R.seuil_masse))), prctile(R.seuil_masse(isfinite(R.seuil_masse)), [10 90]), sum(~isfinite(R.seuil_masse)));
bornes = [0 4 5 6 8 Inf];
fprintf('bruit | n | findpeaks/min | images PA/min brut -> calibré | PA/min brut -> calibré | seuil med\n');
for b = 1:numel(bornes) - 1
    m = R.bruit >= bornes(b) & R.bruit < bornes(b + 1);
    if ~any(m), continue; end
    fprintf('%g-%g | %d | %.2f | %.1f -> %.2f | %.1f -> %.2f | %.2f\n', bornes(b), bornes(b + 1), sum(m), median(R.findpeaks_min(m)), ...
        median(R.images_PA_brut_min(m)), median(R.images_PA_calibre_min(m)), median(R.PA_brut_min(m)), median(R.PA_calibre_min(m)), ...
        median(R.seuil_masse(m), 'omitnan'));
end
for r = [449 243 122 302 354 358 18 28]
    i = find(roi == r);
    fprintf('ROI %d : seuil %.2f | images PA/min %.1f -> %.2f | findpeaks %.2f\n', r, R.seuil_masse(i), R.images_PA_brut_min(i), R.images_PA_calibre_min(i), R.findpeaks_min(i));
end

% ---------- planches
vides = [122 243 264 290 302 314 320 361 364 367 379 392 418 432 449];
exemples = [449 243 122 302 264 367 354 358 18 28 19 308];
[~, iv] = ismember(vides, roi); [~, ie] = ismember(exemples, roi);
rng(1); q = prctile(bruit, [20 40 60 80]);
alea = {};
niv = {'faible', find(bruit <= q(1)); 'moyen', find(bruit >= q(2) & bruit <= q(3)); 'fort', find(bruit >= q(4))};
for c = 1:3, x = niv{c, 2}; alea{c} = sort(x(randperm(numel(x), 12))); end %#ok<AGROW>
pages = {'vides', iv; 'exemples', ie; 'hasard_bruit_faible', alea{1}; 'hasard_bruit_moyen', alea{2}; 'hasard_bruit_fort', alea{3}};
for p = 1:size(pages, 1)
    planche(pages{p, 2}, DFF0, pics, n_brut, n_cal, R, t0, mins, tag, ...
        fullfile(sortie, sprintf('%s_%s.png', pages{p, 1}, tag)), strrep(pages{p, 1}, '_', ' '));
end
end

function planche(idx, DFF0, pics, n_brut, n_cal, R, t0, mins, tag, fichier, nom)
fig = figure('Color', 'w', 'Position', [20 20 3000 2100], 'Visible', 'off');
tl = tiledlayout(fig, numel(idx), 1, 'TileSpacing', 'tight', 'Padding', 'compact');
for k = 1:numel(idx)
    i = idx(k);
    ax = nexttile(tl); hold(ax, 'on');
    x = DFF0(i, :); x = (x - min(x)) / (max(x) - min(x));
    plot(ax, t0, 1.75 + 2.2 * x, 'k-', 'LineWidth', 0.35);
    j = find(pics(i, :));
    plot(ax, [t0(j); t0(j)], repmat([1.25; 1.6], 1, numel(j)), '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1);
    j = find(n_brut(i, :) > 0); h = min(0.5, 0.15 * n_brut(i, j));
    plot(ax, [t0(j); t0(j)], [0.65 + zeros(1, numel(j)); 0.65 + h], '-', 'Color', [0.93 0.60 0.05], 'LineWidth', 1);
    j = find(n_cal(i, :) > 0); h = min(0.5, 0.15 * n_cal(i, j));
    plot(ax, [t0(j); t0(j)], [zeros(1, numel(j)); h], '-', 'Color', [0.10 0.45 0.80], 'LineWidth', 1.3);
    ax.YLim = [-0.05 4.0]; ax.XLim = [0 t0(end)]; ax.YTick = []; ax.FontSize = 8; box(ax, 'off');
    ylabel(ax, sprintf('ROI %d', R.roi_suite2p(i)), 'Rotation', 0, 'HorizontalAlignment', 'right', 'FontSize', 9);
    text(ax, t0(end), 3.95, sprintf('  noise %.1f | peaks %.1f/min | CASCADE raw %.1f fr/min -> calibrated %.2f fr/min (mass threshold %.2f)', ...
        R.bruit(i), R.findpeaks_min(i), R.images_PA_brut_min(i), R.images_PA_calibre_min(i), R.seuil_masse(i)), ...
        'FontSize', 8, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
    if k < numel(idx), ax.XTickLabel = {}; else, xlabel(ax, 'Time (s)'); end
end
title(tl, sprintf(['Leo 08-04-2026 - %s - whole movie (%.0f min). black: dF/F; grey: findpeaks; orange: CASCADE GC8m 7.5 Hz 100 ms raw; ' ...
    'blue: calibrated on the inverted trace (%s)'], nom, mins, tag), 'FontSize', 12);
exportgraphics(fig, fichier, 'Resolution', 110);
close(fig);
end
