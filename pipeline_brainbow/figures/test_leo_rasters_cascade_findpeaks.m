function test_leo_rasters_cascade_findpeaks(dossier, n_par_niveau, rois, modele, f0, reech)
%TEST_LEO_RASTERS_CASCADE_FINDPEAKS  (30 nov. 2026, demandé par l'utilisateur)
%   rois (facultatif, numéros suite2p comptés depuis 0) : seulement ces ROI,
%   figures dans <sortie>\roi_choisies.
%   modele (facultatif) : modèle CASCADE 7,5 Hz ; f0 (facultatif) :
%   'percentile10' (défaut, pipeline) ou 'mediane30' (médiane glissante de F
%   sur 30 s). Hors défauts, sorties suffixées et caches CASCADE à part.
%   Même mise en page que comparer_modeles_10neurones.m (figures neurone_*) :
%   pour chaque cellule, trace dF/F0 + une ligne de traits par détection
%   (hauteur = nombre de PA à l'image), sur 4 min (fenêtre la plus active
%   pour CASCADE), puis 10 min autour (bande jaune).
%   Détections : pics findpeaks d'origine (SG 3/7, proéminence >= 3,09 x
%   bruit, MPD 2) et PA discrets CASCADE GC8m 7,5 Hz 100 ms (dF/F0
%   rééchantillonné à 7,5 Hz puis PA ramenés aux images d'origine, comme
%   dans le pipeline).
%   Cellules : au moins 30 images avec >= 1 PA ; bruit CASCADE faible
%   (<= p20), moyen (p40-p60), fort (>= p80) ; n_par_niveau tirées au
%   hasard par niveau (graine 1). Données de Léo : Fall.mat, iscell.

if nargin < 1 || isempty(dossier), dossier = 'D:\leo\08-04-2026'; end
if nargin < 2 || isempty(n_par_niveau), n_par_niveau = 20; end
if nargin < 3, rois = []; end
if nargin < 5 || isempty(f0), f0 = 'percentile10'; end
% reech (1er déc.) : false (défaut) = traces à fs d'origine données telles
% quelles au modèle ; true = rééchantillonnage à 7,5 Hz (ancienne version,
% à éviter : l'interpolation sous-estime le bruit)
if nargin < 6 || isempty(reech), reech = false; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '1_fonctionnel'));
defaut = 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise';
if nargin < 4 || isempty(modele), modele = defaut; end
tok = regexp(modele, '^(\w+?)_EXC_([\d.]+)Hz_smoothing(\d+)ms', 'tokens', 'once');
etiquette_modele = sprintf('%s Hz %s, %s ms', tok{2}, tok{1}, tok{3});
if strcmp(modele, defaut), suf = ''; else, suf = ['_' tok{1} '_' tok{3} 'ms']; end
if ~strcmp(f0, 'percentile10'), suf = [suf '_F0' f0]; end
if ~reech, suf = [suf '_sansreech']; end
sortie = fullfile(dossier, 'comparaison_cascade_findpeaks');
if ~isfolder(sortie), mkdir(sortie); end

S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1);
F = double(S.F(garde, :));
[N, T] = size(F);

% ---------- dF/F0, findpeaks (toute la session, pas de vitesse)
if strcmp(f0, 'mediane30')
    Fzero = movmedian(F, round(30 * fs), 2);
    DFF0 = (F - Fzero) ./ Fzero;
    [~, Fref] = baseline_calculation_glissante2(F, [], fs);
    nom_ref = 'pipeline F0 (10th percentile, 120 s), for reference';
else
    [DFF0, Fzero] = baseline_calculation_glissante2(F, [], fs);
    Fref = movmedian(F, round(30 * fs), 2);
    nom_ref = 'running median of F (30 s), for reference';
end
dcache = sortie;
if ~strcmp(f0, 'percentile10'), dcache = fullfile(sortie, ['cache_F0' f0]); end
if ~reech, dcache = fullfile(dcache, 'cache_sans_reech'); end
if ~isfolder(dcache), mkdir(dcache); end
Tr = sgolayfilt(DFF0', 3, 7)';
[pics, ~, th] = transient_detection_shot_theta2(Tr, 2, 3.09, 1:T, DFF0);

% ---------- CASCADE, PA discrets à 7,5 Hz ramenés aux images d'origine
o = struct('cascade_modele', modele, 'cascade_graine', 1, 'cascade_processus', 24);
if reech, o.cascade_reechantillonnage_Hz = 7.5; sh = '_7.5Hz'; else, sh = ''; end
[~, ~, ~, ~, ~, info] = transient_detection_cascade_discrets(DFF0, 1:T, [dcache filesep], fs, o);
C = load(fullfile(dcache, ['cascade_discrets_' modele sh '.mat']), 'n_pa');
t0 = (0:T - 1) / fs;
if reech
    t_r = 0:1 / 7.5:t0(end);
    io = min(T, round(t_r * fs) + 1);
    n_pa = full(double(C.n_pa) * sparse(1:numel(io), io, 1, numel(io), T));
else
    t_r = t0; n_pa = double(C.n_pa);
end
% probabilités (spike_prob, PA estimés par image à 7,5 Hz), pour les figures du film entier
Cp = load(fullfile(dcache, ['cascade_' modele sh '.mat']), 'spike_prob');
sp75 = double(Cp.spike_prob);

% ---------- bruit et choix des cellules
bruit = 100 * median(abs(diff(DFF0, 1, 2)), 2) / sqrt(fs);
q = prctile(bruit, [20 40 60 80]);
actives = sum(n_pa > 0, 2) >= 30;
niveaux = {'faible', bruit <= q(1); 'moyen', bruit >= q(2) & bruit <= q(3); 'fort', bruit >= q(4)};

% ---------- tableau par cellule
duree_min = T / fs / 60; tol = 2;
fp_vus = nan(N, 1); c_vus = nan(N, 1);
for i = 1:N
    lf = find(pics(i, :)); lc = find(n_pa(i, :) > 0);
    if ~isempty(lf), fp_vus(i) = mean(arrayfun(@(t) any(abs(lc - t) <= tol), lf)); end
    if ~isempty(lc), c_vus(i) = mean(arrayfun(@(t) any(abs(lf - t) <= tol), lc)); end
end
niveau = repmat("autre", N, 1);
for c = 1:3, niveau(niveaux{c, 2}) = niveaux{c, 1}; end
R = table(garde - 1, bruit, th(:) / 3.09, sum(pics, 2) / duree_min, sum(n_pa > 0, 2) / duree_min, ...
    sum(n_pa, 2) / duree_min, fp_vus, c_vus, actives, niveau, 'VariableNames', ...
    {'roi_suite2p', 'bruit_cascade', 'bruit_pipeline', 'findpeaks_par_min', 'images_PA_par_min', ...
    'PA_par_min', 'frac_findpeaks_avec_PA', 'frac_images_PA_avec_findpeaks', 'au_moins_30_images_PA', 'niveau_bruit'});
writetable(R, fullfile(sortie, ['comparaison_par_cellule_PA_discrets' suf '.csv']));

fprintf('Bruit CASCADE : médiane %.2f, p20 %.2f, p80 %.2f ; %d/%d cellules avec >= 30 images à PA\n', ...
    median(bruit), q(1), q(4), sum(actives), N);
fprintf('niveau | n actives | findpeaks/min | images PA/min | PA/min | %%fp avec PA | %%images PA avec fp\n');
for c = [1:3 0]
    if c == 0, m = true(N, 1); nm = 'tous'; else, m = niveaux{c, 2}; nm = niveaux{c, 1}; end
    fprintf('%s | %d/%d | %.2f | %.2f | %.2f | %.0f | %.0f\n', nm, sum(m & actives), sum(m), ...
        median(R.findpeaks_par_min(m)), median(R.images_PA_par_min(m)), median(R.PA_par_min(m)), ...
        100 * median(fp_vus(m), 'omitnan'), 100 * median(c_vus(m), 'omitnan'));
end

% ---------- figures
etiquettes = {'peaks (original)', etiquette_modele};
couleurs = [0.3 0.3 0.3; 0.93 0.69 0.13];
nf = round(240 * fs); nl_long = round(600 * fs);
rng(1);
if isempty(rois), liste_niveaux = 1:3; else, liste_niveaux = 0; end
for c = liste_niveaux
    if c == 0
        dsort = fullfile(sortie, 'roi_choisies');
        [ok, choix] = ismember(rois, R.roi_suite2p);
        if any(~ok), warning('ROI pas iscell : %s', mat2str(rois(~ok))); end
        choix = choix(ok);
    else
        dsort = fullfile(sortie, ['bruit_' niveaux{c, 1}]);
        cand = find(niveaux{c, 2} & actives);
        choix = sort(cand(randperm(numel(cand), min(n_par_niveau, numel(cand)))));
    end
    if ~isfolder(dsort), mkdir(dsort); end
    for k = 1:numel(choix)
        i = choix(k);
        if c == 0, nom_niv = char(R.niveau_bruit(i)); else, nom_niv = niveaux{c, 1}; end
        lignes = {pics(i, :), n_pa(i, :)};
        cumul = movsum(n_pa(i, :), [0 nf - 1], 'Endpoints', 'discard');
        [~, d0] = max(cumul);
        fen = d0:min(T, d0 + nf - 1);
        fen_l = fenetre_autour(fen, nl_long, T);
        fig = figure('Color', 'w', 'Position', [50 50 1500 800], 'Visible', 'off');
        tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
        ax = nexttile(tl);
        dessiner(ax, DFF0(i, :), lignes, fen, fs, couleurs, etiquettes);
        xlabel(ax, 'Time (s)');
        title(ax, sprintf('%.0f min (most active window)', numel(fen) / fs / 60), 'FontWeight', 'normal');
        ax = nexttile(tl);
        dessiner(ax, DFF0(i, :), lignes, fen_l, fs, couleurs, etiquettes);
        bande(ax, fen, fs);
        xlabel(ax, 'Time (s)');
        title(ax, sprintf('%.0f min around it (yellow: the window above)', numel(fen_l) / fs / 60), 'FontWeight', 'normal');
        title(tl, {sprintf('Leo 08-04-2026 - %s noise (%d/%d) - ROI %d, CASCADE noise level %.2f. Tick height = number of spikes at that frame', ...
            nom_niv, k, numel(choix), R.roi_suite2p(i), bruit(i)), ...
            sprintf('Whole session: peaks %.2f/min, CASCADE %.2f frames with spikes/min (%.2f spikes/min); %.0f%% of peaks with CASCADE spikes, %.0f%% of CASCADE frames with a peak (+-2 frames)', ...
            R.findpeaks_par_min(i), R.images_PA_par_min(i), R.PA_par_min(i), 100 * fp_vus(i), 100 * c_vus(i))}, 'FontSize', 11);
        exportgraphics(fig, fullfile(dsort, sprintf('bruit_%s_%02d_roi%03d%s.png', nom_niv, k, R.roi_suite2p(i), suf)), 'Resolution', 130);
        close(fig);
        if c == 0
            % 30 nov. : tout le film sur une ligne
            % + panneau des probabilités CASCADE (spike_prob à 7,5 Hz)
            fig = figure('Color', 'w', 'Position', [20 50 3200 1150], 'Visible', 'off');
            tl = tiledlayout(fig, 5, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
            % F brut et F0 (percentile 10 glissant, celui du pipeline)
            if strcmp(f0, 'mediane30'), nom_f0 = 'F0 used here: running median of F (30 s)'; else, nom_f0 = 'F0 used here (pipeline: 10th percentile, 120 s sliding)'; end
            ax0 = nexttile(tl, [2 1]); hold(ax0, 'on');
            plot(ax0, (0:T - 1) / fs, F(i, :), 'Color', [0.35 0.35 0.35], 'LineWidth', 0.4);
            plot(ax0, (0:T - 1) / fs, Fzero(i, :), 'r-', 'LineWidth', 2);
            plot(ax0, (0:T - 1) / fs, Fref(i, :), 'b-', 'LineWidth', 1.2);
            legend(ax0, {'F (raw, suite2p)', nom_f0, nom_ref}, ...
                'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 10);
            ylabel(ax0, 'F (a.u.)'); ax0.XTickLabel = {}; ax0.FontSize = 9; ax0.TickDir = 'out'; box(ax0, 'off');
            xlim(ax0, [0 (T - 1) / fs]);
            ax = nexttile(tl, [2 1]);
            dessiner(ax, DFF0(i, :), lignes, 1:T, fs, couleurs, etiquettes, [min(DFF0(i, :)) max(DFF0(i, :))]);
            ax.XTickLabel = {};
            ax2 = nexttile(tl);
            p = sp75(i, :); p(isnan(p)) = 0;
            area(ax2, t_r, p, 'FaceColor', [0.93 0.69 0.13], 'FaceAlpha', 0.5, 'EdgeColor', [0.80 0.55 0.05]);
            xlim(ax2, ax.XLim); ylim(ax2, [0 max(0.5, 1.05 * max(p))]);
            ylabel(ax2, {'CASCADE', 'spike prob.', '(spikes/frame)'}); xlabel(ax2, 'Time (s)');
            ax2.FontSize = 9; ax2.TickDir = 'out'; box(ax2, 'off');
            linkaxes([ax0 ax ax2], 'x');
            title(tl, {sprintf('Leo 08-04-2026 - ROI %d, CASCADE noise level %.2f - whole movie (%.1f min). Tick height = number of spikes', ...
                R.roi_suite2p(i), bruit(i), T / fs / 60), ...
                sprintf('peaks %.2f/min, CASCADE %.2f frames with spikes/min (%.2f spikes/min); %.0f%% of peaks with CASCADE spikes, %.0f%% of CASCADE frames with a peak (+-2 frames)', ...
                R.findpeaks_par_min(i), R.images_PA_par_min(i), R.PA_par_min(i), 100 * fp_vus(i), 100 * c_vus(i))}, 'FontSize', 11);
            exportgraphics(fig, fullfile(dsort, sprintf('film_entier_roi%03d%s.png', R.roi_suite2p(i), suf)), 'Resolution', 130);
            close(fig);
        end
    end
end
fprintf('Terminé : %s\n', sortie);
end

function dessiner(ax, x, lignes, fen, fs, couleurs, etiquettes, echelle)
% trace en haut ; une ligne par détection (trait de hauteur = nombre de PA,
% 1 PA = 0,25 ligne, plafonné à 0,9 ligne), comme comparer_modeles_10neurones
% echelle (facultatif) = [min max] commun à plusieurs panneaux
nl = numel(lignes);
t = (fen - 1) / fs;
if nargin < 8, echelle = [min(x(fen)) max(x(fen))]; end
tr = (x(fen) - echelle(1)) / max(eps, echelle(2) - echelle(1));
hold(ax, 'on');
plot(ax, t, nl + 0.2 + 4 * tr, 'k-', 'LineWidth', 0.6);
for r = 1:nl
    y0 = nl - r;
    n = lignes{r}(fen);
    j = find(n > 0);
    h = min(0.9, 0.25 * n(j));
    X = [t(j); t(j); nan(1, numel(j))];
    Y = [repmat(y0 + 0.05, 1, numel(j)); y0 + 0.05 + h; nan(1, numel(j))];
    plot(ax, X(:), Y(:), '-', 'Color', couleurs(r, :), 'LineWidth', 1.4);
    plot(ax, t([1 end]), [y0 y0], ':', 'Color', [0.85 0.85 0.85]);
end
hold(ax, 'off');
ax.YLim = [-0.1 nl + 4.4]; ax.XLim = t([1 end]);
ax.YTick = (0:nl - 1) + 0.3; ax.YTickLabel = flip(etiquettes);
ax.FontSize = 9; box(ax, 'off');
end

function f = fenetre_autour(fen, n, Nz)
n = min(n, Nz);
d = round(mean(fen([1 end])) - n / 2);
d = min(max(1, d), Nz - n + 1);
f = d:d + n - 1;
end

function bande(ax, fen, fs)
yl = ax.YLim;
t = (fen([1 end]) - 1) / fs;
p = patch(ax, t([1 2 2 1]), yl([1 1 2 2]), [1 0.97 0.75], 'EdgeColor', 'none');
uistack(p, 'bottom');
ax.YLim = yl;
end
