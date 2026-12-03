function test_leo_cascade_findpeaks(dossier, modele, n_par_niveau)
%TEST_LEO_CASCADE_FINDPEAKS  (30 nov. 2026, demandé par l'utilisateur)
%   Test sur les données de Léo (suite2p, Fall.mat) : fluorescence F des
%   iscell -> dF/F0 comme le pipeline (percentile 10 glissant sur 120 s,
%   pas de neuropile retiré, comme A108), puis
%     - pics findpeaks « d'avant » : Savitzky-Golay ordre 3 / 7 images,
%       proéminence >= 3,09 x bruit (1,4826 MAD(diff)/sqrt 2), MPD 2 ;
%     - CASCADE (modèle GC8m 7,5 Hz 100 ms) sur dF/F0 non lissé ;
%       événement = suite d'images > 0,1 PA/image, taille = somme.
%   Pas de vitesse chez Léo : toutes les images comptent comme repos.
%   Cellules classées par le bruit au sens de CASCADE (médiane |diff| /
%   sqrt(fs), en %) : faible <= p20, moyen p40-p60, fort >= p80 ;
%   n_par_niveau cellules tirées au hasard (graine 1), une image par cellule
%   (style figure_traces_cascade). Écrit dans <dossier>\comparaison_cascade_findpeaks.

if nargin < 1, dossier = 'D:\leo\08-04-2026'; end
if nargin < 2, modele = 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise'; end
if nargin < 3, n_par_niveau = 20; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '1_fonctionnel'));

S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1);
F = double(S.F(garde, :));
[N, T] = size(F);
fprintf('%d iscell, %d images, fs = %.3f Hz\n', N, T, fs);

% ---------- dF/F0 et findpeaks (comme preprocessing_7, sans bad frames)
DFF0 = baseline_calculation_glissante2(F, [], fs);
Tr = sgolayfilt(DFF0', 3, 7)';
WinRest = 1:T;
[Raster, locs_fp, th, prom_fp] = transient_detection_shot_theta2(Tr, 2, 3.09, WinRest, DFF0);
bruit_pipeline = th / 3.09;

% ---------- CASCADE
sortie = fullfile(dossier, 'comparaison_cascade_findpeaks');
if ~isfolder(sortie), mkdir(sortie); end
sp = cascade_spikes(DFF0, struct('cascade_modele', modele), ...
    fullfile(sortie, ['cascade_' modele '.mat']));
sp(isnan(sp)) = 0;
ev = cell(N, 1);
for i = 1:N
    a = sp(i, :) > 0.1;
    dd = diff([false a false]); deb = find(dd == 1); fin = find(dd == -1) - 1;
    pic = zeros(size(deb)); taille = pic;
    for e = 1:numel(deb)
        seg = sp(i, deb(e):fin(e)); taille(e) = sum(seg);
        [~, k] = max(seg); pic(e) = deb(e) + k - 1;
    end
    ev{i} = [pic; taille];
end

% ---------- bruit CASCADE et niveaux
bruit = 100 * median(abs(diff(DFF0, 1, 2)), 2) / sqrt(fs);
q = prctile(bruit, [20 40 60 80]);
niveaux = {'faible', bruit <= q(1); 'moyen', bruit >= q(2) & bruit <= q(3); 'fort', bruit >= q(4)};

% ---------- tableau par cellule (taux et concordance à +- 2 images)
duree_min = T / fs / 60;
tol = 2;
n_fp = cellfun(@numel, locs_fp(:));
n_c1 = cellfun(@(x) sum(x(2, :) >= 1), ev);
n_tot = cellfun(@(x) size(x, 2), ev);
fp_retrouves = nan(N, 1); c1_retrouves = nan(N, 1);
for i = 1:N
    lf = locs_fp{i}; lc = ev{i}(1, ev{i}(2, :) >= 1);
    if ~isempty(lf), fp_retrouves(i) = mean(arrayfun(@(t) any(abs(ev{i}(1, :) - t) <= tol), lf)); end
    if ~isempty(lc), c1_retrouves(i) = mean(arrayfun(@(t) any(abs(lf - t) <= tol), lc)); end
end
niveau = strings(N, 1); niveau(:) = "autre";
for c = 1:3, niveau(niveaux{c, 2}) = niveaux{c, 1}; end
R = table(garde - 1, bruit, bruit_pipeline(:), n_fp / duree_min, n_c1 / duree_min, n_tot / duree_min, ...
    sum(sp, 2) / duree_min, fp_retrouves, c1_retrouves, niveau, ...
    'VariableNames', {'roi_suite2p', 'bruit_cascade', 'bruit_pipeline', 'findpeaks_par_min', ...
    'cascade_ev1_par_min', 'cascade_ev_tous_par_min', 'cascade_PA_par_min', ...
    'frac_findpeaks_avec_cascade', 'frac_cascade1_avec_findpeaks', 'niveau_bruit'});
writetable(R, fullfile(sortie, 'comparaison_par_cellule.csv'));
save(fullfile(sortie, 'resultats.mat'), 'R', 'locs_fp', 'prom_fp', 'ev', 'garde', 'fs', 'modele', 'q', '-v7.3');

% ---------- résumé console
fprintf('Bruit CASCADE : médiane %.2f, p20 %.2f, p80 %.2f\n', median(bruit), q(1), q(4));
fprintf('%-7s | n | findpeaks/min | CASCADE ev>=1/min | PA/min | %%fp avec CASCADE | %%CASCADE avec fp\n', 'niveau');
for c = [1:3 0]
    if c == 0, m = true(N, 1); nm = 'tous'; else, m = niveaux{c, 2}; nm = niveaux{c, 1}; end
    fprintf('%-7s | %d | %.2f | %.2f | %.2f | %.0f | %.0f\n', nm, sum(m), median(R.findpeaks_par_min(m)), ...
        median(R.cascade_ev1_par_min(m)), median(R.cascade_PA_par_min(m)), ...
        100 * median(R.frac_findpeaks_avec_cascade(m), 'omitnan'), 100 * median(R.frac_cascade1_avec_findpeaks(m), 'omitnan'));
end

% ---------- figures : 1 cellule par image
rng(1);
rouge = [0.85 0.10 0.10]; bleu = [0.10 0.35 0.85]; gris = [0.65 0.65 0.65];
L = round(60 * fs); tt_all = (0:T - 1) / fs;
for c = 1:3
    dsort = fullfile(sortie, ['bruit_' niveaux{c, 1}]);
    if ~isfolder(dsort), mkdir(dsort); end
    cand = find(niveaux{c, 2});
    choix = cand(randperm(numel(cand), min(n_par_niveau, numel(cand))));
    choix = sort(choix);
    for k = 1:numel(choix)
        i = choix(k);
        % fenêtre de 60 s la plus active (findpeaks + CASCADE), hors bords CASCADE
        act = zeros(1, T); act(locs_fp{i}) = 1; act(ev{i}(1, ev{i}(2, :) >= 1)) = act(ev{i}(1, ev{i}(2, :) >= 1)) + 1;
        s = movsum(act, [0 L - 1]); s([1:33, T - L - 33:T]) = -1;
        [~, t0] = max(s); fen = t0:t0 + L - 1; tt = (fen - fen(1)) / fs;

        fig = figure('Visible', 'off', 'Position', [50 50 1700 950], 'Color', 'w');
        tl = tiledlayout(fig, 6, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
        % --- vue d'ensemble
        ax0 = nexttile(tl); hold(ax0, 'on');
        x_all = 100 * DFF0(i, :);
        plot(ax0, tt_all, x_all, 'Color', [0.3 0.3 0.3], 'LineWidth', 0.5);
        yl = [min(x_all) max(x_all)];
        patch(ax0, tt_all(fen([1 end end 1])), yl([1 1 2 2]), [1 0.9 0.5], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
        xlim(ax0, [0 tt_all(end)]); ylim(ax0, yl); ylabel(ax0, 'dF/F (%)');
        ax0.FontSize = 9; ax0.TickDir = 'out'; box(ax0, 'off');
        title(ax0, 'Whole session (yellow = zoom below)', 'FontWeight', 'normal', 'FontSize', 10);
        % --- dF/F zoom
        ax = nexttile(tl, [3 1]); hold(ax, 'on');
        x = 100 * DFF0(i, fen);
        plot(ax, tt, x, 'k', 'LineWidth', 0.9);
        haut = max(x); bas = min(x); marge = 0.25 * (haut - bas);
        l = find(Raster(i, fen));
        plot(ax, tt(l), x(l) + 0.10 * (haut - bas), 'v', 'MarkerSize', 9, 'MarkerFaceColor', rouge, 'MarkerEdgeColor', 'none');
        e = ev{i}; m = find(e(1, :) >= fen(1) & e(1, :) <= fen(end));
        y_ev = haut + 0.18 * (haut - bas);
        for qq = m
            t = (e(1, qq) - fen(1)) / fs;
            if e(2, qq) >= 1, col = bleu; else, col = gris; end
            plot(ax, t, y_ev, 'o', 'MarkerSize', 7, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'none');
            text(ax, t, y_ev + 0.07 * (haut - bas), sprintf('%.1f', e(2, qq)), 'Color', col, ...
                'FontSize', 9, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
        xlim(ax, [0 tt(end)]); ylim(ax, [bas - 0.05 * (haut - bas), haut + 2 * marge]);
        ylabel(ax, 'dF/F (%)'); ax.XTickLabel = []; ax.TickDir = 'out'; ax.FontSize = 10; box(ax, 'off');
        hl = [plot(ax, nan, nan, 'v', 'MarkerSize', 9, 'MarkerFaceColor', rouge, 'MarkerEdgeColor', 'none'), ...
              plot(ax, nan, nan, 'o', 'MarkerSize', 7, 'MarkerFaceColor', bleu, 'MarkerEdgeColor', 'none'), ...
              plot(ax, nan, nan, 'o', 'MarkerSize', 7, 'MarkerFaceColor', gris, 'MarkerEdgeColor', 'none')];
        legend(ax, hl, {'findpeaks (3.09 x noise, MPD 2)', 'CASCADE event >= 1 spike (number = estimated spikes)', ...
            'CASCADE event < 1 spike'}, 'Location', 'northoutside', 'Orientation', 'horizontal', 'FontSize', 10, 'Box', 'off');
        title(ax, sprintf(['ROI %d  -  noise %.2f (CASCADE)  -  findpeaks %.2f/min, CASCADE %.2f events>=1/min, %.2f spikes/min  -  ' ...
            '%.0f%% of findpeaks matched by CASCADE, %.0f%% of CASCADE matched by findpeaks (+-2 frames, whole session)'], ...
            R.roi_suite2p(i), bruit(i), R.findpeaks_par_min(i), R.cascade_ev1_par_min(i), R.cascade_PA_par_min(i), ...
            100 * R.frac_findpeaks_avec_cascade(i), 100 * R.frac_cascade1_avec_findpeaks(i)), 'FontWeight', 'normal', 'FontSize', 10);
        % --- PA estimés
        ax2 = nexttile(tl, [2 1]); hold(ax2, 'on');
        area(ax2, tt, sp(i, fen), 'FaceColor', bleu, 'FaceAlpha', 0.35, 'EdgeColor', bleu);
        xlim(ax2, [0 tt(end)]); ylim(ax2, [0 max(0.5, 1.1 * max(sp(i, fen)))]);
        ylabel(ax2, {'CASCADE', 'spikes/frame'}); xlabel(ax2, 'Time (s)');
        ax2.FontSize = 10; ax2.TickDir = 'out'; box(ax2, 'off');
        title(tl, sprintf('Leo 08-04-2026  -  %s noise (%d/%d)  -  findpeaks vs CASCADE (GC8m 7.5 Hz 100 ms, fs %.2f Hz)', ...
            niveaux{c, 1}, k, numel(choix), fs), 'FontSize', 12);
        exportgraphics(fig, fullfile(dsort, sprintf('bruit_%s_%02d_roi%03d.png', niveaux{c, 1}, k, R.roi_suite2p(i))), 'Resolution', 110);
        close(fig);
    end
end

% ---------- figure résumé
fig = figure('Visible', 'off', 'Position', [100 100 1500 450], 'Color', 'w');
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
ax = nexttile(tl); scatter(ax, R.findpeaks_par_min, R.cascade_ev1_par_min, 15, bruit, 'filled');
mx = max([R.findpeaks_par_min; R.cascade_ev1_par_min]); hold(ax, 'on'); plot(ax, [0 mx], [0 mx], 'k:');
xlabel(ax, 'findpeaks / min'); ylabel(ax, 'CASCADE events >= 1 / min'); cb = colorbar(ax); cb.Label.String = 'noise';
title(ax, 'Rates per cell'); box(ax, 'off');
ax = nexttile(tl); scatter(ax, bruit, R.findpeaks_par_min, 15, rouge, 'filled'); hold(ax, 'on');
scatter(ax, bruit, R.cascade_ev1_par_min, 15, bleu, 'filled');
xline(ax, q([1 4]), ':'); xlabel(ax, 'noise (CASCADE)'); ylabel(ax, 'events / min');
legend(ax, {'findpeaks', 'CASCADE >= 1'}, 'Box', 'off'); title(ax, 'Rate vs noise'); box(ax, 'off');
ax = nexttile(tl); hold(ax, 'on');
scatter(ax, bruit, 100 * R.frac_findpeaks_avec_cascade, 15, rouge, 'filled');
scatter(ax, bruit, 100 * R.frac_cascade1_avec_findpeaks, 15, bleu, 'filled');
xlabel(ax, 'noise (CASCADE)'); ylabel(ax, '% matched (+-2 frames)'); ylim(ax, [0 105]);
legend(ax, {'findpeaks found by CASCADE', 'CASCADE >= 1 found by findpeaks'}, 'Box', 'off', 'Location', 'southwest');
title(ax, 'Agreement'); box(ax, 'off');
title(tl, sprintf('Leo 08-04-2026, %d iscell - findpeaks vs CASCADE GC8m 7.5 Hz 100 ms', N));
exportgraphics(fig, fullfile(sortie, 'resume_findpeaks_vs_cascade.png'), 'Resolution', 130);
close(fig);
fprintf('Terminé : %s\n', sortie);
end
