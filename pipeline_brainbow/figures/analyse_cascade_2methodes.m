function T = analyse_cascade_2methodes(dossier_s2p, sortie, fs, nom, toutes)
%ANALYSE_CASCADE_2METHODES  (1er déc. 2026, demandé par l'utilisateur)
%   Les deux détections retenues au test Léo, sur un dossier suite2p
%   quelconque (Fall.mat), sans rééchantillonnage :
%     CASCADE GC8m 7,5 Hz 100 ms brut, F0 v4 (baseline_repos_iteratif)
%     même chose calibrée (cascade_discrets_calibres, <= 0,05 faux/min)
%   findpeaks (méthode d'avant, F0 p10) est affiché en référence.
%   Trace : F brut (pas de soustraction du neuropil, comme pour Léo), cellules
%   iscell seulement, toutes les images comptées comme repos (pas de vitesse).
%   Faux : même détection sur la trace inversée (2·médiane − dF/F0), hors
%   masque (-0,5 à +3 s autour des vrais événements forts, masse >= 2),
%   remis à l'échelle ; calibré : validation croisée (moitié test).
%   Entrées : dossier_s2p (contient Fall.mat, lu seulement), sortie (caches,
%   tableaux, planches), fs (Hz ; [] = ops.fs), nom (titre des figures),
%   toutes (true = une page par lot de 6 cellules, planches\toutes ; défaut false).
%   Sorties : <sortie>\cellules.csv, resume.csv, planches\*.png
if nargin < 3, fs = []; end
if nargin < 5 || isempty(toutes), toutes = false; end
if nargin < 4 || isempty(nom), nom = dossier_s2p; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '1_fonctionnel'), fullfile(ici, '..', '0_controle_qualite', 'baseline'));
if ~isfolder(sortie), mkdir(sortie); end
dp = fullfile(sortie, 'planches'); if ~isfolder(dp), mkdir(dp); end
S = load(fullfile(dossier_s2p, 'Fall.mat'), 'F', 'iscell', 'ops');
if isempty(fs), fs = double(S.ops.fs); end
garde = find(S.iscell(:, 1) == 1); roi = garde - 1;
F = double(S.F(garde, :));
[N, Tn] = size(F); t0 = (0:Tn - 1) / fs; mins = Tn / fs / 60;
fprintf('%d iscell sur %d, %d images, fs %.3f Hz, %.1f min\n', N, size(S.iscell, 1), Tn, fs, mins);

% ---------- F0 et détections
Dp10 = baseline_calculation_glissante2(F, [], fs);
F0v4 = baseline_repos_iteratif(F, true(1, Tn), fs);
Dv4 = (F - F0v4) ./ F0v4;
pics = transient_detection_shot_theta2(sgolayfilt(Dp10', 3, 7)', 2, 3.09, 1:Tn, Dp10);
m100 = 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise';
dc = fullfile(sortie, 'cache_v4_100ms');
t = tic;
[cal, info] = cascade_discrets_calibres(Dv4, fs, struct('modele', m100, 'hz', [], 'dossier', dc, 'mode', 'taux', 'lambda', 0.05));
fprintf('CASCADE réel + inversé + calibrage : %.1f min\n', toc(t) / 60);
brut = double(getfield(load(fullfile(dc, 'reel', ['cascade_discrets_' m100 '.mat']), 'n_pa'), 'n_pa')); %#ok<GFLD>
brut_inv = double(getfield(load(fullfile(dc, 'inverse', ['cascade_discrets_' m100 '.mat']), 'n_pa'), 'n_pa')); %#ok<GFLD>
sp = double(getfield(load(fullfile(dc, 'reel', ['cascade_' m100 '.mat']), 'spike_prob'), 'spike_prob')); %#ok<GFLD>
sp(isnan(sp)) = 0;
bruit = info.bruit;

% ---------- faux (trace inversée) pour findpeaks et CASCADE brut
[~, ~, th] = transient_detection_shot_theta2(sgolayfilt(Dp10', 3, 7)', 2, 3.09, 1:Tn, Dp10);
Ti = sgolayfilt((2 * median(Dp10, 2) - Dp10)', 3, 7)';
pics_inv = zeros(N, Tn);
for i = 1:N
    if ~(th(i) > 0), continue; end
    [~, l] = findpeaks(Ti(i, :), 'MinPeakProminence', th(i), 'MinPeakDistance', 2);
    pics_inv(i, l) = 1;
end
msq = masque_forts(sp, fs);
ech = Tn ./ max(1, sum(~msq, 2));
ev = {sum(pics, 2), n_ev(brut), n_ev(cal)};
faux = {ech .* sum(pics_inv .* ~msq, 2), ech .* n_ev(brut_inv, msq), []};
noms_m = {'findpeaks (old, F0 p10)', 'CASCADE 100 ms raw, F0 v4', 'calibrated 100 ms, F0 v4'};
lignes = {};
for v = 1:3
    if v == 3
        pct = 100 * mean(info.vc_faux_sur_vrais); fmin = mean(info.vc_faux_par_min);
    else
        pct = 100 * sum(faux{v}) / max(1, sum(ev{v})); fmin = median(faux{v}) / mins;
    end
    X = {pics, brut, cal}; X = X{v};
    lignes(end + 1, :) = {noms_m{v}, median(ev{v}) / mins, mean(ev{v}) / mins, pct, fmin, ...
        median(sum(X, 2)) / mins, mean(ev{v} == 0) * 100}; %#ok<AGROW>
end
R = cell2table(lignes, 'VariableNames', {'detection', 'ev_min_median', 'ev_min_moyenne', 'pct_faux', ...
    'faux_min', 'PA_min_median', 'pct_cellules_sans_ev'});
writetable(R, fullfile(sortie, 'resume.csv'));
T = table(roi, bruit, ev{1} / mins, ev{2} / mins, ev{3} / mins, sum(brut, 2) / mins, sum(cal, 2) / mins, ...
    info.seuil_masse(:), 'VariableNames', {'roi', 'bruit', 'findpeaks_ev_min', 'brut_ev_min', 'calibre_ev_min', ...
    'brut_PA_min', 'calibre_PA_min', 'seuil_masse'});
writetable(T, fullfile(sortie, 'cellules.csv'));
disp(R);
fprintf('bruit : médiane %.2f (q10 %.2f, q90 %.2f)\n', median(bruit), prctile(bruit, 10), prctile(bruit, 90));

% ---------- planches (film entier, 6 cellules par page)
taille = cell(N, 1);
for i = 1:N
    a = cal(i, :) > 0; d = diff([false a false]); deb = find(d == 1); fin = find(d == -1) - 1;
    taille{i} = arrayfun(@(e) sum(cal(i, deb(e):fin(e))), 1:numel(deb));
end
ev_min = cellfun(@numel, taille) / mins;
bouffees_min = cellfun(@(x) sum(x >= 4), taille) / mins;
ecart = ev{2} / mins - ev_min(:);                 % brut - calibré (événements/min)
rng(2);
tirer = @(c, n) sort(c(randperm(numel(c), min(n, numel(c)))));
q = prctile(bruit, [20 40 60 80]);
[~, ordre] = sort(ev_min, 'descend');
[~, oe] = sort(ecart, 'descend');
pages = {'1_plus_actives', sort(ordre(1:min(6, N)))'; ...
    '2_silencieuses', tirer(find(ev_min <= prctile(ev_min, 20)), 6); ...
    '3_bruit_fort', tirer(find(bruit >= q(4)), 6); ...
    '4_bruit_moyen', tirer(find(bruit >= q(2) & bruit <= q(3)), 6); ...
    '5_bruit_faible', tirer(find(bruit <= q(1)), 6); ...
    '6_bouffees', tirer(find(bouffees_min >= prctile(bouffees_min, 80) & bouffees_min > 0), 6); ...
    '7_brut_beaucoup_plus_que_calibre', sort(oe(1:min(6, N)))'};
% toutes les cellules, triées par bruit croissant (demandé par l'utilisateur) : planches\toutes\
% seulement si toutes = true (défaut false depuis le 1er déc., demandé par l'utilisateur)
if toutes
    [~, ob] = sort(bruit);
    for k = 1:ceil(N / 6)
        pages(end + 1, :) = {sprintf('toutes%s%03d_bruit_%.1f-%.1f', filesep, k, bruit(ob(6 * k - 5)), ...
            bruit(ob(min(N, 6 * k)))), ob(6 * k - 5:min(N, 6 * k))'}; %#ok<AGROW>
    end
    if ~isfolder(fullfile(dp, 'toutes')), mkdir(fullfile(dp, 'toutes')); end
end
lig = {pics, brut, cal};
cols = [0.3 0.3 0.3; 0.93 0.60 0.05; 0.10 0.45 0.80];
nl = 3;
% échelle commune à toutes les cellules (1er déc., demandé par l'utilisateur) :
% (F - F0moy) / F0moy, F0moy = moyenne de F0 v4 de la cellule ; la courbe F0
% garde sa dérive. Bornes = percentiles 0,1 et 99,9 de toute la session ;
% au-delà, la trace est coupée et marquée d'un triangle rouge.
m0 = mean(F0v4, 2);
Y = (F - m0) ./ m0; Y0 = (F0v4 - m0) ./ m0;
ylo = prctile(Y(:), 0.1); yhi = prctile(Y(:), 99.9);
haut = 3;                                               % hauteur de la bande trace
pas = [0.1 0.2 0.25 0.5 1 2 5]; barre = pas(find(pas <= (yhi - ylo) / 2, 1, 'last'));
% ---------- crise : fenêtre autour du maximum de l'activité moyenne (dF/F0 v4 lissé 2 s)
pop = movmean(mean(Dv4, 1, 'omitnan'), round(2 * fs));
[~, ipic] = max(pop);
demi = round(90 * fs);
fen_crise = [max(1, ipic - demi), min(Tn, ipic + demi)];
pa_crise = sum(cal(:, fen_crise(1):fen_crise(2)), 2);
[~, oc] = sort(pa_crise, 'descend');
pages(:, 3) = {[1 Tn]};
pages(end + 1, :) = {'8_crise_zoom_a', sort(oc(1:min(6, N)))', fen_crise};
if N > 6, pages(end + 1, :) = {'8_crise_zoom_b', sort(oc(7:min(12, N)))', fen_crise}; end
fprintf('crise : max de l''activité moyenne à %.0f s, fenêtre %.0f-%.0f s\n', t0(ipic), t0(fen_crise));
nc = 1 + (N > 6); pages = pages([1:7, size(pages, 1) - nc + 1:size(pages, 1), 8:size(pages, 1) - nc], :);   % crise avant « toutes »
% ---------- population (demandé par l'utilisateur pour voir la crise) : film entier et zoom
[~, otri] = sort(ev_min, 'descend');
fens = {[1 Tn], 'population_film_entier'; fen_crise, 'population_zoom_crise'};
for f = 1:2
    ix = fens{f, 1}(1):fens{f, 1}(2); tt = t0(ix);
    fig = figure('Color', 'w', 'Position', [20 20 2600 1700], 'Visible', 'off');
    tl = tiledlayout(fig, 6, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(tl, [3 1]);
    imagesc(ax, tt, 1:N, Y(otri, ix), [ylo yhi]); colormap(ax, flipud(gray)); cb = colorbar(ax); cb.Label.String = 'dF/F0 (same scale as traces)';
    ylabel(ax, 'cells (sorted by calibrated rate)'); ax.XTickLabel = {};
    title(ax, sprintf('%s - %d iscell - %s', nom, N, strrep(fens{f, 2}, '_', ' ')), 'Interpreter', 'none');
    ax = nexttile(tl); plot(ax, tt, mean(Y(:, ix), 1), 'k-'); ylabel(ax, 'mean dF/F0'); ax.XTickLabel = {}; xlim(ax, tt([1 end]));
    ax = nexttile(tl, [2 1]); hold(ax, 'on');
    for r = 1:3
        plot(ax, tt, 100 * movmean(mean(lig{r}(:, ix) > 0, 1), round(fs)), '-', 'Color', cols(r, :), 'LineWidth', 1.1);
    end
    ylabel(ax, '% cells with spike/peak (1 s mean)'); xlabel(ax, 'Time (s)'); xlim(ax, tt([1 end]));
    legend(ax, noms_m, 'Box', 'off', 'Interpreter', 'none', 'Location', 'northeast');
    exportgraphics(fig, fullfile(sortie, [fens{f, 2} '.png']), 'Resolution', 110);
    close(fig);
end
for p = 1:size(pages, 1)
    idx = pages{p, 2}(:)';
    if isempty(idx), continue; end
    ix = pages{p, 3}(1):pages{p, 3}(2); tt = t0(ix); xfin = tt(1) + (tt(end) - tt(1)) * 1.012;
    if numel(ix) == Tn, quoi = sprintf('whole movie (%.0f min)', mins); else, quoi = sprintf('ZOOM %.0f-%.0f s', tt([1 end])); end
    fig = figure('Color', 'w', 'Position', [20 20 3000 1800], 'Visible', 'off');
    tl = tiledlayout(fig, numel(idx), 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:numel(idx)
        i = idx(k);
        ax = nexttile(tl); hold(ax, 'on');
        sc = @(y) nl + 0.2 + haut * (min(max(y, ylo), yhi) - ylo) / (yhi - ylo);
        plot(ax, tt, sc(Y(i, ix)), '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.35);
        hv = plot(ax, tt, sc(Y0(i, ix)), '-', 'Color', [0.10 0.45 0.80], 'LineWidth', 1.6);
        cp = find(Y(i, ix) > yhi);
        if ~isempty(cp), plot(ax, tt(cp), sc(yhi) + 0.12 + zeros(size(cp)), 'v', 'Color', [0.85 0.1 0.1], 'MarkerFaceColor', [0.85 0.1 0.1], 'MarkerSize', 4); end
        % barre d'échelle à droite : 0 et +barre (ΔF/F0)
        plot(ax, [xfin xfin], [sc(0) sc(barre)], 'k-', 'LineWidth', 2);
        text(ax, xfin + 0.003 * (tt(end) - tt(1)), sc(0), '0', 'FontSize', 8, 'VerticalAlignment', 'middle');
        text(ax, xfin + 0.003 * (tt(end) - tt(1)), sc(barre), sprintf('%g dF/F0', barre), 'FontSize', 8, 'VerticalAlignment', 'middle');
        if k == 1, legend(ax, hv, {'F0 v4'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 9, 'AutoUpdate', 'off'); end
        et = cell(1, nl);
        for r = 1:nl
            y0 = nl - r; n = lig{r}(i, ix); j = find(n > 0); h = min(0.85, 0.3 * n(j));
            plot(ax, [tt(j); tt(j)], [y0 + 0.05 + zeros(1, numel(j)); y0 + 0.05 + h], '-', 'Color', cols(r, :), 'LineWidth', 1.2);
            plot(ax, tt([1 end]), [y0 y0], ':', 'Color', [0.88 0.88 0.88]);
            et{r} = sprintf('%s  %.1f/min', noms_m{r}, sum(n > 0) / (numel(ix) / fs / 60));
        end
        ax.YLim = [-0.1 nl + haut + 0.4]; ax.XLim = [tt(1), tt(1) + (tt(end) - tt(1)) * 1.06];
        ax.YTick = (0:nl - 1) + 0.3; ax.YTickLabel = flip(et); ax.FontSize = 9; box(ax, 'off');
        title(ax, sprintf(['ROI %d  -  noise %.2f (F0 v4)  -  calibrated: %.2f events/min, %.2f events >= 4 spikes/min  -  ' ...
            'numbers = frames with spikes (or peaks) per min'], roi(i), bruit(i), ev_min(i), bouffees_min(i)), ...
            'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none');
        if k < numel(idx), ax.XTickLabel = {}; else, xlabel(ax, 'Time (s)'); end
    end
    title(tl, sprintf(['%s - %s - %s, %.2f Hz, no resampling. Tick height = number of spikes.\n' ...
        'Trace = (F - mean F0)/mean F0, SAME scale for all cells (%.2f to %.2f dF/F0); red triangles = clipped above'], ...
        nom, strrep(regexprep(pages{p, 1}, '^\d_', ''), '_', ' '), quoi, fs, ylo, yhi), 'FontSize', 12, 'Interpreter', 'none');
    exportgraphics(fig, fullfile(dp, [pages{p, 1} '.png']), 'Resolution', 110);
    close(fig);
end

% ---------- distributions
fig = figure('Color', 'w', 'Position', [50 50 1500 450], 'Visible', 'off');
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
ax = nexttile(tl); histogram(ax, bruit, 30, 'FaceColor', [0.5 0.5 0.5]); xlabel(ax, 'CASCADE noise level (F0 v4)'); ylabel(ax, 'cells');
title(ax, sprintf('median %.2f', median(bruit)), 'FontWeight', 'normal');
ax = nexttile(tl); hold(ax, 'on');
for v = 1:3, histogram(ax, ev{v} / mins, 0:0.25:max(1, prctile(ev{2} / mins, 99)), 'DisplayStyle', 'stairs', 'EdgeColor', cols(v, :), 'LineWidth', 1.5); end
legend(ax, noms_m, 'Box', 'off', 'Interpreter', 'none'); xlabel(ax, 'events / min'); ylabel(ax, 'cells');
ax = nexttile(tl); hold(ax, 'on');
scatter(ax, bruit, ev{2} / mins, 12, cols(2, :), 'filled'); scatter(ax, bruit, ev{3} / mins, 12, cols(3, :), 'filled');
xlabel(ax, 'noise'); ylabel(ax, 'events / min'); legend(ax, noms_m(2:3), 'Box', 'off', 'Interpreter', 'none');
title(tl, sprintf('%s - %d iscell', nom, N), 'Interpreter', 'none');
exportgraphics(fig, fullfile(sortie, 'distributions.png'), 'Resolution', 110);
close(fig);
fprintf('Sorties : %s\n', sortie);
end

function msq = masque_forts(sp, fs)
[N, T] = size(sp); msq = false(N, T);
for i = 1:N
    a = sp(i, :) > 0.04; a(2:end - 1) = a(2:end - 1) | (a(1:end - 2) & a(3:end));
    d = diff([false a false]); deb = find(d == 1); fin = find(d == -1) - 1;
    for e = 1:numel(deb)
        if sum(sp(i, deb(e):fin(e))) >= 2
            msq(i, max(1, deb(e) - round(0.5 * fs)):min(T, fin(e) + round(3 * fs))) = true;
        end
    end
end
end

function n = n_ev(X, msq)
a = X > 0;
debut = diff([false(size(a, 1), 1), a], 1, 2) == 1;
if nargin > 1, debut = debut & ~msq; end
n = sum(debut, 2);
end
