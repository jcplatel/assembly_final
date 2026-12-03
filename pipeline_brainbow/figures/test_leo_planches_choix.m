function test_leo_planches_choix(dossier)
%TEST_LEO_PLANCHES_CHOIX  (1er déc. 2026, demandé par l'utilisateur)
%   Détections retenues pour Léo, sans rééchantillonnage :
%     findpeaks (méthode d'avant, F0 p10 du pipeline)
%     CASCADE GC8m 7,5 Hz 100 ms brut, F0 v4 (baseline_repos_iteratif)
%     même chose calibrée (cascade_discrets_calibres, <= 0,05 faux/min)
%   Trace : F brut + F0 v4. 6 cellules par page, film entier.
%   Pages : exemples (12), silencieuses, bruit fort / moyen / faible,
%   bouffées (graine 2 ; voir plus bas les critères).
%   Relit les caches de test_leo_comparer_variantes (variantes\v4_100ms).
%   Sortie : comparaison_cascade_findpeaks\choix\
if nargin < 1 || isempty(dossier), dossier = 'D:\leo\08-04-2026'; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '1_fonctionnel'), fullfile(ici, '..', '0_controle_qualite', 'baseline'));
base = fullfile(dossier, 'comparaison_cascade_findpeaks');
dp = fullfile(base, 'choix'); if ~isfolder(dp), mkdir(dp); end
S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1); roi = garde - 1;
F = double(S.F(garde, :));
[N, T] = size(F); t0 = (0:T - 1) / fs; mins = T / fs / 60;
Dp10 = baseline_calculation_glissante2(F, [], fs);
F0v4 = baseline_repos_iteratif(F, true(1, T), fs);
Dv4 = (F - F0v4) ./ F0v4;
pics = transient_detection_shot_theta2(sgolayfilt(Dp10', 3, 7)', 2, 3.09, 1:T, Dp10);
m100 = 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise';
dv = fullfile(base, 'variantes', 'v4_100ms');
brut = double(getfield(load(fullfile(dv, 'reel', ['cascade_discrets_' m100 '.mat']), 'n_pa'), 'n_pa')); %#ok<GFLD>
[cal, info] = cascade_discrets_calibres(Dv4, fs, struct('modele', m100, 'hz', [], 'dossier', dv, 'mode', 'taux', 'lambda', 0.05));
lignes = {pics, brut, cal};
noms = {'findpeaks (old, F0 p10)', 'CASCADE 100 ms raw, F0 v4', 'calibrated 100 ms, F0 v4'};
cols = [0.3 0.3 0.3; 0.93 0.60 0.05; 0.10 0.45 0.80];
bruit = info.bruit;

% événements calibrés : suites d'images avec PA ; taille = somme des PA
taille = cell(N, 1);
for i = 1:N
    a = cal(i, :) > 0; d = diff([false a false]); deb = find(d == 1); fin = find(d == -1) - 1;
    taille{i} = arrayfun(@(e) sum(cal(i, deb(e):fin(e))), 1:numel(deb));
end
ev_min = cellfun(@numel, taille) / mins;
bouffees_min = cellfun(@(x) sum(x >= 4), taille) / mins;     % événements d'au moins 4 PA

exemples = [449 243 122 302 264 367 354 358 18 28 19 308];
[~, ie] = ismember(exemples, roi);
rng(2);
tirer = @(c, n) sort(c(randperm(numel(c), min(n, numel(c)))));
q = prctile(bruit, [20 40 60 80]);
pas_ex = true(N, 1); pas_ex(ie) = false;
sil = find(ev_min <= prctile(ev_min, 20) & pas_ex);
bouf = find(bouffees_min >= prctile(bouffees_min, 80) & bouffees_min > 0 & pas_ex);
pages = {'1_exemples_a', ie(1:6); '2_exemples_b', ie(7:12); ...
    '3_silencieuses', tirer(sil, 6); ...
    '4_bruit_fort', tirer(find(bruit >= q(4) & pas_ex), 6); ...
    '5_bruit_moyen', tirer(find(bruit >= q(2) & bruit <= q(3) & pas_ex), 6); ...
    '6_bruit_faible', tirer(find(bruit <= q(1) & pas_ex), 6); ...
    '7_bouffees', tirer(bouf, 6)};
nl = 3;
for p = 1:size(pages, 1)
    idx = pages{p, 2};
    fig = figure('Color', 'w', 'Position', [20 20 3000 1800], 'Visible', 'off');
    tl = tiledlayout(fig, numel(idx), 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:numel(idx)
        i = idx(k);
        ax = nexttile(tl); hold(ax, 'on');
        lo = min(F(i, :)); hi = max(F(i, :)); sc = @(y) nl + 0.2 + 3 * (y - lo) / (hi - lo);
        plot(ax, t0, sc(F(i, :)), '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.35);
        hv = plot(ax, t0, sc(F0v4(i, :)), '-', 'Color', [0.10 0.45 0.80], 'LineWidth', 1.6);
        if k == 1, legend(ax, hv, {'F0 v4'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 9, 'AutoUpdate', 'off'); end
        et = cell(1, nl);
        for r = 1:nl
            y0 = nl - r; n = lignes{r}(i, :); j = find(n > 0); h = min(0.85, 0.3 * n(j));
            plot(ax, [t0(j); t0(j)], [y0 + 0.05 + zeros(1, numel(j)); y0 + 0.05 + h], '-', 'Color', cols(r, :), 'LineWidth', 1.2);
            plot(ax, t0([1 end]), [y0 y0], ':', 'Color', [0.88 0.88 0.88]);
            et{r} = sprintf('%s  %.1f/min', noms{r}, sum(n > 0) / mins);
        end
        ax.YLim = [-0.1 nl + 3.3]; ax.XLim = [0 t0(end)];
        ax.YTick = (0:nl - 1) + 0.3; ax.YTickLabel = flip(et); ax.FontSize = 9; box(ax, 'off');
        title(ax, sprintf(['ROI %d  -  noise %.2f (F0 v4)  -  calibrated: %.2f events/min, %.2f events >= 4 spikes/min  -  ' ...
            'numbers = frames with spikes (or peaks) per min'], roi(i), bruit(i), ev_min(i), bouffees_min(i)), ...
            'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none');
        if k < numel(idx), ax.XTickLabel = {}; else, xlabel(ax, 'Time (s)'); end
    end
    title(tl, sprintf('Leo 08-04-2026 - %s - whole movie (%.0f min), no resampling. Tick height = number of spikes', ...
        strrep(pages{p, 1}(3:end), '_', ' '), mins), 'FontSize', 12, 'Interpreter', 'none');
    exportgraphics(fig, fullfile(dp, [pages{p, 1} '.png']), 'Resolution', 110);
    close(fig);
end
fprintf('silencieuses : calibré <= %.2f ev/min (%d candidates) ; bouffées : >= %.2f événements >= 4 PA /min (%d candidates)\n', ...
    prctile(ev_min, 20), numel(sil), prctile(bouffees_min, 80), numel(bouf));
fprintf('Planches : %s\n', dp);
end
