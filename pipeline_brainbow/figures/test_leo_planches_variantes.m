function test_leo_planches_variantes(dossier)
%TEST_LEO_PLANCHES_VARIANTES  (1er déc. 2026, demandé par l'utilisateur)
%   Traces de Léo (film entier, 6 cellules par page) avec, sous chaque
%   trace, une ligne par détection, sans rééchantillonnage :
%     findpeaks (F0 p10) ; CASCADE 100 ms brut (F0 p10) ; calibré 100 ms p10 ;
%     calibré 200 ms p10 ; calibré 100 ms v4 ; calibré 200 ms v4.
%   Relit les caches de test_leo_comparer_variantes (rien n'est recalculé
%   dans CASCADE). Trace affichée : dF/F0 avec le F0 du pipeline.
%   Pages : exemples (12 cellules déjà regardées), puis 6 cellules tirées
%   au hasard par niveau de bruit (graine 1).
%   Sortie : comparaison_cascade_findpeaks\variantes\planches\
if nargin < 1 || isempty(dossier), dossier = 'D:\leo\08-04-2026'; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '1_fonctionnel'), fullfile(ici, '..', '0_controle_qualite', 'baseline'));
base = fullfile(dossier, 'comparaison_cascade_findpeaks');
dv = fullfile(base, 'variantes'); dp = fullfile(dv, 'planches'); if ~isfolder(dp), mkdir(dp); end
S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1); roi = garde - 1;
F = double(S.F(garde, :));
[N, T] = size(F); t0 = (0:T - 1) / fs; mins = T / fs / 60;
[D.p10, F0p10] = baseline_calculation_glissante2(F, [], fs);
F0v4 = baseline_repos_iteratif(F, true(1, T), fs);
D.v4 = (F - F0v4) ./ F0v4;
pics = transient_detection_shot_theta2(sgolayfilt(D.p10', 3, 7)', 2, 3.09, 1:T, D.p10);
m100 = 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise'; m200 = 'GC8m_EXC_7.5Hz_smoothing200ms_high_noise';
cfg = {'p10', m100, fullfile(base, 'controle_inverse', [m100 '_sans_reech']), 'calibrated 100 ms, F0 p10'; ...
       'p10', m200, fullfile(dv, 'p10_200ms'), 'calibrated 200 ms, F0 p10'; ...
       'v4',  m100, fullfile(dv, 'v4_100ms'), 'calibrated 100 ms, F0 v4'; ...
       'v4',  m200, fullfile(dv, 'v4_200ms'), 'calibrated 200 ms, F0 v4'};
lignes = {pics, double(getfield(load(fullfile(cfg{1, 3}, 'reel', ['cascade_discrets_' m100 '.mat']), 'n_pa'), 'n_pa'))}; %#ok<GFLD>
noms = {'findpeaks (F0 p10)', 'CASCADE 100 ms raw, F0 p10'};
for c = 1:4
    lignes{end + 1} = cascade_discrets_calibres(D.(cfg{c, 1}), fs, struct('modele', cfg{c, 2}, 'hz', [], ...
        'dossier', cfg{c, 3}, 'mode', 'taux', 'lambda', 0.05)); %#ok<AGROW>
    noms{end + 1} = cfg{c, 4}; %#ok<AGROW>
end
% 2e jeu (1er déc., demandé par l'utilisateur) : CASCADE brut des 4 variantes
brut = @(c) double(getfield(load(fullfile(cfg{c, 3}, 'reel', ['cascade_discrets_' cfg{c, 2} '.mat']), 'n_pa'), 'n_pa')); %#ok<GFLD>
jeux = {'', lignes, noms; ...
        '_brut', {pics, brut(1), brut(3), brut(2), brut(4), lignes{5}}, ...
        {'findpeaks (F0 p10)', 'CASCADE 100 ms raw, F0 p10', 'CASCADE 100 ms raw, F0 v4', ...
         'CASCADE 200 ms raw, F0 p10', 'CASCADE 200 ms raw, F0 v4', 'calibrated 100 ms, F0 v4'}};
cols = [0.3 0.3 0.3; 0.93 0.60 0.05; 0.10 0.45 0.80; 0.45 0.20 0.70; 0.10 0.60 0.30; 0.80 0.15 0.30];
bruit = 100 * median(abs(diff(D.p10, 1, 2)), 2) / sqrt(fs);
exemples = [449 243 122 302 264 367 354 358 18 28 19 308];
[~, ie] = ismember(exemples, roi);
rng(1); q = prctile(bruit, [20 40 60 80]);
niv = {'bruit_faible', find(bruit <= q(1)); 'bruit_moyen', find(bruit >= q(2) & bruit <= q(3)); 'bruit_fort', find(bruit >= q(4))};
pages = {'exemples_1', ie(1:6); 'exemples_2', ie(7:12)};
for c = 1:3, x = niv{c, 2}; pages(end + 1, :) = {['hasard_' niv{c, 1}], sort(x(randperm(numel(x), 6)))}; end %#ok<AGROW>
for jeu = 1:2
lignes = jeux{jeu, 2}; noms = jeux{jeu, 3}; et = {};
nl = numel(lignes);
for p = 1:size(pages, 1)
    idx = pages{p, 2};
    fig = figure('Color', 'w', 'Position', [20 20 3000 2000], 'Visible', 'off');
    tl = tiledlayout(fig, numel(idx), 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:numel(idx)
        i = idx(k);
        ax = nexttile(tl); hold(ax, 'on');
        % F brut avec les deux F0 (même échelle) : rouge p10 (pipeline), bleu v4
        lo = min(F(i, :)); hi = max(F(i, :)); sc = @(y) nl + 0.2 + 3.5 * (y - lo) / (hi - lo);
        plot(ax, t0, sc(F(i, :)), '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 0.35);
        hp = plot(ax, t0, sc(F0p10(i, :)), 'r-', 'LineWidth', 1.6);
        hv = plot(ax, t0, sc(F0v4(i, :)), '-', 'Color', [0.10 0.45 0.80], 'LineWidth', 1.6);
        if k == 1, legend(ax, [hp hv], {'F0 p10 (pipeline)', 'F0 v4'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 9, 'AutoUpdate', 'off'); end
        for r = 1:nl
            y0 = nl - r; n = lignes{r}(i, :); j = find(n > 0); h = min(0.85, 0.3 * n(j));
            plot(ax, [t0(j); t0(j)], [y0 + 0.05 + zeros(1, numel(j)); y0 + 0.05 + h], '-', 'Color', cols(r, :), 'LineWidth', 1.1);
            plot(ax, t0([1 end]), [y0 y0], ':', 'Color', [0.88 0.88 0.88]);
            et{r} = sprintf('%s  %.1f/min', noms{r}, sum(n > 0) / mins); %#ok<AGROW>
        end
        ax.YLim = [-0.1 nl + 3.8]; ax.XLim = [0 t0(end)];
        ax.YTick = (0:nl - 1) + 0.3; ax.YTickLabel = flip(et); ax.FontSize = 8; box(ax, 'off');
        title(ax, sprintf('ROI %d - CASCADE noise %.2f (F0 p10)  -  numbers = frames with spikes (or peaks) per min, whole movie', roi(i), bruit(i)), ...
            'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none');
        if k < numel(idx), ax.XTickLabel = {}; else, xlabel(ax, 'Time (s)'); end
    end
    title(tl, sprintf('Leo 08-04-2026 - %s - no resampling - calibrated = inverted-trace threshold, <= 0.05 false events/min', ...
        strrep(pages{p, 1}, '_', ' ')), 'FontSize', 12, 'Interpreter', 'none');
    exportgraphics(fig, fullfile(dp, [pages{p, 1} jeux{jeu, 1} '.png']), 'Resolution', 110);
    close(fig);
end
end
fprintf('Planches : %s\n', dp);
end
