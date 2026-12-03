function test_leo_planches_cellules(dossier)
%TEST_LEO_PLANCHES_CELLULES  (30 nov. 2026, demandé par l'utilisateur)
%   Planches de cellules de Léo sur tout le film (20 min), 12 par page :
%   dF/F0 (F0 du pipeline) + pics findpeaks (gris) + PA discrets CASCADE
%   GC8m 7,5 Hz 100 ms (orange, hauteur = nombre de PA).
%   Groupes, d'après le contrôle trace inversée (référence ROI 449) :
%     vides       : inversée/vraie (1 PA) >= celui de la 449 ET événements
%                   >= 3 PA <= celui de la 449 (0,5/min)
%     peu_actives : événements >= 3 PA <= 0,5/min, hors « vides »
%   Cellules triées par taux d'événements >= 3 PA. Sortie : roi_choisies\planches\
if nargin < 1 || isempty(dossier), dossier = 'D:\leo\08-04-2026'; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '1_fonctionnel'));
sortie = fullfile(dossier, 'comparaison_cascade_findpeaks');
dp = fullfile(sortie, 'roi_choisies', 'planches'); if ~isfolder(dp), mkdir(dp); end
modele = 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise';
R = readtable(fullfile(sortie, 'controle_inverse', modele, 'cellules.csv'));

S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1);
DFF0 = baseline_calculation_glissante2(double(S.F(garde, :)), [], fs);
[N, T] = size(DFF0);
pics = transient_detection_shot_theta2(sgolayfilt(DFF0', 3, 7)', 2, 3.09, 1:T, DFF0);
C = load(fullfile(sortie, ['cascade_discrets_' modele '_7.5Hz.mat']), 'n_pa');
t0 = (0:T - 1) / fs; t_r = 0:1 / 7.5:t0(end);
io = min(T, round(t_r * fs) + 1);
n_pa = full(double(C.n_pa) * sparse(1:numel(io), io, 1, numel(io), T));
if ~isequal(R.roi_suite2p, garde - 1), error('ordre des cellules différent'); end

ratio = R.ev_pa1_inverse ./ R.ev_pa1_reel;
r449 = find(R.roi_suite2p == 449);
peu = R.ev_pa3_reel <= R.ev_pa3_reel(r449);
vides = peu & ratio >= ratio(r449);
groupes = {'vides', find(vides); 'peu_actives', find(peu & ~vides)};
mins = T / fs / 60;
for g = 1:2
    idx = groupes{g, 2};
    [~, o] = sort(R.ev_pa3_reel(idx)); idx = idx(o);
    npage = ceil(numel(idx) / 12);
    for p = 1:npage
        ici = idx((p - 1) * 12 + 1:min(end, p * 12));
        fig = figure('Color', 'w', 'Position', [20 20 3000 1900], 'Visible', 'off');
        tl = tiledlayout(fig, 12, 1, 'TileSpacing', 'tight', 'Padding', 'compact');
        for k = 1:numel(ici)
            i = ici(k);
            ax = nexttile(tl); hold(ax, 'on');
            x = DFF0(i, :); x = (x - min(x)) / (max(x) - min(x));
            plot(ax, t0, 1.1 + 2.2 * x, 'k-', 'LineWidth', 0.35);
            j = find(pics(i, :));
            plot(ax, [t0(j); t0(j)], repmat([0.65; 1.0], 1, numel(j)), '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1);
            j = find(n_pa(i, :) > 0); h = min(0.55, 0.18 * n_pa(i, j));
            plot(ax, [t0(j); t0(j)], [zeros(1, numel(j)); h], '-', 'Color', [0.93 0.60 0.05], 'LineWidth', 1);
            ax.YLim = [-0.05 3.35]; ax.XLim = [0 t0(end)]; ax.YTick = []; ax.FontSize = 8; box(ax, 'off');
            ylabel(ax, sprintf('ROI %d', R.roi_suite2p(i)), 'Rotation', 0, 'HorizontalAlignment', 'right', 'FontSize', 9);
            text(ax, t0(end), 3.3, sprintf('  noise %.1f | peaks %.1f/min | CASCADE %.1f fr/min, ev>=3 PA %.2f/min | inv/real %.2f', ...
                R.bruit(i), sum(pics(i, :)) / mins, sum(n_pa(i, :) > 0) / mins, R.ev_pa3_reel(i), ratio(i)), ...
                'FontSize', 8, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
            if k < numel(ici), ax.XTickLabel = {}; else, xlabel(ax, 'Time (s)'); end
        end
        title(tl, sprintf(['Leo 08-04-2026 - %s cells (%d, page %d/%d), whole movie - black: dF/F (scaled per cell), ' ...
            'grey: findpeaks, orange: CASCADE GC8m 7.5 Hz 100 ms (height = spikes)'], strrep(groupes{g, 1}, '_', ' '), ...
            numel(idx), p, npage), 'FontSize', 12);
        exportgraphics(fig, fullfile(dp, sprintf('%s_%d.png', groupes{g, 1}, p)), 'Resolution', 110);
        close(fig);
    end
    fprintf('%s : %d cellules, %d pages\n', groupes{g, 1}, numel(idx), npage);
end
end
