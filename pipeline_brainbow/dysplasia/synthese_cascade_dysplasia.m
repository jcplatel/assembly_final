function S = synthese_cascade_dysplasia(sortie, par_fs, fichier, champs, prefixe)
%SYNTHESE_CASCADE_DYSPLASIA  (3 déc. 2026, demandé par l'utilisateur)
%   FCD vs sham à partir de resume_sessions.csv (lancer_cascade_dysplasia),
%   stratifié par fréquence d'acquisition (modèle CASCADE : 7.5 / 10 / 30 Hz),
%   car le bruit et les ev/min dépendent de fs et du modèle.
%   Petits points = sessions ; gros points = moyenne par animal (unité
%   statistique). Sortie : exemples\synthese_fcd_sham_par_fs.png et
%   synthese_fcd_sham_par_fs.csv (n et médianes par animal, par case).
%   par_fs = false (3 déc. 2026) : toutes fréquences regroupées, moyenne par
%   animal sur toutes ses sessions -> synthese_fcd_sham_global.png/.csv.
%   fichier / champs / prefixe (3 déc. 2026) : autre csv de sessions (p. ex.
%   resume_correlation.csv), champs = {colonne, libellé ; ...} (3 au plus),
%   prefixe du nom de sortie ('synthese_fcd_sham' par défaut).
if nargin < 1 || isempty(sortie), sortie = 'E:\Data\project dysplasia\analysis\cascade'; end
if nargin < 3 || isempty(fichier), fichier = 'resume_sessions.csv'; end
if nargin < 4 || isempty(champs)
    champs = {'bruit_median', 'median noise'; 'ev_min_median', 'median events / min'; 'n_iscell', 'iscell cells / session'};
end
if nargin < 5 || isempty(prefixe), prefixe = 'synthese_fcd_sham'; end
R = readtable(fullfile(sortie, fichier), 'Delimiter', ';', 'TextType', 'string');
R = R(isfinite(R.(champs{1, 1})), :);
dex = fullfile(sortie, 'exemples'); if ~isfolder(dex), mkdir(dex); end
if nargin < 2 || isempty(par_fs), par_fs = true; end
cible = [7.5 10 30]; [~, R.bin] = min(abs(log(R.fs ./ cible)), [], 2);
lab = {'~7.3 Hz (GC8 7.5Hz)', '~9.3-10.9 Hz (GC8 10Hz)', '~29.7 Hz (GC8 30Hz)'}; suf = 'par_fs'; txt = 'by frame rate';
if ~par_fs, R.bin(:) = 1; cible = NaN; lab = {'all frame rates'}; suf = 'global'; txt = 'all frame rates pooled'; end
nb = numel(lab); nc = size(champs, 1);
R.animal = string(R.animal);
grp = ["FCD", "sham"]; coul = [0.80 0.20 0.20; 0.20 0.40 0.80];
fig = figure('Color', 'w', 'Position', [40 40 (250 + 400 * nb) * nc / 1.5, 650], 'Visible', 'off');
tl = tiledlayout(fig, 1, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
lignes = {};
for c = 1:nc
    ax = nexttile(tl); hold(ax, 'on');
    for b = 1:nb
        for g = 1:2
            m = R.bin == b & R.groupe == grp(g);
            x0 = b + (g - 1.5) * 0.34;
            y = R.(champs{c, 1})(m);
            scatter(ax, x0 + 0.05 * randn(sum(m), 1), y, 18, coul(g, :), 'filled', 'MarkerFaceAlpha', 0.35);
            an = unique(R.animal(m)); ya = zeros(numel(an), 1);
            for k = 1:numel(an), ya(k) = mean(y(R.animal(m) == an(k)), 'omitnan'); end
            scatter(ax, x0 + zeros(size(ya)), ya, 70, coul(g, :), 'filled', 'MarkerEdgeColor', 'k');
            if ~isempty(ya), plot(ax, x0 + [-0.12 0.12], median(ya) * [1 1], 'k-', 'LineWidth', 2); end
            lignes(end + 1, :) = {champs{c, 1}, cible(b), char(grp(g)), sum(m), numel(an), median(ya)}; %#ok<AGROW>
        end
    end
    ax.XTick = 1:nb; ax.XTickLabel = lab; ax.XLim = [0.4 nb + 0.6]; ylabel(ax, champs{c, 2}); box(ax, 'off');
    % n animaux / sessions sous chaque groupe
    yl = ax.YLim;
    for b = 1:nb
        if nb == 1   % toutes fs regroupées : Mann-Whitney sur les moyennes par animal
            yy = cell(1, 2);
            for g = 1:2
                m = R.bin == b & R.groupe == grp(g); an = unique(R.animal(m)); y = R.(champs{c, 1})(m);
                yy{g} = arrayfun(@(a) mean(y(R.animal(m) == a), 'omitnan'), an);
            end
            p = ranksum(yy{1}, yy{2});
            title(ax, sprintf('Mann-Whitney (animals) p = %.2g', p), 'FontWeight', 'normal', 'FontSize', 10);
            fprintf('%s : FCD %.2f (n=%d) vs sham %.2f (n=%d), p = %.3g\n', champs{c, 1}, median(yy{1}), numel(yy{1}), median(yy{2}), numel(yy{2}), p);
        end
        for g = 1:2
            m = R.bin == b & R.groupe == grp(g);
            text(ax, b + (g - 1.5) * 0.34, yl(2), sprintf('%d/%d', numel(unique(R.animal(m))), sum(m)), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 8, 'Color', coul(g, :));
        end
    end
end
lg = legend(ax, [scatter(ax, nan, nan, 70, coul(1, :), 'filled'), scatter(ax, nan, nan, 70, coul(2, :), 'filled')], ...
    {'FCD', 'sham'}, 'Location', 'northeast'); lg.Box = 'off';
title(tl, sprintf(['Project dysplasia - CASCADE (closest GC8 model, F0 v4): FCD vs sham, %s (%d sessions)\n' ...
    'small dots = sessions, big dots = animal means, bar = median of animals; numbers = animals/sessions'], txt, height(R)), ...
    'FontSize', 12);
exportgraphics(fig, fullfile(dex, [prefixe '_' suf '.png']), 'Resolution', 110);
close(fig);
S = cell2table(lignes, 'VariableNames', {'mesure', 'fs_modele', 'groupe', 'n_sessions', 'n_animaux', 'mediane_animaux'});
writetable(S, fullfile(dex, [prefixe '_' suf '.csv']), 'Delimiter', ';');
end
