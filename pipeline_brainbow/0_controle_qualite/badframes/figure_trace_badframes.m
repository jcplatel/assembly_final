function figure_trace_badframes(session, cellule, fichier_png, dossier_cache, zoom_min, remplissage_apres)
%FIGURE_TRACE_BADFRAMES  Une cellule, bad frames avant ('rms', remplissage
%   linéaire) et après ('mad' k = 4, linéaire + bruit), F0 v4
%   (baseline_repos_iteratif, repos sans bad frames élargies).
%   Colonne gauche : session entière ; droite : zoom (zoom_min = [t1 t2]).
%   1) F brut + F0 v4 avant / après, bad frames en fond
%   2) F corrigé (bad frames remplies) + F0 v4, avant et après
%   3) corrXY - médiane glissante (sigma robuste), seuils et bad frames
%   cellule vide : celle dont F saute le plus aux bad frames nouvelles.
%   3 déc. 2026.
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(fileparts(ici))));
cfg = config_brainbow();
cfg.pre.MinPeakDistancesce = 6; cfg.pre.retirer_hyperactives = false;
cfg.pre.ligne_de_base = 'repos_iteratif';
q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p'}, q.VariableNames), 'char');
S = readtable(cfg.fichier_sessions, q);
i = find(strcmp(strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition), session), 1);
D = load(S.fichier_data{i}, 'data_recording'); D = D.data_recording;
chemin = [regexprep(S.dossier_suite2p{i}, '[\\/]+$', '') filesep];
fs = D.sampling_rate; F = double(D.F); Nz = size(F, 2); t = (0:Nz - 1) / fs / 60;
if nargin < 6 || isempty(remplissage_apres), remplissage_apres = 'lineaire'; end
var = {'rms', 'lineaire'; 'mad', remplissage_apres};
for v = 1:2
    o = cfg.pre; o.badframes_regle = var{v, 1}; o.badframes_k = 4;
    o.remplissage_badframes = var{v, 2}; o.dossier_cache = dossier_cache;
    [~, ~, ~, ~, ~, ~, ~, ~, ~, WinAct, ~, Fz, DF, ~, b] = evalc( ...
        'preprocessing_7(D.F, o, D.speed, chemin, fs, '''', cfg.graine)');
    course = false(1, Nz); course(WinAct) = true;   % périodes de course (WinActive)
    R(v).F0 = double(Fz); R(v).Fc = double(Fz) .* (1 + double(DF)); %#ok<AGROW>
    m = false(1, Nz); m(logical(b)) = true; R(v).bad = m; %#ok<AGROW>
end
O = lire_suite2p(chemin, {'ops'}); c = double(O.ops.corrXY(:)');
dev = c - movmedian(c, 300); sig = 1.4826 * mad(dev, 1);
sA = sqrt(mean(dev(dev < 0).^2));
if isempty(cellule)
    nouv = R(2).bad & ~R(1).bad;
    sc = 1.4826 * mad(diff(F, 1, 2), 1, 2) / sqrt(2);
    saut = abs(F - movmedian(F, 5, 2)) ./ sc;
    [~, cellule] = max(median(saut(:, nouv), 2));
end
if nargin < 5 || isempty(zoom_min)      % 2 min avec le plus de bad frames nouvelles
    [~, j] = max(movsum(double(R(2).bad & ~R(1).bad), round(120 * fs)));
    zoom_min = t(j) + [-1 1];
end
col = {[0.85 0.2 0.2], [0.1 0.45 0.8]};
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [30 30 1700 950]);
tl = tiledlayout(3, 3, 'TileSpacing', 'compact');
for z = 1:2
    if z == 1, cols = 1:2; xl = [0 t(end)]; else, cols = 3; xl = zoom_min; end
    w = t >= xl(1) & t <= xl(2);
    % 1) brut + F0
    nexttile(tl, cols(1), [1 numel(cols)]); hold on
    y = F(cellule, w); yl = [min(y) max(y)] + [-0.05 0.05] * (max(y) - min(y));
    fond(t, R, yl, w);
    plot(t(w), y, 'Color', [0.45 0.45 0.45], 'LineWidth', 0.5);
    plot(t(w), R(1).F0(cellule, w), '--', 'Color', col{1}, 'LineWidth', 1.5);
    plot(t(w), R(2).F0(cellule, w), '-', 'Color', col{2}, 'LineWidth', 1.5);
    ylim(yl); xlim(xl); box off; ylabel('F brut');
    if z == 1
        title(sprintf('%s, cellule %d : F brut et F0 v4 (rouge tireté : avant ; bleu : après)', ...
            strrep(session, '_', ' '), cellule));
    else, title('zoom');
    end
    % 2) corrigée
    nexttile(tl, 3 + cols(1), [1 numel(cols)]); hold on
    fond(t, R, yl, w);
    plot(t(w), R(1).Fc(cellule, w), 'Color', [col{1} 0.6], 'LineWidth', 0.5);
    plot(t(w), R(2).Fc(cellule, w), 'Color', [0.2 0.2 0.2], 'LineWidth', 0.5);
    plot(t(w), R(2).F0(cellule, w), '-', 'Color', col{2}, 'LineWidth', 1.5);
    ylim(yl); xlim(xl); box off; ylabel('F corrigé');
    if z == 1, title(sprintf('F corrigé : noir = après (MAD k = 4, %s), rouge = avant (rms, lineaire) ; F0 v4 après', strrep(remplissage_apres, '_', ' '))); end
    % 3) corrXY
    nexttile(tl, 6 + cols(1), [1 numel(cols)]); hold on
    x = dev / sig;
    yb = min(-25, min(x(w)));
    tb = t(w); cw = course(w); dd = diff([0 cw 0]); a = find(dd == 1); e = find(dd == -1) - 1;
    for kk = 1:numel(a)       % course en jaune orangé
        patch(tb([a(kk) e(kk) e(kk) a(kk)]), [yb yb 8 8], [1 0.8 0.35], 'EdgeColor', 'none', 'FaceAlpha', 0.55);
    end
    plot(t(w), x(w), 'k', 'LineWidth', 0.5);
    yline(-3 * sA / sig, '--', 'Color', col{1}, 'LineWidth', 1.2);
    yline(-4, '-', 'Color', col{2}, 'LineWidth', 1.2);
    bw = R(1).bad(w); nw = R(2).bad(w);
    plot(tb(bw), repmat(yb * 0.92, 1, sum(bw)), '|', 'Color', col{1}, 'MarkerSize', 6);
    plot(tb(nw), repmat(yb * 0.98, 1, sum(nw)), '|', 'Color', col{2}, 'MarkerSize', 6);
    ylim([yb 8]); xlim(xl); box off; xlabel('temps (min)');
    ylabel({'corrXY - médiane glissante', '(\sigma robuste)'});
    if z == 1
        title(sprintf('corrXY : seuil avant -%.1f \\sigma (rouge, %.1f %%) ; après -4 \\sigma (bleu, %.1f %%) ; traits = bad frames ; jaune orangé = course (%.0f %%)', ...
            3 * sA / sig, 100 * mean(R(1).bad), 100 * mean(R(2).bad), 100 * mean(course)));
    end
end
exportgraphics(fig, fichier_png, 'Resolution', 120); close(fig);
fprintf('cellule %d\n', cellule);
end

function fond(t, R, yl, w)
% bad frames : avant en rouge pâle, nouvelles en bleu pâle
tw = t(w); dt = median(diff(t));
for v = [2 1]
    b = R(v).bad(w); d = diff([0 b 0]); a = find(d == 1); e = find(d == -1) - 1;
    cc = {[1 0.85 0.85], [0.85 0.9 1]};
    for k = 1:numel(a)
        patch([tw(a(k)) - dt / 2, tw(e(k)) + dt / 2, tw(e(k)) + dt / 2, tw(a(k)) - dt / 2], ...
            yl([1 1 2 2]), cc{v}, 'EdgeColor', 'none');
    end
end
end
