function exemples_cascade_dysplasia(sortie)
%EXEMPLES_CASCADE_DYSPLASIA  (2 déc. 2026, demandé par l'utilisateur)
%   Après lancer_cascade_dysplasia : exemples de traces pour le PPT.
%   Toutes les cellules iscell de toutes les sessions sont regroupées ;
%   bruit faible (<= p20), moyen (p40-p60), fort (>= p80) ; dans chaque
%   niveau, peu actives (événements/min <= p25 du niveau) ou actives (>= p75).
%   2 cellules par case (sessions différentes, graine 1) -> 2 pages de 6.
%   Trace = (F - F0 v4 moyen) / F0 v4 moyen, même échelle pour les 12 cellules,
%   barre d'échelle ; dessous, les PA discrets CASCADE (hauteur = nombre).
%   Aussi : resume_sessions.png (bruit et activité médians par session).
if nargin < 1 || isempty(sortie), sortie = 'E:\Data\project dysplasia\analysis\cascade'; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '0_controle_qualite', 'baseline'));
R = readtable(fullfile(sortie, 'resume_sessions.csv'), 'Delimiter', ';', 'TextType', 'string');
dex = fullfile(sortie, 'exemples'); if ~isfolder(dex), mkdir(dex); end
% ---------- toutes les cellules
ses = []; cel = []; br = []; ev = [];
ids = strings(height(R), 1);
for s = 1:height(R)
    ids(s) = sprintf('%s_%s_%s_%s_%s', R.groupe(s), R.lignee(s), R.animal(s), R.date(s), R.tseries(s));
    L = load(fullfile(sortie, ids(s), 'resultats.mat'), 'bruit', 'ev_min');
    n = numel(L.bruit);
    ses = [ses; s * ones(n, 1)]; cel = [cel; (1:n)']; br = [br; L.bruit(:)]; ev = [ev; L.ev_min(:)]; %#ok<AGROW>
end
q = prctile(br, [20 40 60 80]);
niv = {'low noise', br <= q(1); 'medium noise', br >= q(2) & br <= q(3); 'high noise', br >= q(4)};
rng(1);
choix = zeros(0, 4);      % ses, cel, niveau, actif
for a = 1:2
    for v = 1:3
        m = niv{v, 2};
        if a == 1, c = find(m & ev <= prctile(ev(m), 25)); else, c = find(m & ev >= prctile(ev(m), 75)); end
        c = c(randperm(numel(c)));
        pris = [];
        for j = c'
            if ~ismember(ses(j), ses(pris)), pris(end + 1) = j; end %#ok<AGROW>
            if numel(pris) == 2, break; end
        end
        choix = [choix; ses(pris), cel(pris), v * ones(numel(pris), 1), a * ones(numel(pris), 1)]; %#ok<AGROW>
    end
end
% ---------- traces des cellules choisies
nc = size(choix, 1); Y = cell(nc, 1); Y0 = Y; P = Y; tt = Y; nom = strings(nc, 1); roi = zeros(nc, 1);
for k = 1:nc
    s = choix(k, 1); i = choix(k, 2);
    L = load(fullfile(sortie, ids(s), 'resultats.mat'), 'roi', 'n_pa', 'info');
    S = load(fullfile(L.info.fall, 'Fall.mat'), 'F');
    f = double(S.F(L.roi(i) + 1, :)); clear S
    f0 = baseline_repos_iteratif(f, true(1, numel(f)), L.info.fs);
    m0 = mean(f0);
    Y{k} = (f - m0) / m0; Y0{k} = (f0 - m0) / m0; P{k} = full(L.n_pa(i, :));
    tt{k} = (0:numel(f) - 1) / L.info.fs; roi(k) = L.roi(i);
    nom(k) = sprintf('%s %s %s %s  ROI %d  -  %.1f Hz, %s', R.groupe(s), R.lignee(s), R.animal(s), R.date(s), ...
        roi(k), L.info.fs, strrep(L.info.modele, '_high_noise', ''));
end
tous = [Y{:}]; ylo = prctile(tous, 0.1); yhi = prctile(tous, 99.9);
pas = [0.1 0.2 0.25 0.5 1 2 5]; barre = pas(find(pas <= (yhi - ylo) / 2, 1, 'last'));
titres = {'1_peu_actives', 'low activity'; '2_actives', 'high activity'};
for a = 1:2
    idx = find(choix(:, 4) == a)';
    fig = figure('Color', 'w', 'Position', [20 20 3000 1800], 'Visible', 'off');
    tl = tiledlayout(fig, numel(idx), 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = idx
        ax = nexttile(tl); hold(ax, 'on');
        t = tt{k}; dur = t(end); xfin = dur * 1.012;
        sc = @(y) 1.2 + 3 * (min(max(y, ylo), yhi) - ylo) / (yhi - ylo);
        plot(ax, t, sc(Y{k}), '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.35);
        plot(ax, t, sc(Y0{k}), '-', 'Color', [0.10 0.45 0.80], 'LineWidth', 1.4);
        cp = find(Y{k} > yhi);
        if ~isempty(cp), plot(ax, t(cp), sc(yhi) + 0.12 + zeros(size(cp)), 'v', 'Color', [0.85 0.1 0.1], 'MarkerFaceColor', [0.85 0.1 0.1], 'MarkerSize', 4); end
        plot(ax, [xfin xfin], [sc(0) sc(barre)], 'k-', 'LineWidth', 2);
        text(ax, xfin + 0.004 * dur, sc(0), '0', 'FontSize', 8);
        text(ax, xfin + 0.004 * dur, sc(barre), sprintf('%g dF/F0', barre), 'FontSize', 8);
        j = find(P{k} > 0); h = min(0.85, 0.3 * P{k}(j));
        plot(ax, [t(j); t(j)], [0.05 + zeros(1, numel(j)); 0.05 + h], '-', 'Color', [0.93 0.60 0.05], 'LineWidth', 1);
        ax.XLim = [0 dur * 1.07]; ax.YLim = [-0.05 4.5]; ax.YTick = 0.3;
        ax.YTickLabel = {sprintf('CASCADE  %.1f ev/min', ev(ses == choix(k, 1) & cel == choix(k, 2)))};
        ax.FontSize = 9; box(ax, 'off');
        title(ax, sprintf('%s  -  %s  -  noise %.1f', nom(k), niv{choix(k, 3), 1}, br(ses == choix(k, 1) & cel == choix(k, 2))), ...
            'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none');
        if k ~= idx(end), ax.XTickLabel = {}; else, xlabel(ax, 'Time (s)'); end
    end
    title(tl, sprintf(['Project dysplasia - CASCADE (closest GC8 model, no resampling, F0 v4) - %s cells, low / medium / high noise.\n' ...
        'Trace = (F - mean F0)/mean F0, SAME scale for all examples (%.2f to %.2f); blue = F0 v4; red triangles = clipped; ticks = spikes'], ...
        titres{a, 2}, ylo, yhi), 'FontSize', 12, 'Interpreter', 'none');
    exportgraphics(fig, fullfile(dex, [titres{a, 1} '.png']), 'Resolution', 110);
    close(fig);
end
% ---------- résumé par session
fig = figure('Color', 'w', 'Position', [50 50 1700 600], 'Visible', 'off');
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
g = R.groupe == "FCD"; coul = [0.80 0.20 0.20; 0.20 0.40 0.80];
lab = {'FCD', 'sham'}; sel = {g, ~g};
champs = {'bruit_median', 'median noise (CASCADE)'; 'ev_min_median', 'median events / min'; 'n_iscell', 'iscell cells'};
for c = 1:3
    ax = nexttile(tl); hold(ax, 'on');
    for b = 1:2
        x = b + 0.15 * randn(sum(sel{b}), 1);
        scatter(ax, x, R.(champs{c, 1})(sel{b}), 30, coul(b, :), 'filled', 'MarkerFaceAlpha', 0.7);
    end
    ax.XTick = 1:2; ax.XTickLabel = lab; ax.XLim = [0.4 2.6]; ylabel(ax, champs{c, 2});
end
title(tl, sprintf('Project dysplasia - CASCADE per session (%d FCD, %d sham sessions)', sum(g), sum(~g)));
exportgraphics(fig, fullfile(dex, 'resume_sessions.png'), 'Resolution', 110);
close(fig);
fprintf('Exemples : %s\n', dex);
end
