function inverses_qui_fixent_seuil(session, cellules)
%INVERSES_QUI_FIXENT_SEUIL  Montre les événements CASCADE de la trace
%   inversée (2·médiane − ΔF/F v4) qui fixent le seuil calibré, à côté des
%   vrais événements (1er déc. 2026, demandé : détection jugée trop stricte).
%   Pour chaque cellule : les 4 plus gros événements inversés au repos
%   (trace inversée + prob.), et la masse / le pic de prob. de tous les
%   événements réels et inversés (nuage).
%   Sortie : resultats_v4_calibre\comparaison_A108\<session>_inverses.png
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
dN = fullfile(r, 'resultats_v4_calibre');
N = load(fullfile(dN, session, 'pretraitement.mat'), 'DFF0', 'WinRest', 'sampling_rate', 'diagnostic');
m = N.diagnostic.bouffees.opts.modele;
R = load(fullfile(dN, session, 'cache', 'calibre', 'reel', ['cascade_' m '.mat']), 'spike_prob');
I = load(fullfile(dN, session, 'cache', 'calibre', 'inverse', ['cascade_' m '.mat']), 'spike_prob');
fs = N.sampling_rate; nz = size(N.DFF0, 2); t = (0:nz - 1) / fs;
repos = false(1, nz); repos(N.WinRest) = true;
B = N.diagnostic.bouffees;
fig = figure('Visible', 'off', 'Position', [20 20 1900 520 * numel(cellules)]);
tl = tiledlayout(fig, 2 * numel(cellules), 5, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, {sprintf('%s — événements de la trace INVERSÉE qui fixent le seuil', strrep(erase(session, '_sans_indice'), '_', ' ')), ...
    'haut : trace inversée (rouge) et ΔF/F v4 (gris) ; bas : prob. CASCADE sur la trace inversée ; droite : masse contre pic, réel (noir) / inversé (rouge)'});
demi = round(5 * fs);
for j = 1:numel(cellules)
    c = cellules(j);
    x = double(N.DFF0(c, :)); xi = 2 * median(x(repos), 'omitnan') - x;
    [mr, pr] = evenements(double(R.spike_prob(c, :)), repos);
    [mi, pi_, ki] = evenements(double(I.spike_prob(c, :)), repos);
    [~, o] = sort(mi, 'descend');
    for z = 1:4
        if z > numel(o), break; end
        k = ki{o(z)}; ce = k(round(end / 2)); w = max(1, ce - demi):min(nz, ce + demi);
        ax = nexttile(tl, (2 * j - 2) * 5 + z); hold(ax, 'on');
        plot(ax, t(w), x(w), 'Color', [0.7 0.7 0.7]); plot(ax, t(w), xi(w), 'r', 'LineWidth', 0.8);
        yline(ax, 0, 'b:'); xlim(ax, t(w([1 end]))); ylim(ax, [-0.4 1]); box(ax, 'on');
        title(ax, sprintf('c%d inversé n°%d : masse %.2f, pic %.2f', c, z, mi(o(z)), pi_(o(z))), 'FontSize', 8, 'FontWeight', 'normal');
        if z == 1, ylabel(ax, 'ΔF/F'); end
        ax = nexttile(tl, (2 * j - 1) * 5 + z);
        area(ax, t(w), double(I.spike_prob(c, w)), 'FaceColor', [0.9 0.5 0.5], 'EdgeColor', 'none');
        xlim(ax, t(w([1 end]))); ylim(ax, [0 1]); if z == 1, ylabel(ax, 'prob. (inversé)'); end
    end
    ax = nexttile(tl, (2 * j - 2) * 5 + 5, [2 1]); hold(ax, 'on');
    scatter(ax, mr, pr, 10, 'k', 'filled', 'MarkerFaceAlpha', 0.5);
    scatter(ax, mi, pi_, 14, 'r', 'filled', 'MarkerFaceAlpha', 0.7);
    xline(ax, B.seuil_masse(c), 'g--', sprintf('seuil %.2f', B.seuil_masse(c)));
    xlabel(ax, 'masse'); ylabel(ax, 'pic de prob.'); box(ax, 'on');
    title(ax, sprintf('c%d : %d réels, %d inversés', c, numel(mr), numel(mi)), 'FontSize', 8, 'FontWeight', 'normal');
    fprintf('c%d : inversés masse>1 : %d (pic médian %.2f) ; réels masse>1 : %d (pic médian %.2f) ; seuil %.2f\n', c, ...
        sum(mi > 1), median(pi_(mi > 1)), sum(mr > 1), median(pr(mr > 1)), B.seuil_masse(c));
end
f = fullfile(dN, 'comparaison_A108', [erase(session, '_sans_indice') '_inverses.png']);
exportgraphics(fig, f, 'Resolution', 100); close(fig); fprintf('%s\n', f);
end

function [masse, pic, idx] = evenements(p, repos)
p(isnan(p)) = 0; cc = bwconncomp(p > 0.04 & repos);
idx = cc.PixelIdxList;
masse = cellfun(@(k) sum(p(k)), idx); pic = cellfun(@(k) max(p(k)), idx);
end
