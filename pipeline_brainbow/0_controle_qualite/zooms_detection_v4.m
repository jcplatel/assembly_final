function zooms_detection_v4(session, cellules, n_zooms)
%ZOOMS_DETECTION_V4  Zooms de 20 s sur quelques cellules pour juger si la
%   détection CASCADE calibrée (resultats_v4_calibre) est trop stricte
%   (1er déc. 2026, demandé par l'utilisateur).
%   Pour chaque cellule : n_zooms fenêtres de repos, la moitié centrée sur
%   les plus grands pics ΔF/F v4, l'autre moitié sur des images où A108
%   détecte et pas la nouvelle (fenêtres espacées d'au moins 30 s).
%   Haut : ΔF/F A108 (gris) et v4 (noir), même échelle pour tout ;
%   traits bleu = findpeaks, orange = CASCADE A108, rouge = nouvelle.
%   Bas : probabilité de PA de CASCADE (sur ΔF/F v4) ; chaque événement
%   (prob > 0,04 contiguë) est annoté de sa masse, vert si gardé
%   (masse >= seuil calibré de la cellule), gris sinon.
%   Sortie : resultats_v4_calibre\comparaison_A108\<session>_zooms.png
if nargin < 3, n_zooms = 6; end
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
dA = fullfile(r, 'resultats_cascade75_mpd6'); dN = fullfile(r, 'resultats_v4_calibre');
A = load(fullfile(dA, session, 'pretraitement.mat'), 'DFF0', 'Raster', 'WinRest', 'sampling_rate', 'opts_utilisees');
N = load(fullfile(dN, session, 'pretraitement.mat'), 'DFF0', 'Raster', 'diagnostic');
C = load(fullfile(dN, session, 'cache', 'calibre', 'reel', ...
    ['cascade_' N.diagnostic.bouffees.opts.modele '.mat']), 'spike_prob');
fs = A.sampling_rate; nz = size(A.DFF0, 2); t = (0:nz - 1) / fs;
repos = false(1, nz); repos(A.WinRest) = true;
ou = A.opts_utilisees;
FP = transient_detection_shot_theta2(sgolayfilt(double(A.DFF0(cellules, :))', 3, ou.SG_window)', ...
    ou.MinPeakDistance, ou.threshold_peak, A.WinRest, A.DFF0(cellules, :), false);
B = N.diagnostic.bouffees;
xa = double(A.DFF0(cellules, :)); xn = double(N.DFF0(cellules, :));
yl = [min(prctile(xn, 0.5, 2)), max(max(xn(:, repos)))]; yl(2) = yl(2) + 0.25 * diff(yl);
demi = round(10 * fs); ecart = round(30 * fs);
fig = figure('Visible', 'off', 'Position', [20 20 330 * n_zooms, 430 * numel(cellules)]);
tl = tiledlayout(fig, 2 * numel(cellules), n_zooms, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, {sprintf('%s — zooms de 20 s (repos)', strrep(erase(session, '_sans_indice'), '_', ' ')), ...
    'haut : gris ΔF/F A108, noir ΔF/F v4 ; traits bleu findpeaks, orange CASCADE A108, rouge nouvelle', ...
    'bas : probabilité de PA CASCADE (ΔF/F v4) ; chiffres = masse de l''événement, vert gardé, gris rejeté (seuil calibré en titre)'});
for j = 1:numel(cellules)
    c = cellules(j);
    p = double(C.spike_prob(c, :)); p(isnan(p)) = 0;
    % centres : grands pics v4 puis désaccords A108 seul
    centres = [];
    [~, o] = sort(xn(j, :) .* repos, 'descend');
    centres = choisir(o, centres, ceil(n_zooms / 2), ecart, demi, nz);
    seul = find(A.Raster(c, :) > 0 & N.Raster(c, :) == 0 & repos);
    rng(1); seul = seul(randperm(numel(seul)));
    centres = choisir(seul, centres, n_zooms, ecart, demi, nz);
    o2 = o; centres = choisir(o2(1:5:end), centres, n_zooms, ecart, demi, nz);
    centres = sort(centres);
    ev = bwconncomp(p > 0.04);
    masses = cellfun(@(k) sum(p(k)), ev.PixelIdxList);
    debut = cellfun(@(k) k(1), ev.PixelIdxList);
    for z = 1:numel(centres)
        w = max(1, centres(z) - demi):min(nz, centres(z) + demi);
        ax = nexttile(tl, (2 * j - 2) * n_zooms + z); hold(ax, 'on');
        plot(ax, t(w), xa(j, w), 'Color', [0.65 0.65 0.65], 'LineWidth', 0.6);
        plot(ax, t(w), xn(j, w), 'k', 'LineWidth', 0.7); yline(ax, 0, 'b:');
        h = diff(yl);
        L = {FP(j, :), [0 0.45 0.9]; A.Raster(c, :), [0.95 0.55 0]; N.Raster(c, :), [0.85 0 0]};
        for l = 1:3
            y = yl(2) - h * (0.04 + 0.07 * (l - 1)); kk = w(L{l, 1}(w) > 0);
            plot(ax, [t(kk); t(kk)], [y - 0.025 * h; y + 0.025 * h] .* ones(1, numel(kk)), 'Color', L{l, 2}, 'LineWidth', 1.2);
        end
        xlim(ax, t(w([1 end]))); ylim(ax, yl); box(ax, 'on');
        if z == 1, ylabel(ax, sprintf('c%d  ΔF/F', c)); end
        if z == 1 && j == 1   % barre d'échelle 0,2 ΔF/F
            x0 = t(w(1)) + 0.5; plot(ax, [x0 x0], yl(1) + [0.05 0.25] * 1, 'k', 'LineWidth', 2);
            text(ax, x0 + 0.2, yl(1) + 0.15, '0,2 ΔF/F', 'FontSize', 7);
        end
        if z == 1
            title(ax, sprintf('c%d : bruit %.1f, seuil masse %.2f, PA bruts %d → gardés %d', c, B.bruit(c), ...
                B.seuil_masse(c), round(B.PA_bruts(c)), round(B.PA_gardes(c))), 'FontSize', 8, 'FontWeight', 'normal', ...
                'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.01]);
        end
        ax2 = nexttile(tl, (2 * j - 1) * n_zooms + z); hold(ax2, 'on');
        area(ax2, t(w), p(w), 'FaceColor', [0.55 0.55 0.85], 'EdgeColor', 'none');
        yline(ax2, 0.04, ':');
        for e = find(debut >= w(1) & debut <= w(end))
            k = ev.PixelIdxList{e}; [pm, im] = max(p(k));
            garde = masses(e) >= B.seuil_masse(c);
            text(ax2, t(k(im)), pm + 0.03, sprintf('%.2f', masses(e)), 'FontSize', 7, 'HorizontalAlignment', 'center', ...
                'Color', ternaire(garde, [0 0.55 0], [0.45 0.45 0.45]), 'FontWeight', ternaire(garde, 'bold', 'normal'));
        end
        xlim(ax2, t(w([1 end]))); ylim(ax2, [0 max(0.3, max(p(w)) + 0.08)]); box(ax2, 'on');
        if z == 1, ylabel(ax2, 'prob. PA'); end
        if j == numel(cellules), xlabel(ax2, 'temps (s)'); end
    end
end
f = fullfile(dN, 'comparaison_A108', [erase(session, '_sans_indice') '_zooms.png']);
exportgraphics(fig, f, 'Resolution', 100); close(fig);
fprintf('%s\n', f);
end

function centres = choisir(cand, centres, n, ecart, demi, nz)
for k = cand(:)'
    if numel(centres) >= n, break; end
    if k <= demi || k > nz - demi, continue; end
    if isempty(centres) || all(abs(centres - k) >= ecart), centres(end + 1) = k; end %#ok<AGROW>
end
end

function v = ternaire(c, a, b)
if c, v = a; else, v = b; end
end
