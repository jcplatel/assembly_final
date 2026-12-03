function R = comparer_suite2p(ancien, nouveau, fichier_fig, nom)
%COMPARER_SUITE2P  Anciens masques suite2p contre ceux refaits (26 nov. 2026).
%   ancien  : dossier de l'ancien Fall.mat (masques_corriges.mat utilisé s'il existe)
%   nouveau : dossier du nouveau Fall.mat (suite2p_20261126\plane0)
%   Mêmes mesures des deux côtés (cellules iscell = 1) : nombre, taille,
%   contraste des masques sur meanImg (masque / anneau de 2 à 5 px hors des
%   autres masques), allongement, activité sur F - 0,7 Fneu (bruit, part des
%   cellules avec >= 3 grands transients > 6 x bruit), décalage entre les deux
%   meanImg, cellules retrouvées (centres à moins de 4 px après décalage).
%   Lecture seule. R : table à 2 lignes (ancien, nouveau).
um = 705 / 512; rayon = 4;
[A.stat, A.est, corr_] = charger_masques(ancien);
Q = load(fullfile(ancien, 'Fall.mat'), 'F', 'Fneu', 'ops'); A.F = Q.F; A.Fneu = Q.Fneu; A.ops = Q.ops;
Q = load(fullfile(nouveau, 'Fall.mat'), 'F', 'Fneu', 'ops', 'stat', 'iscell');
B = struct('stat', {Q.stat}, 'est', Q.iscell, 'F', Q.F, 'Fneu', Q.Fneu, 'ops', Q.ops); clear Q
fs = double(B.ops.fs);
G = {mesurer(A, um, fs), mesurer(B, um, fs)};
% décalage entre les meanImg (corrélation de phase) puis appariement
[dy, dx, c] = decalage(double(A.ops.meanImg), double(B.ops.meanImg));
ca = [G{1}.cx G{1}.cy] - [dx dy]; cb = [G{2}.cx G{2}.cy];   % ancien ramené sur le nouveau
dab = min(pdist2(ca, cb), [], 2); dba = min(pdist2(cb, ca), [], 2);
R = table({'ancien'; 'nouveau'}, 'VariableNames', {'version'});
ch = {'n_roi', 'n_cell', 'npix', 'diam_um', 'contraste', 'pct_allonges', 'pct_px_partages', 'bruit', 'asym', 'pct_grands', 'grands_min'};
for k = 1:numel(ch), R.(ch{k}) = [G{1}.(ch{k}); G{2}.(ch{k})]; end
R.retrouvees_pct = [100 * mean(dab < rayon); 100 * mean(dba < rayon)];
R.decal_px = [0; hypot(dx, dy)]; R.corr_meanImg = [1; c];
R.masques_corriges = [double(corr_); 0];
if nargin >= 3 && ~isempty(fichier_fig)
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [20 20 1800 950]);
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('%s : ancien suite2p (gauche) / refait réglage A (milieu)', nom), 'Interpreter', 'none');
    for v = 1:2
        ax = nexttile(tl, v); I = gris(v == 1, A, B); image(ax, repmat(I, 1, 1, 3)); axis(ax, 'image', 'off'); hold(ax, 'on');
        for j = 1:numel(G{v}.contour), plot(ax, G{v}.contour{j}(:, 1), G{v}.contour{j}(:, 2), 'Color', [1 .8 0], 'LineWidth', .4); end
        title(ax, sprintf('%d cellules / %d ROI ; %.1f um ; contraste %.2f ; %.0f%% grands transients', G{v}.n_cell, ...
            G{v}.n_roi, G{v}.diam_um, G{v}.contraste, G{v}.pct_grands));
    end
    ax = nexttile(tl, 3); I = gris(false, A, B); image(ax, repmat(I, 1, 1, 3)); axis(ax, 'image', 'off'); hold(ax, 'on');
    for j = 1:numel(G{1}.contour), plot(ax, G{1}.contour{j}(:, 1) - dx, G{1}.contour{j}(:, 2) - dy, 'r', 'LineWidth', .4); end
    for j = 1:numel(G{2}.contour), plot(ax, G{2}.contour{j}(:, 1), G{2}.contour{j}(:, 2), 'c', 'LineWidth', .4); end
    title(ax, sprintf('rouge ancien, cyan nouveau ; retrouvées %.0f%% / %.0f%% ; décalage %.1f px', R.retrouvees_pct, hypot(dx, dy)));
    for v = 1:2
        ax = nexttile(tl, 3 + v); hold(ax, 'on'); [~, o] = sort(G{v}.ng, 'descend'); o = o(round(linspace(1, numel(o), 20)));
        t = (0:size(G{v}.dff, 2) - 1) / fs / 60;
        for i = 1:numel(o), plot(ax, t(1:3:end), G{v}.dff(o(i), 1:3:end) / (6 * G{v}.sd(o(i))) + i, 'LineWidth', .3, 'Color', [.15 .3 .5]); end
        axis(ax, 'tight'); xlabel(ax, 'min'); title(ax, '20 cellules, du plus au moins actif (unité = 6 x bruit)');
    end
    ax = nexttile(tl, 6); hold(ax, 'on');
    histogram(ax, G{1}.contr, 0.9:0.02:2, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', 'r', 'LineWidth', 1.2);
    histogram(ax, G{2}.contr, 0.9:0.02:2, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', 'c', 'LineWidth', 1.2);
    legend(ax, {'ancien', 'nouveau'}, 'Box', 'off'); xlabel(ax, 'contraste du masque'); box(ax, 'off');
    exportgraphics(fig, fichier_fig, 'Resolution', 90); close(fig);
end
end


function G = mesurer(S, um, fs)
ic = find(S.est(:, 1) == 1); sz = double([S.ops.Ly S.ops.Lx]); mi = double(S.ops.meanImg);
n = numel(ic); X = cell(n, 1); Y = X; npix = zeros(n, 1); cx = npix; cy = npix;
toutes = false(sz); nrec = zeros(sz);
for j = 1:n
    st = S.stat; if iscell(st), st = st{ic(j)}; else, st = st(ic(j)); end
    x = double(st.xpix(:)) + 1; y = double(st.ypix(:)) + 1;
    if isfield(st, 'overlap') && numel(st.overlap) == numel(x), k = ~logical(st.overlap(:)); if any(k), x = x(k); y = y(k); end, end
    ok = x >= 1 & y >= 1 & x <= sz(2) & y <= sz(1); x = x(ok); y = y(ok);
    X{j} = x; Y{j} = y; npix(j) = numel(x); cx(j) = mean(x); cy(j) = mean(y);
    toutes(sub2ind(sz, y, x)) = true; nrec(sub2ind(sz, y, x)) = nrec(sub2ind(sz, y, x)) + 1;
end
contr = nan(n, 1); al = nan(n, 1); cont = cell(n, 1);
for j = 1:n
    y0 = max(1, min(Y{j}) - 6); y1 = min(sz(1), max(Y{j}) + 6); x0 = max(1, min(X{j}) - 6); x1 = min(sz(2), max(X{j}) + 6);
    bw = false(y1 - y0 + 1, x1 - x0 + 1); bw(sub2ind(size(bw), Y{j} - y0 + 1, X{j} - x0 + 1)) = true;
    p = regionprops(bw, 'Area', 'MajorAxisLength', 'MinorAxisLength'); [~, g] = max([p.Area]);
    al(j) = p(g).MajorAxisLength / max(p(g).MinorAxisLength, 1);
    an = imdilate(bw, strel('disk', 5, 0)) & ~imdilate(bw, strel('disk', 2, 0)) & ~toutes(y0:y1, x0:x1);
    I = mi(y0:y1, x0:x1); if any(an(:)), contr(j) = mean(I(bw)) / mean(I(an)); end
    b = bwboundaries(bw, 'noholes'); [~, g] = max(cellfun(@numel, b)); cont{j} = [b{g}(:, 2) + x0 - 1, b{g}(:, 1) + y0 - 1];
end
% activité : F - 0,7 Fneu, dF/F (8e percentile glissant 60 s), lissé (Savitzky-Golay 7)
T = double(S.F(ic, :)) - 0.7 * double(S.Fneu(ic, :));
w = round(60 * fs);
base = zeros(size(T));
for i = 1:n, base(i, :) = movmin(movmax(smoothdata(T(i, :), 'gaussian', round(10 * fs)), w), w); end
dff = (T - base) ./ max(abs(base), 1e-3 * max(abs(T), [], 2) + eps);
sd = 1.4826 * median(abs(diff(dff, 1, 2)), 2) / sqrt(2);   % bruit sur le signal brut
dff = sgolayfilt(dff, 3, 7, [], 2);
ng = zeros(n, 1);
for i = 1:n
    [~, ~, ~, pr] = findpeaks(dff(i, :), 'MinPeakDistance', 2, 'MinPeakProminence', 6 * sd(i)); ng(i) = numel(pr);
end
G.n_roi = size(S.est, 1); G.n_cell = n; G.npix = median(npix); G.diam_um = 2 * sqrt(median(npix) / pi) * um;
G.contraste = median(contr, 'omitnan'); G.contr = contr; G.pct_allonges = 100 * mean(al > 2.5);
G.pct_px_partages = 100 * sum(nrec(:) > 1) / max(sum(nrec(:) > 0), 1);
G.bruit = median(100 * sd); G.asym = median(skewness(dff, 1, 2), 'omitnan');
G.pct_grands = 100 * mean(ng >= 3); G.grands_min = mean(ng) / (size(T, 2) / fs / 60); G.ng = ng; G.sd = sd;
G.dff = dff; G.cx = cx; G.cy = cy; G.contour = cont;
end


function [dy, dx, c] = decalage(a, b)
a = (a - mean(a(:))) / std(a(:)); b = (b - mean(b(:))) / std(b(:));
X = fft2(a) .* conj(fft2(b)); r = real(ifft2(X ./ max(abs(X), eps)));
[~, k] = max(r(:)); [dy, dx] = ind2sub(size(r), k); dy = dy - 1; dx = dx - 1;
sz = size(a); if dy > sz(1) / 2, dy = dy - sz(1); end, if dx > sz(2) / 2, dx = dx - sz(2); end
bs = circshift(b, [dy dx]); c = corr(a(:), bs(:));
end


function I = gris(ancien, A, B)
if ancien, I = double(A.ops.meanImg); else, I = double(B.ops.meanImg); end
I = min(1, max(0, (I - prctile(I(:), 1)) / max(prctile(I(:), 99.5) - prctile(I(:), 1), eps)));
end
