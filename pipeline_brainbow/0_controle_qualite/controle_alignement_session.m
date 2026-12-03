function R = controle_alignement_session(d, fig)
%CONTROLE_ALIGNEMENT_SESSION  Alignement Brainbow <-> GCaMP d'une session (QC, 26 nov. 2026).
%   LECTURE SEULE. Affiche :
%   1. recalage_V2.mat (décalages et corrélations du pipeline)
%   2. calcium.tif (image GCaMP des acquisitions Brainbow) contre ops.meanImg
%      (image suite2p) : taille, corrélation, décalage (corrélation de phase)
%   3. décalage global de chaque canal aligné (±15 px) maximisant le contraste
%      dans les masques iscell (cq_decalage_canaux)
%   4. même chose par bloc (3 x 3) : des décalages différents d'un bloc à
%      l'autre = déformation locale, pas une simple translation
%   fig : PNG du composite aligné avec les contours des masques
d = [regexprep(d, '[\\/]+$', '') filesep];
R = struct();
if isfile([d 'recalage_V2.mat'])
    Q = load([d 'recalage_V2.mat']); disp('--- recalage_V2.mat'); disp(Q)
end
A = load([d 'Fall.mat'], 'ops'); mi = double(A.ops.meanImg);
ca = double(imread([d 'calcium.tif'])); if ndims(ca) == 3, ca = sum(ca, 3); end
fprintf('--- calcium.tif %dx%d, meanImg %dx%d\n', size(ca), size(mi));
if isequal(size(ca), size(mi))
    [s, f] = phase(ca, mi);
    R.calcium_vs_meanImg = s;
    fprintf('calcium vs meanImg : corr %.3f, décalage [%d %d] px, pic %.3f\n', corr2(ca, mi), s, f);
    ce = double(A.ops.meanImgE); [s, f] = phase(ca, ce);
    fprintf('calcium vs meanImgE : corr %.3f, décalage [%d %d] px, pic %.3f\n', corr2(ca, ce), s, f);
end
disp('--- décalage global des canaux alignés (contraste dans les masques)')
R.global = cq_decalage_canaux(d, 15); disp(R.global)
% par bloc
noms = {'red', 'green', 'blue'}; fa = strcat(d, 'aligned_', noms, '_V2.tif');
if ~all(cellfun(@isfile, fa)), fa = strcat(d, 'aligned_', noms, '.tif'); end
[stat, est] = charger_masques(d); I = cellfun(@(f) double(imread(f)), fa, 'UniformOutput', false);
sz = size(I{1}); M = false(sz);
for m = find(est(:, 1) == 1)'
    if iscell(stat), st = stat{m}; else, st = stat(m); end
    x = double(st.xpix(:)) + 1; y = double(st.ypix(:)) + 1;
    ok = x >= 1 & x <= sz(2) & y >= 1 & y <= sz(1); M(sub2ind(sz, y(ok), x(ok))) = true;
end
nb = 3; dm = 12; e = round(linspace(1, sz(1) + 1, nb + 1)); g = round(linspace(1, sz(2) + 1, nb + 1));
B = table();
for c = 1:3
    for by = 1:nb
        for bx = 1:nb
            ys = max(e(by), dm + 1):min(e(by + 1) - 1, sz(1) - dm); xs = max(g(bx), dm + 1):min(g(bx + 1) - 1, sz(2) - dm);
            Mb = M(ys, xs); if nnz(Mb) < 200, continue, end
            best = -Inf; c0 = NaN; bd = [0 0];
            for dy = -dm:dm
                for dx = -dm:dm
                    J = I{c}(ys + dy, xs + dx); v = mean(J(Mb)) / mean(J(~Mb));
                    if dx == 0 && dy == 0, c0 = v; end
                    if v > best, best = v; bd = [dx dy]; end
                end
            end
            B = [B; table(string(noms{c}), by, bx, nnz(Mb), round(c0, 3), bd(1), bd(2), round(100 * (best / c0 - 1), 1), ...
                'VariableNames', {'canal', 'bloc_y', 'bloc_x', 'px_masques', 'contraste_0', 'dx', 'dy', 'gain_pct'})]; %#ok<AGROW>
        end
    end
end
R.blocs = B; disp('--- par bloc (décalage qui maximise le contraste ; dx > 0 : l''image doit aller vers la gauche)'); disp(B)
if nargin > 1 && ~isempty(fig)
    comp = zeros([sz 3]);
    for c = 1:3, lo = prctile(I{c}(:), 5); hi = prctile(I{c}(:), 99.7); comp(:, :, c) = min(1, max(0, (I{c} - lo) / (hi - lo))); end
    f = figure('Visible', 'off', 'Position', [50 50 1400 700], 'Color', 'w'); t = tiledlayout(f, 1, 2, 'TileSpacing', 'tight');
    ax = nexttile(t); imshow(comp, 'Parent', ax); hold(ax, 'on')
    contour(ax, M, [0.5 0.5], 'w', 'LineWidth', 0.4); title(ax, 'Brainbow aligné + masques iscell')
    ax = nexttile(t); m2 = mi; lo = prctile(m2(:), 1); hi = prctile(m2(:), 99.7);
    imshow(min(1, max(0, (m2 - lo) / (hi - lo))), 'Parent', ax); hold(ax, 'on')
    contour(ax, M, [0.5 0.5], 'r', 'LineWidth', 0.4); title(ax, 'meanImg suite2p + masques')
    exportgraphics(f, fig, 'Resolution', 150); close(f)
end
end

function [s, force] = phase(a, b)
a = a - mean(a(:)); b = b - mean(b(:));
X = fft2(a) .* conj(fft2(b)); X = X ./ max(abs(X), eps); C = real(ifft2(X));
[force, i] = max(C(:)); [dy, dx] = ind2sub(size(C), i); n = size(C);
s = [mod(dx - 1 + floor(n(2) / 2), n(2)) - floor(n(2) / 2), mod(dy - 1 + floor(n(1) / 2), n(1)) - floor(n(1) / 2)];
end
