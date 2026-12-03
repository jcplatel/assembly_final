function info = brancher_suite2p_recale(session, sous_dossier)
%BRANCHER_SUITE2P_RECALE  Comme brancher_suite2p_refait, pour un suite2p refait
%   AVEC recalage sur le film d'origine (3 déc. 2026, demandé par
%   l'utilisateur ; suite2p_recalage_bruker.py). Le nouveau repère suite2p
%   peut être décalé de l'ancien (film NWB recalé en amont) : la translation
%   entre ancienne et nouvelle meanImg est mesurée (corrélation de phase) et
%   appliquée aux images Brainbow (blue, red, red890, green, calcium) avant le
%   calcul des couleurs (colorcell_maxwellauto). Écrit seulement dans le
%   nouveau dossier.
session = regexprep(char(session), '[\\/]+$', '');
nd = fullfile(session, sous_dossier);
N = load(fullfile(nd, 'Fall.mat'), 'F', 'iscell', 'ops');
A = load(fullfile(session, 'Fall.mat'), 'ops');
m_new = double(N.ops.meanImg); m_old = double(A.ops.meanImg);
[dy, dx, r0, r1] = translation(m_old, m_new);
fprintf('%s : ancienne -> nouvelle meanImg : dy %d, dx %d ; corrélation %.3f avant, %.3f après\n', ...
    session, dy, dx, r0, r1);
info = struct('session', session, 'dossier', nd, 'dy', dy, 'dx', dx, 'r_avant', r0, 'r_apres', r1);
ic = N.iscell(:, 1) == 1;
R = load(fullfile(session, 'data_recording.mat')); r = R.data_recording;
assert(size(N.F, 2) == size(r.F, 2), 'images : nouveau %d, data_recording %d', size(N.F, 2), size(r.F, 2));
% images Brainbow décalées dans le nouveau repère
for c = {'blue.tif', 'red.tif', 'red890.tif', 'green.tif', 'calcium.tif'}
    src = fullfile(session, c{1}); dst = fullfile(nd, c{1});
    if isfile(dst) || ~isfile(src), continue; end
    I = imread(src);
    J = zeros(size(I), 'like', I);
    [h, w] = size(I, [1 2]);
    ys = max(1, 1 + dy):min(h, h + dy); xs = max(1, 1 + dx):min(w, w + dx);
    J(ys, xs, :) = I(ys - dy, xs - dx, :);
    imwrite(J, dst);
end
if ~isfile(fullfile(nd, 'colorcell_MaxwellAuto.mat'))
    cc = colorcell_maxwellauto(nd, true);
else
    S = load(fullfile(nd, 'colorcell_MaxwellAuto.mat'), 'colorcell'); cc = S.colorcell;
end
fd = fullfile(nd, 'data_recording.mat');
if ~isfile(fd)
    r.F = double(N.F(ic, :));
    r.path = string(nd);
    r.F_source = sprintf(['suite2p 1.1 refait AVEC recalage (%s, suite2p_recalage_bruker.py, réglage A), ' ...
        'film Bruker d''origine ; F brut des cellules iscell = 1 ; images Brainbow décalées de dy %d, dx %d ; ' ...
        'vitesse et position copiées de %s'], sous_dossier, dy, dx, fullfile(session, 'data_recording.mat'));
    data_recording = r; %#ok<NASGU>
    save(fd, 'data_recording');
end
info.n_cellules = sum(ic); info.n_images = size(N.F, 2);
info.pct_colorees = 100 * mean(cc(:) >= 1 & cc(:) <= 7);
end

function [dy, dx, r0, r1] = translation(a, b)
% décalage entier (dy, dx) tel que b(y, x) ≈ a(y - dy, x - dx)
a = a - mean(a(:)); b = b - mean(b(:));
X = fft2(b) .* conj(fft2(a)); X = X ./ max(abs(X), eps);
c = real(ifft2(X)); [~, k] = max(c(:)); [iy, ix] = ind2sub(size(c), k);
dy = iy - 1; dx = ix - 1;
if dy > size(c, 1) / 2, dy = dy - size(c, 1); end
if dx > size(c, 2) / 2, dx = dx - size(c, 2); end
r0 = corr(a(:), b(:));
s = circshift(a, [dy dx]);
m = 20; r1 = corr(reshape(s(m:end - m, m:end - m), [], 1), reshape(b(m:end - m, m:end - m), [], 1));
end
