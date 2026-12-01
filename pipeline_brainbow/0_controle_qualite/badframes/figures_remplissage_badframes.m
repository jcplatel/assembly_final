function figures_remplissage_badframes(dossier_sortie)
%FIGURES_REMPLISSAGE_BADFRAMES  Exemples de remplissage des bad frames
%   (linéaire, linéaire + bruit blanc, linéaire + bruit Fourier), sur dF/F0
%   non lissé (DFF0 de pretraitement.mat, A108).
%   Fig. 1 : trous artificiels de 3 s et 60 s dans une zone propre, vraie
%            trace en gris dessous.
%   Fig. 2 : vraie plage de 65 s de 444119 220919 plane0 (3 cellules).
%   1 déc. 2026.
if nargin < 1, dossier_sortie = 'D:\claude\brainbow project\reports'; end
addpath(fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), '1_fonctionnel'));
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6\';
meth = {'lineaire', 'lineaire_bruit', 'lineaire_fourier'};
noms = {'Linéaire (actuel)', 'Linéaire + bruit blanc', 'Linéaire + bruit Fourier'};
coul = [0.85 0.2 0.2; 0.1 0.45 0.8; 0.2 0.6 0.2];

%% Fig. 1 : trous artificiels
S = load([r '446178_14062025_plane0_sans_indice\pretraitement.mat'], 'DFF0', 'bad_frames', 'sampling_rate');
X = double(S.DFF0); fs = S.sampling_rate; Nz = size(X, 2);
bad = logical(movmax(double(logical(S.bad_frames(:)')), [round(20*fs) round(20*fs)]));
durees = [3 60];
fig = figure('Color', 'w', 'Position', [50 50 1500 900], 'Visible', 'off');
tl = tiledlayout(3, 2, 'TileSpacing', 'compact');
rng(3);
for j = 1:2
    L = round(durees(j) * fs); fen = round((L + 60 * fs) / 2);
    % zone propre de taille L + 60 s, cellule la plus active dedans
    for essai = 1:200
        t0 = randi([fen + 1, Nz - L - fen]); z = t0 - fen:t0 + L - 1 + fen;
        if ~any(bad(z)), break, end
    end
    g = t0:t0 + L - 1;
    [~, c] = max(prctile(X(:, g), 99, 2) - median(X(:, z), 2));
    trou = false(1, Nz); trou(g) = true;
    t = (z - t0) / fs;
    for m = 1:3
        y = remplir_badframes(X(c, :), trou, meth{m}, fs, 1);
        nexttile((m - 1) * 2 + j); hold on
        yl = [min(X(c, z)) max(X(c, z))]; yl = yl + [-0.05 0.05] * diff(yl);
        patch([0 L L 0] / fs, yl([1 1 2 2]), [1 0.95 0.8], 'EdgeColor', 'none');
        plot(t, X(c, z), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);
        plot(t(ismember(z, g)), y(g), 'Color', coul(m, :), 'LineWidth', 1);
        ylim(yl); xlim(t([1 end])); box off
        if m == 1, title(sprintf('Trou artificiel de %g s (cellule %d)', durees(j), c)); end
        if j == 1, ylabel({noms{m}, 'dF/F0'}); end
        if m == 3, xlabel('temps depuis le début du trou (s)'); end
    end
end
title(tl, '446178 14062025 plane0 — gris : vraie trace ; couleur : remplissage du trou (fond jaune)');
exportgraphics(fig, fullfile(dossier_sortie, 'badframes_exemples_trous_artificiels.png'), 'Resolution', 130);
close(fig);

%% Fig. 2 : vraie plage de 65 s
S = load([r '444119_220919_plane0_sans_indice\pretraitement.mat'], 'DFF0', 'bad_frames', 'sampling_rate');
X = double(S.DFF0); fs = S.sampling_rate;
b = logical(S.bad_frames(:)');
d = diff([0 b 0]); deb = find(d == 1); fin = find(d == -1) - 1;
[~, k] = max(fin - deb); g = deb(k):fin(k);
z = max(1, deb(k) - round(60*fs)):min(numel(b), fin(k) + round(60*fs));
t = (z - deb(k)) / fs;
act = prctile(X(:, z(~b(z))), 99, 2) - median(X(:, z(~b(z))), 2);
[~, o] = sort(act, 'descend'); cells = o([1 round(end/4) round(end/2)]);
fig = figure('Color', 'w', 'Position', [50 50 1500 900], 'Visible', 'off');
tl = tiledlayout(3, 3, 'TileSpacing', 'compact');
for i = 1:3
    c = cells(i);
    for m = 1:3
        y = remplir_badframes(X(c, :), b, meth{m}, fs, 1);
        nexttile((i - 1) * 3 + m); hold on
        yv = y(z); yl = [min(yv) max(yv)]; yl = yl + [-0.05 0.05] * diff(yl);
        patch(([g(1) g(end) g(end) g(1)] - deb(k)) / fs, yl([1 1 2 2]), [1 0.95 0.8], 'EdgeColor', 'none');
        x2 = y(z); dedans = ismember(z, g);
        plot(t, x2, 'Color', [0.3 0.3 0.3], 'LineWidth', 0.7);
        x2(~dedans) = NaN; plot(t, x2, 'Color', coul(m, :), 'LineWidth', 0.9);
        ylim(yl); xlim(t([1 end])); box off
        if i == 1, title(noms{m}); end
        if m == 1, ylabel(sprintf('cellule %d  dF/F0', c)); end
        if i == 3, xlabel('temps depuis le début de la plage (s)'); end
    end
end
title(tl, sprintf('444119 220919 plane0 — vraie plage de bad frames de %.0f s (fond jaune)', numel(g) / fs));
exportgraphics(fig, fullfile(dossier_sortie, 'badframes_exemples_plage_65s_444119.png'), 'Resolution', 130);
close(fig);
end
