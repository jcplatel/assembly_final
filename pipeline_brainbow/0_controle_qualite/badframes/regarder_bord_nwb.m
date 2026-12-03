function regarder_bord_nwb(fichier_nwb, fall, images, sortie_png)
%REGARDER_BORD_NWB  Images du film NWB recalé (repère suite2p) au repos et
%   pendant un creux de course, profil moyen des lignes et colonnes de bord.
%   3 déc. 2026, demandé par l'utilisateur. Lecture seule (quelques images).
%   images : indices des images à montrer (1re = référence au repos).
ds = '/acquisition/motion_corrected_ci_movie/data';
I = h5info(fichier_nwb, ds); sz = I.Dataspace.Size;
O = load(fall, 'ops'); M = double(O.ops.meanImg);
n = numel(images);
fig = figure('Visible', 'off', 'Position', [20 20 420 * n 900]);
tl = tiledlayout(fig, 2, n, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'film NWB recalé (transposé = repère suite2p) ; en bas : moyenne des 40 premières lignes (haut de l''image)');
X = cell(1, n);
for i = 1:n
    X{i} = double(h5read(fichier_nwb, ds, [1 1 images(i)], [sz(1) sz(2) 1])).';
end
cl = prctile(X{1}(:), [1 99.5]);
for i = 1:n
    ax = nexttile(tl, i);
    imagesc(ax, X{i}, cl); axis(ax, 'image'); colormap(ax, gray);
    title(ax, sprintf('image %d ; min %g, ligne 1 : moy %.0f', images(i), min(X{i}(:)), mean(X{i}(1, :))));
end
for i = 1:n
    ax = nexttile(tl, n + i); hold(ax, 'on');
    plot(ax, 1:40, mean(X{i}(1:40, :), 2), 'k', 'LineWidth', 1.2);
    plot(ax, 1:40, mean(M(1:40, :), 2), 'c');
    xlabel(ax, 'ligne depuis le haut (px)'); ylabel(ax, 'intensité moyenne');
    legend(ax, {'image', 'meanImg suite2p'}, 'Location', 'southeast'); box(ax, 'on');
end
exportgraphics(fig, sortie_png, 'Resolution', 90); close(fig);
end
