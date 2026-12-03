function montrer_roi_s2p20261203(plan, roi0, sortie)
%MONTRER_ROI_S2P20261203  Une ROI du suite2p refait (443669 220614, dossier
%   suite2p_20261203), numérotée comme dans l'interface suite2p (à partir de 0).
%   Haut : F brute (Fall.F) et F0 v4 ; milieu : ΔF/F v4 corrigé avec les PA ;
%   bas : corrXY du nouveau recalage. Bad frames (gris) et course (orange) sur
%   les trois. F0, ΔF/F, PA, bad frames et course : ceux de l'analyse voie 1
%   (resultats_v4_s2p20261203_443669\<session>\pretraitement.mat).
%   3 déc. 2026, demandé par l'utilisateur. Lecture seule des données brutes.
%   ex. montrer_roi_s2p20261203(0, 63, dossier)
if ~isfolder(sortie), mkdir(sortie); end
session = sprintf('443669_220614_plane%d_sans_indice', plan);
d = sprintf('E:\\Data\\Aurelie\\data\\nocues\\443669\\220614_plane%d\\suite2p_20261203\\plane0', plan);
S = load(fullfile(d, 'Fall.mat'), 'F', 'iscell', 'ops');
r = fullfile('E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_v4_s2p20261203_443669', session);
V = load(fullfile(r, 'pretraitement.mat'), 'DFF0', 'Fzero', 'Raster', 'bad_frames', 'WinActive', 'sampling_rate');
ic = find(S.iscell(:, 1) == 1);
ligne = find(ic == roi0 + 1);
assert(~isempty(ligne), 'ROI %d du plan %d : pas classée cellule (iscell = 0)', roi0, plan);
f = double(S.F(roi0 + 1, :)); nz = numel(f);
assert(size(V.DFF0, 2) == nz, 'images : Fall %d, pipeline %d', nz, size(V.DFF0, 2));
fs = V.sampling_rate; t = (0:nz - 1) / fs;
bad = logical(V.bad_frames(:)');
course = false(1, nz); course(V.WinActive) = true;
cxy = double(S.ops.corrXY(:)'); md = movmedian(cxy, 300);
f0 = double(V.Fzero(ligne, :)); dff = double(V.DFF0(ligne, :));

fig = figure('Visible', 'off', 'Position', [30 30 1600 900]);
tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, {sprintf('443669 220614 p%d, suite2p refait (20261203) : ROI %d (cellule %d de l''analyse)', plan, roi0, ligne), ...
    'gris = bad frames ; orange = course ; traits rouges = PA (CASCADE fixe 0,7 / 0,25)'});
ax1 = nexttile(tl); yl = [prctile(f, 0.1), max(f)]; yl = yl + [-0.05 0.08] * diff(yl);
fond(ax1, t, course, bad, yl);
plot(ax1, t, f, 'k', 'LineWidth', 0.5); plot(ax1, t, f0, 'r', 'LineWidth', 1.3);
ylim(ax1, yl); ylabel(ax1, 'F brute'); legend(ax1, ax1.Children(1:2), {'F0 v4', 'F brute'}, 'Location', 'northeast');
ax2 = nexttile(tl); yd = [prctile(dff, 0.1), max(dff)]; yd = yd + [-0.05 0.15] * diff(yd);
fond(ax2, t, course, bad, yd);
plot(ax2, t, dff, 'k', 'LineWidth', 0.5); plot(ax2, t([1 end]), [0 0], ':', 'Color', [0.4 0.4 0.4]);
k = find(V.Raster(ligne, :) > 0);
plot(ax2, [t(k); t(k)], repmat(yd(2) - diff(yd) * [0.01; 0.08], 1, numel(k)), 'r-');
ylim(ax2, yd); ylabel(ax2, 'ΔF/F v4'); title(ax2, sprintf('%d PA', numel(k)), 'FontWeight', 'normal');
ax3 = nexttile(tl); yl = [min(cxy), max(cxy)]; yl = yl + [-0.03 0.03] * diff(yl);
fond(ax3, t, course, bad, yl);
plot(ax3, t, cxy, 'k', 'LineWidth', 0.5); plot(ax3, t, md, 'c', 'LineWidth', 1);
ylim(ax3, yl); ylabel(ax3, 'corrXY'); xlabel(ax3, 'temps (s) ; cyan = médiane glissante 300 images');
linkaxes([ax1 ax2 ax3], 'x'); xlim(ax1, t([1 end]));
base = fullfile(sortie, sprintf('443669_220614_p%d_roi%d', plan, roi0));
exportgraphics(fig, [base '.png'], 'Resolution', 90);
set(fig, 'Visible', 'on'); savefig(fig, [base '.fig']); close(fig);
fprintf('%s.png / .fig ; %d bad frames, %d PA\n', base, sum(bad), numel(k));
end

function fond(ax, t, course, bad, yl)
hold(ax, 'on');
masques = {course, bad}; couls = {[1 0.85 0.6], [0.45 0.45 0.45]}; alphas = [0.6 0.45];
for j = 1:2
    cc = bwconncomp(masques{j});
    for i = 1:cc.NumObjects
        s = cc.PixelIdxList{i};
        x0 = t(s(1)) - 0.5 / numel(t) * t(end); x1 = t(s(end)) + 0.5 / numel(t) * t(end);
        patch(ax, [x0 x1 x1 x0], yl([1 1 2 2]), couls{j}, 'EdgeColor', 'none', 'FaceAlpha', alphas(j));
    end
end
box(ax, 'on');
end
