function montrer_creux_corrxy(session, cellules, sortie)
%MONTRER_CREUX_CORRXY  Pour des cellules qui décrochent vers le bas : F brute
%   (data_recording.F, lecture seule) avec F0 v4, ΔF/F corrigé v4 avec les PA
%   de la nouvelle analyse, bad frames du pipeline (bandes grises) et corrXY
%   de suite2p, axes temporels liés. 3 déc. 2026, demandé par l'utilisateur.
%   Écrit <session>.png (vue entière + zoom sur le creux le plus profond) et
%   <session>.fig (à ouvrir dans MATLAB pour zoomer).
%   ex. montrer_creux_corrxy('443669_220614_plane1_sans_indice', [1 2 13 78], dossier)
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
if ~isfolder(sortie), mkdir(sortie); end
f_table = fullfile(r, 'resultats_v4_calibre', 'sessions_v4_calibre.xlsx');
q = detectImportOptions(f_table);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p', 'fichier_colorcell'}, q.VariableNames), 'char');
S = readtable(f_table, q);
nom = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
i = find(strcmp(nom, session), 1);
D = load(S.fichier_data{i}, 'data_recording'); Fb = double(D.data_recording.F); clear D
d = S.dossier_suite2p{i}; if ~any(d(end) == '\/'), d = [d filesep]; end
O = lire_suite2p(d, {'ops'}); cxy = double(O.ops.corrXY(:)');
V = load(fullfile(r, 'resultats_v4_calibre', session, 'pretraitement.mat'), 'DFF0', 'Fzero', 'Raster', ...
    'bad_frames', 'WinActive', 'sampling_rate');
[nc, nz] = size(V.DFF0);
assert(size(Fb, 1) == nc && size(Fb, 2) == nz, 'F brute %dx%d, pipeline %dx%d', size(Fb), nc, nz);
fs = V.sampling_rate; t = (0:nz - 1) / fs;
bad = logical(V.bad_frames(:)');
course = false(1, nz); course(V.WinActive) = true;
md = movmedian(cxy, 300);

% zoom : creux le plus profond (F − F0 lissée sur 1 s) toutes cellules confondues
e = inf(1, nz);
for c = cellules
    e = min(e, smoothdata((Fb(c, :) - V.Fzero(c, :)) ./ V.Fzero(c, :), 'movmean', round(fs)));
end
[~, k] = min(e);
w = [max(0, t(k) - 40), min(t(end), t(k) + 40)];

% échelle ΔF/F commune
x = double(V.DFF0(cellules, :));
yd = [prctile(x(:), 0.2), max(x(:))]; yd = yd + [-0.05 0.12] * diff(yd);

for vue = 1:2
    fig = figure('Visible', 'off', 'Position', [30 30 1500 260 * (2 * numel(cellules) + 1)]);
    tl = tiledlayout(fig, 2 * numel(cellules) + 1, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, {sprintf('%s%s', strrep(erase(session, '_sans_indice'), '_', ' '), ...
        ternaire(vue == 2, sprintf(' — zoom %.0f-%.0f s', w), '')), ...
        'gris = bad frames du pipeline ; orange = course ; F brute (data\_recording) noir, F0 v4 rouge ; ΔF/F v4 noir, traits rouges = PA (0,7/0,25)'});
    axs = gobjects(0);
    for c = cellules
        ax = nexttile(tl); axs(end+1) = ax; %#ok<AGROW>
        f = Fb(c, :); yl = [prctile(f, 0.1), max(f)]; yl = yl + [-0.05 0.08] * diff(yl);
        fond(ax, t, course, bad, yl);
        plot(ax, t, f, 'k', 'LineWidth', 0.5); plot(ax, t, V.Fzero(c, :), 'r', 'LineWidth', 1.2);
        ylim(ax, yl); ylabel(ax, 'F brute'); title(ax, sprintf('c%d', c), 'FontWeight', 'normal');
        ax = nexttile(tl); axs(end+1) = ax; %#ok<AGROW>
        fond(ax, t, course, bad, yd);
        plot(ax, t, V.DFF0(c, :), 'k', 'LineWidth', 0.5); plot(ax, t([1 end]), [0 0], ':', 'Color', [0.4 0.4 0.4]);
        kk = find(V.Raster(c, :) > 0);
        plot(ax, [t(kk); t(kk)], repmat(yd(2) - diff(yd) * [0.01; 0.07], 1, numel(kk)), 'r-');
        ylim(ax, yd); ylabel(ax, 'ΔF/F v4');
    end
    ax = nexttile(tl); axs(end+1) = ax;
    yl = [min(cxy), max(cxy)]; yl = yl + [-0.03 0.03] * diff(yl);
    fond(ax, t, course, bad, yl);
    plot(ax, t, cxy, 'k', 'LineWidth', 0.5); plot(ax, t, md, 'c', 'LineWidth', 1);
    ylim(ax, yl); ylabel(ax, 'corrXY suite2p'); xlabel(ax, 'temps (s) ; cyan = médiane glissante 300 images');
    linkaxes(axs, 'x');
    if vue == 1, xlim(axs(1), t([1 end])); else, xlim(axs(1), w); end
    base = fullfile(sortie, erase(session, '_sans_indice'));
    if vue == 1
        exportgraphics(fig, [base '.png'], 'Resolution', 90);
        set(fig, 'Visible', 'on'); savefig(fig, [base '.fig']);
    else
        exportgraphics(fig, [base '_zoom.png'], 'Resolution', 90);
    end
    close(fig);
end
fprintf('%s.png / _zoom.png / .fig\n', base);
end

function fond(ax, t, course, bad, yl)
hold(ax, 'on');
masques = {course, bad}; couls = {[1 0.85 0.6], [0.45 0.45 0.45]}; alphas = [0.6 0.45];
for j = 1:2
    cc = bwconncomp(masques{j}); coul = couls{j}; a = alphas(j);
    for i = 1:cc.NumObjects
        s = cc.PixelIdxList{i};
        x0 = t(s(1)) - 0.5 / numel(t) * t(end); x1 = t(s(end)) + 0.5 / numel(t) * t(end);
        patch(ax, [x0 x1 x1 x0], yl([1 1 2 2]), coul, 'EdgeColor', 'none', 'FaceAlpha', a);
    end
end
box(ax, 'on');
end

function s = ternaire(c, a, b)
if c, s = a; else, s = b; end
end
