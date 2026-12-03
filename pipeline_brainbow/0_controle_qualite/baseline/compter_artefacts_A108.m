function compter_artefacts_A108(n_exemples)
%COMPTER_ARTEFACTS_A108  Compte, dans toutes les sessions d'A108, les cellules
%   à pics d'une seule image et à plateaux en créneau, et les PA (images du
%   Raster) qui tombent dessus. 1er déc. 2026, demandé par l'utilisateur.
%   Lecture seule des pretraitement.mat (DFF0, Raster, WinRest, WinActive,
%   bad_frames) ; les 160 cellules vidées par le pipeline ont un Raster nul et
%   ne comptent pas de PA.
%
%   σ = 1,4826·MAD(différences de ΔF/F au repos)/√2 (bruit d'une image).
%   Pic d'une image : image t hors bad frames, x(t) - max(x(t-1), x(t+1)) > 8σ.
%     Un vrai transient GCaMP décroît en plusieurs images, donc x(t+1) reste
%     haut. Sous bruit gaussien, la probabilité par image est < 1e-8.
%     PA associés : images du Raster en t et t+1.
%   Plateau en créneau : ΔF/F en médiane glissante sur 2 s (m) au-dessus de
%     max(8σ, 0,5) pendant au moins 20 s, sans décroissance de type GCaMP
%     (moyenne des 5 dernières s >= 0,7 x moyenne des s 2 à 7), et chute nette
%     à la fin (m < 0,3 x niveau du plateau dans les 3 s qui suivent).
%     PA associés : images du Raster dans le plateau.
%     On note aussi si la fin du plateau tombe à moins de 3 s d'une course.
%   Sorties : nocues\diagnostic_cascade\artefacts\ (cellules.csv,
%   sessions.csv, exemples_pics.png, exemples_plateaux.png : n_exemples
%   cellules tirées au hasard, graine 1, parmi les cellules détectées).
if nargin < 1 || isempty(n_exemples), n_exemples = 8; end
racine_A108 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
sortie = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\diagnostic_cascade\artefacts';
if ~isfolder(sortie), mkdir(sortie); end
d = dir(racine_A108);
sessions = {d([d.isdir]).name};
sessions = sessions(endsWith(sessions, '_sans_indice'));

T = table(); S = table();
for s = 1:numel(sessions)
    P = charger(racine_A108, sessions{s});
    [Tc, ~] = detecter(P, sessions{s});
    T = [T; Tc]; %#ok<AGROW>
    S = [S; table(sessions(s), height(Tc), sum(Tc.n_pics > 0), sum(Tc.n_plateaux > 0), ...
        sum(Tc.images_PA), sum(Tc.PA_pics), sum(Tc.PA_plateaux), ...
        'VariableNames', {'session', 'cellules', 'cellules_pics', 'cellules_plateaux', ...
        'images_PA', 'images_PA_pics', 'images_PA_plateaux'})]; %#ok<AGROW>
    fprintf('%s : %d cellules, %d à pics, %d à plateaux\n', sessions{s}, height(Tc), ...
        sum(Tc.n_pics > 0), sum(Tc.n_plateaux > 0));
end
Tcsv = T(:, 1:10);
Tcsv.duree_max_plateau_s = cellfun(@(v) max([v 0]), T.durees_plateaux);
writetable(Tcsv, fullfile(sortie, 'cellules.csv'));
writetable(S, fullfile(sortie, 'sessions.csv'));

fprintf('\nTOTAL : %d cellules, %d sessions\n', height(T), numel(sessions));
fprintf('pics d''une image : %d cellules (%.1f %%), %d pics ; PA dessus %d / %d (%.2f %%)\n', ...
    sum(T.n_pics > 0), 100 * mean(T.n_pics > 0), sum(T.n_pics), sum(T.PA_pics), sum(T.images_PA), ...
    100 * sum(T.PA_pics) / sum(T.images_PA));
fprintf('  cellules à >= 5 pics : %d\n', sum(T.n_pics >= 5));
fprintf('plateaux : %d cellules (%.1f %%), %d plateaux, durée médiane %.0f s ; PA dedans %d (%.2f %%)\n', ...
    sum(T.n_plateaux > 0), 100 * mean(T.n_plateaux > 0), sum(T.n_plateaux), ...
    median([T.durees_plateaux{:}], 'omitnan'), sum(T.PA_plateaux), 100 * sum(T.PA_plateaux) / sum(T.images_PA));
fprintf('  fins de plateau à moins de 3 s d''une course : %d / %d\n', sum(T.fins_pres_course), sum(T.n_plateaux));
fprintf('  plateaux surtout en bad frames (non comptés) : %d, dans %d cellules\n', sum(T.n_plateaux_bad_frames), ...
    sum(T.n_plateaux_bad_frames > 0));
fprintf('  cellules dont > 20 %% des images avec PA sont dans des plateaux : %d\n', ...
    sum(T.PA_plateaux > 0.2 * T.images_PA & T.images_PA > 0));
a = cellfun(@(x) x(1:6), T.session, 'UniformOutput', false);
[ga, noms] = findgroups(a);
fprintf('\nanimal | cellules | %% à pics | %% à plateaux | %% PA pics | %% PA plateaux\n');
for g = 1:numel(noms)
    k = ga == g;
    fprintf('%s | %d | %.1f | %.1f | %.2f | %.2f\n', noms{g}, sum(k), 100 * mean(T.n_pics(k) > 0), ...
        100 * mean(T.n_plateaux(k) > 0), 100 * sum(T.PA_pics(k)) / sum(T.images_PA(k)), ...
        100 * sum(T.PA_plateaux(k)) / sum(T.images_PA(k)));
end

rng(1);
exemples(T(T.n_pics > 0, :), n_exemples, 'pics', racine_A108, fullfile(sortie, 'exemples_pics.png'));
exemples(T(T.n_plateaux > 0, :), n_exemples, 'plateaux', racine_A108, fullfile(sortie, 'exemples_plateaux.png'));
end

function P = charger(racine, session)
P = load(fullfile(racine, session, 'pretraitement.mat'), 'DFF0', 'Raster', 'WinRest', 'WinActive', ...
    'bad_frames', 'sampling_rate');
end

function [T, D] = detecter(P, session)
fs = P.sampling_rate;
X = double(P.DFF0);
[nc, nz] = size(X);
repos = false(1, nz); repos(P.WinRest) = true;
course = false(1, nz); course(P.WinActive) = true;
bad = false(1, nz); bad(P.bad_frames) = true;
R = P.Raster > 0;
dd = diff(X, 1, 2); dd(:, ~(repos(1:end - 1) & repos(2:end))) = NaN;
sig = 1.4826 * median(abs(dd), 2, 'omitnan') / sqrt(2);

% pics d'une image : le pic dépasse ses deux voisins de > 8σ ET les voisins
% (t-1, t+1) et les images t+2 à t+6 restent au niveau d'avant (médiane de
% t-6 à t-2) à moins de 4σ près : pas de montée ni de décroissance autour
pic = isole(X, sig, bad);
pa_pic = R & (pic | pic(:, [1 1:end - 1]));        % PA en t ou t+1

% plateaux
m = movmedian(X, round(2 * fs), 2);
debut_c = find(diff([false course]) == 1);
n_plat = zeros(nc, 1); pa_plat = n_plat; fins_course = n_plat; n_plat_bad = n_plat;
durees = cell(nc, 1); D = cell(nc, 1);
bord = round(2.5 * fs);
for i = 1:nc
    seuil = max(8 * sig(i), 0.5);
    haut = m(i, :) > seuil;
    dl = diff([false haut false]); a = find(dl == 1); b = find(dl == -1) - 1;
    garde = false(1, numel(a)); dans_bad = garde;
    for k = 1:numel(a)
        if (b(k) - a(k) + 1) / fs < 20, continue, end
        niveau = median(X(i, a(k):b(k)));
        mi = m(i, :);
        % bords nets : de 20 % à 80 % du niveau en moins de 2,5 s, des deux côtés
        i80 = a(k) - 1 + find(mi(a(k):b(k)) >= 0.8 * niveau, 1);
        j80 = a(k) - 1 + find(mi(a(k):b(k)) >= 0.8 * niveau, 1, 'last');
        if isempty(i80) || (j80 - i80) / fs < 20, continue, end
        i20 = find(mi(1:i80) <= 0.2 * niveau, 1, 'last');
        j20 = j80 - 1 + find(mi(j80:end) <= 0.2 * niveau, 1);
        if isempty(i20) || isempty(j20) || i80 - i20 > bord || j20 - j80 > bord, continue, end
        % plat : pas de décroissance de type GCaMP
        debut = mean(X(i, i80:i80 + round(5 * fs)));
        fin = mean(X(i, j80 - round(5 * fs):j80));
        if fin < 0.7 * debut, continue, end
        garde(k) = true;
        dans_bad(k) = mean(bad(a(k):b(k))) > 0.5;
        a(k) = i80; b(k) = j80;
    end
    n_plat_bad(i) = sum(garde & dans_bad);
    garde = garde & ~dans_bad;
    a = a(garde); b = b(garde);
    n_plat(i) = numel(a);
    durees{i} = (b - a + 1) / fs;
    D{i} = [a(:) b(:)];
    for k = 1:numel(a)
        pa_plat(i) = pa_plat(i) + sum(R(i, a(k):b(k)));
        fins_course(i) = fins_course(i) + any(abs(debut_c - b(k)) <= round(3 * fs));
    end
end
T = table(repmat({session}, nc, 1), (1:nc)', sig, sum(R, 2), sum(pic, 2), sum(pa_pic, 2), ...
    n_plat, pa_plat, fins_course, n_plat_bad, durees, D, ...
    'VariableNames', {'session', 'cellule', 'sigma_dff', 'images_PA', 'n_pics', 'PA_pics', ...
    'n_plateaux', 'PA_plateaux', 'fins_pres_course', 'n_plateaux_bad_frames', 'durees_plateaux', 'bornes_plateaux'});
end

function pic = isole(X, sig, bad)
[nc, nz] = size(X);
pic = false(nc, nz);
t = 7:nz - 6;
avant = median(cat(3, X(:, t - 6), X(:, t - 5), X(:, t - 4), X(:, t - 3), X(:, t - 2)), 3);
voisins = max(X(:, t - 1), X(:, t + 1));
apres = max(cat(3, X(:, t + 2), X(:, t + 3), X(:, t + 4), X(:, t + 5), X(:, t + 6)), [], 3);
ok = (X(:, t) - voisins) > 8 * sig & (voisins - avant) < 4 * sig & (apres - avant) < 4 * sig;
pic(:, t) = ok;
pic(:, logical(movmax(double(bad), [6 6]))) = false;
end

function exemples(G, n, quoi, racine, fichier)
if isempty(G), return, end
G = G(sort(randperm(height(G), min(n, height(G)))), :);
fig = figure('Visible', 'off', 'Position', [20 20 1800 250 * height(G)]);
tl = tiledlayout(fig, height(G), 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, {sprintf('Exemples détectés : %s (tirés au hasard)', quoi), ...
    'gris = ΔF/F ; rouge = images avec PA (Raster A108) ; orange = course ; violet = bad frames ; vert = détection'});
for j = 1:height(G)
    P = charger(racine, G.session{j});
    [Tc, ~] = detecter(P, G.session{j});
    c = G.cellule(j); fs = P.sampling_rate;
    x = double(P.DFF0(c, :)); nz = numel(x); t = (0:nz - 1) / fs;
    course = false(1, nz); course(P.WinActive) = true;
    bad = false(1, nz); bad(P.bad_frames) = true;
    sig = Tc.sigma_dff(c);
    det = false(1, nz);
    if strcmp(quoi, 'pics')
        det = isole(x, sig, bad);
        [~, k] = max(x .* det); w = max(1, k - round(15 * fs)):min(nz, k + round(15 * fs));
    else
        B = Tc.bornes_plateaux{c};
        for k = 1:size(B, 1), det(B(k, 1):B(k, 2)) = true; end
        w = max(1, B(1, 1) - round(40 * fs)):min(nz, B(1, 2) + round(40 * fs));
    end
    pa = P.Raster(c, :) > 0;
    etq = sprintf('%s c%d | %d pics, %d plateaux | %d images PA, dont %d sur pics, %d dans plateaux', ...
        strrep(erase(G.session{j}, '_sans_indice'), '_', ' '), c, Tc.n_pics(c), Tc.n_plateaux(c), ...
        Tc.images_PA(c), Tc.PA_pics(c), Tc.PA_plateaux(c));
    ax = nexttile(tl, [1 2]); tracer(ax, t, x, pa, det, course, bad, 1:nz);
    title(ax, etq, 'FontSize', 8.5, 'FontWeight', 'normal'); ylabel(ax, 'ΔF/F');
    ax = nexttile(tl); tracer(ax, t, x, pa, det, course, bad, w);
    title(ax, sprintf('zoom ; σ = %.3f', sig), 'FontSize', 8.5, 'FontWeight', 'normal');
end
exportgraphics(fig, fichier, 'Resolution', 100); close(fig);
fprintf('%s\n', fichier);
end

function tracer(ax, t, x, pa, det, course, bad, w)
hold(ax, 'on');
yl = [prctile(x(w), 0.2), max(x(w))]; yl = yl + [-0.05 0.15] * diff(yl);
zones = {course, [1 0.85 0.6]; bad, [0.8 0.6 1]};
for z = 1:2
    cc = bwconncomp(zones{z, 1}(w));
    for i = 1:cc.NumObjects
        s = w(cc.PixelIdxList{i});
        patch(ax, t(s([1 end end 1])), yl([1 1 2 2]), zones{z, 2}, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    end
end
plot(ax, t(w), x(w), 'Color', [0.45 0.45 0.45], 'LineWidth', 0.5);
k = w(pa(w)); plot(ax, t(k), repmat(yl(2) - 0.04 * diff(yl), size(k)), 'r.', 'MarkerSize', 6);
k = w(det(w)); plot(ax, t(k), repmat(yl(2) - 0.09 * diff(yl), size(k)), '.', 'Color', [0 0.6 0], 'MarkerSize', 6);
xlim(ax, t(w([1 end]))); ylim(ax, yl); box(ax, 'on');
end
