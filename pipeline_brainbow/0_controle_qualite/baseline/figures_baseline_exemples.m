function figures_baseline_exemples(graine, opts_f0)
% opts_f0 (29 nov.) : réglages passés à baseline_repos_iteratif (défaut :
% fenêtre 60 s, v4). Sorties dans exemples_<fenêtre>s\. Les cellules de
% exemples\cellules_choisies.csv (premier tirage) sont reprises si ce
% fichier existe, pour comparer les versions sur les mêmes cellules.
% Trait vert en bas : images de repos utilisées comme ligne de base.
%FIGURES_BASELINE_EXEMPLES  Montre la ligne de base « repos itératif » v3
%   (baseline_repos_iteratif) contre la ligne de base actuelle (percentile
%   10 glissant, Fzero d'A108) sur des cellules exemples. 29 nov. 2026
%   (demandé par l'utilisateur).
%
%   4 figures (4 cellules chacune) dans nocues\diagnostic_baseline\exemples\ :
%     1_memes_cellules.png   444119 220919 p0, cellules 18, 321, 15, 1
%     2_bruit_faible.png     bruit CASCADE <= p20
%     3_bruit_moyen.png      bruit CASCADE entre p40 et p60
%     4_bruit_fort.png       bruit CASCADE >= p80
%   Bruit = bruit_cascade_nouveau de cellules.csv (diagnostic_baseline.m doit
%   avoir tourné). Cellules tirées au hasard (graine), au moins 2 images avec
%   PA par minute de repos (pour voir des événements), une seule cellule par
%   session, animaux différents en priorité, hors 444119 220919 p0.
%   Colonne de gauche : session entière ; de droite : zoom de 120 s autour du
%   plus grand événement au repos.
if nargin < 1 || isempty(graine), graine = 1; end
if nargin < 2, opts_f0 = struct(); end
if ~isfield(opts_f0, 'fenetre_s'), opts_f0.fenetre_s = 60; end
ici = fileparts(mfilename('fullpath'));
addpath(ici);
racine_A108 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
dossier = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\diagnostic_baseline';
sortie = fullfile(dossier, sprintf('exemples_%gs', opts_f0.fenetre_s));
if ~isfolder(sortie), mkdir(sortie); end
f_choix = fullfile(dossier, 'exemples', 'cellules_choisies.csv');

C = readtable(fullfile(dossier, 'cellules.csv'), 'TextType', 'char');
b = C.bruit_cascade_nouveau;
q = prctile(b, [20 40 60 80]);
session_ref = '444119_220919_plane0_sans_indice';

groupes = struct('nom', {}, 'titre', {}, 'sessions', {}, 'cellules', {});
groupes(1).nom = '1_memes_cellules'; groupes(1).titre = 'Mêmes cellules (444119 220919 p0)';
groupes(1).sessions = repmat({session_ref}, 1, 4); groupes(1).cellules = [18 321 15 1];
bornes = {[-Inf q(1)], [q(2) q(3)], [q(4) Inf]};
noms = {'2_bruit_faible', '3_bruit_moyen', '4_bruit_fort'};
titres = {sprintf('Bruit faible (CASCADE <= %.2f, p20)', q(1)), ...
    sprintf('Bruit moyen (CASCADE %.2f-%.2f, p40-p60)', q(2), q(3)), ...
    sprintf('Bruit fort (CASCADE >= %.2f, p80)', q(4))};
rng(graine);
for g = 1:3
    ok = find(b >= bornes{g}(1) & b <= bornes{g}(2) & C.taux_PA_repos_min >= 2 & ~strcmp(C.session, session_ref));
    ok = ok(randperm(numel(ok)));
    pris = []; sess = {}; anim = {};
    for passe = 1:2                       % 1 : animal nouveau exigé ; 2 : session nouvelle suffit
        for i = ok'
            if numel(pris) == 4, break, end
            s = C.session{i}; a = s(1:6);
            if ismember(s, sess) || (passe == 1 && ismember(a, anim)), continue, end
            pris(end+1) = i; sess{end+1} = s; anim{end+1} = a; %#ok<AGROW>
        end
    end
    groupes(g + 1).nom = noms{g}; groupes(g + 1).titre = titres{g};
    groupes(g + 1).sessions = C.session(pris)'; groupes(g + 1).cellules = C.cellule(pris)';
end

if isfile(f_choix)       % mêmes cellules que le premier tirage
    Ch = readtable(f_choix, 'TextType', 'char');
    for g = 2:numel(groupes)
        r = strcmp(Ch.figure, groupes(g).nom);
        groupes(g).sessions = Ch.session(r)'; groupes(g).cellules = Ch.cellule(r)';
    end
end
choix = table();
for g = 1:numel(groupes)
    G = groupes(g);
    fig = figure('Visible', 'off', 'Position', [30 30 1700 1150]);
    tl = tiledlayout(fig, numel(G.cellules), 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, {G.titre, ['gris = F ; bleu = F0 actuelle (percentile 10, 120 s, toutes images) ; ' ...
        sprintf('rouge = F0 repos itératif (%g s, pics et creux exclus, ouverture 120 s, interpolée en course)', opts_f0.fenetre_s)], ...
        'orange = course ; points rouges = images avec PA ; trait vert = images utilisées pour F0'});
    for j = 1:numel(G.cellules)
        s = G.sessions{j}; c = G.cellules(j);
        P = load(fullfile(racine_A108, s, 'pretraitement.mat'), 'DFF0', 'Fzero', 'WinRest', 'WinActive', 'bad_frames', 'Raster', 'sampling_rate');
        fs = P.sampling_rate;
        F = double(P.Fzero(c, :)) .* (1 + double(P.DFF0(c, :)));
        F0a = double(P.Fzero(c, :));
        nz = numel(F);
        repos = false(1, nz); repos(P.WinRest) = true;
        course = false(1, nz); course(P.WinActive) = true;
        [F0n, sig, garde] = baseline_repos_iteratif(F, repos, fs, opts_f0);
        pa = P.Raster(c, :) > 0;
        t = (0:nz - 1) / fs;
        ligne = C(strcmp(C.session, s) & C.cellule == c, :);
        etiquette = sprintf('%s c%d | bruit %.2f (actuel %.2f) | %.0f PA/min | décal %.2f σ, gain %.3f', ...
            strrep(erase(s, '_sans_indice'), '_', ' '), c, ligne.bruit_cascade_nouveau, ligne.bruit_cascade_actuel, ...
            ligne.taux_PA_repos_min, ligne.decal_repos_sigma, ligne.gain_repos);

        % session entière
        ax = nexttile(tl, [1 2]);
        tracer(ax, t, F, F0a, F0n, course, pa, garde, 1:nz);
        title(ax, etiquette, 'FontSize', 9, 'FontWeight', 'normal');
        if j == numel(G.cellules), xlabel(ax, 'temps (s)'); end
        ylabel(ax, 'F');

        % zoom : 120 s autour du plus grand événement au repos
        e = smoothdata(F - F0n, 'movmean', round(fs));
        e(~repos) = -Inf;
        [~, k] = max(e);
        w = max(1, k - round(60 * fs)):min(nz, k + round(60 * fs));
        ax = nexttile(tl);
        tracer(ax, t, F, F0a, F0n, course, pa, garde, w);
        title(ax, sprintf('zoom ; σ = %.0f', median(sig, 'omitnan')), 'FontSize', 9, 'FontWeight', 'normal');
        if j == numel(G.cellules), xlabel(ax, 'temps (s)'); end

        choix = [choix; table({G.nom}, {s}, c, ligne.bruit_cascade_nouveau, ligne.taux_PA_repos_min, ...
            ligne.decal_repos_sigma, ligne.gain_repos, 'VariableNames', {'figure', 'session', 'cellule', ...
            'bruit_cascade', 'taux_PA_repos_min', 'decal_sigma', 'gain'})]; %#ok<AGROW>
    end
    f = fullfile(sortie, [G.nom '.png']);
    exportgraphics(fig, f, 'Resolution', 110);
    close(fig);
    fprintf('%s\n', f);
end
writetable(choix, fullfile(sortie, 'cellules_choisies.csv'));
end

function tracer(ax, t, F, F0a, F0n, course, pa, garde, w)
hold(ax, 'on');
yl = [prctile(F(w), 0.5), max(F(w))];
yl = yl + [-0.05 0.08] * diff(yl);
cc = bwconncomp(course(w));
for i = 1:cc.NumObjects
    s = w(cc.PixelIdxList{i});
    patch(ax, t(s([1 end end 1])), yl([1 1 2 2]), [1 0.85 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
end
plot(ax, t(w), F(w), 'Color', [0.45 0.45 0.45], 'LineWidth', 0.5);
plot(ax, t(w), F0a(w), 'b', 'LineWidth', 1.3);
plot(ax, t(w), F0n(w), 'r', 'LineWidth', 1.3);
k = w(pa(w));
plot(ax, t(k), repmat(yl(2) - 0.03 * diff(yl), size(k)), 'r.', 'MarkerSize', 6);
gv = double(garde(w)); gv(gv == 0) = NaN;   % images utilisées pour F0
plot(ax, t(w), (yl(1) + 0.02 * diff(yl)) * gv, 'Color', [0 0.6 0], 'LineWidth', 3);
xlim(ax, t(w([1 end]))); ylim(ax, yl);
box(ax, 'on');
end
