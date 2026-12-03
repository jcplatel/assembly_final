function comparer_detection_f0(sessions, cellules_vues, etape)
%COMPARER_DETECTION_F0  Détection avec la F0 actuelle (A108) et la F0 v4,
%   par 3 méthodes, sur quelques sessions (1er déc. 2026, demandé par
%   l'utilisateur). Détection seule : ni SCE ni assemblées, pipeline inchangé.
%
%   F0 : 'A108' = DFF0 d'A108 (percentile 10 glissant, 120 s) ;
%        'v4'   = (F - F0v4) / F0v4, F = Fzero·(1 + DFF0), F0v4 =
%                 baseline_repos_iteratif(F, WinRest, fs).
%   Méthodes (mêmes réglages qu'A108, repos = WinRest d'A108) :
%     findpeaks : transient_detection_shot_theta2 sur sgolay(ΔF/F, 3, 7),
%                 MinPeakDistance 2, seuil 3,09 × bruit (ancien pipeline)
%     cascade   : transient_detection_cascade (ancienne inférence : suites
%                 d'images où spike_prob > 0,1, taille >= 1 PA, placées au
%                 maximum)
%     discrets  : transient_detection_cascade_discrets (nouvelle : PA
%                 discrets, 1 par image avec >= 1 PA ; = Raster d'A108)
%     Modèle CASCADE : GC8_EXC_10Hz_smoothing75ms_high_noise.
%   Les ROI vidées par A108 (Raster nul alors que CASCADE y voit des PA :
%   doublons, tailles) sont vidées aussi dans toutes les combinaisons.
%   Caches CASCADE : dans le dossier de sortie (jamais dans les données
%   brutes) ; pour la F0 A108, les caches existants sont COPIÉS depuis
%   E:\Data\Aurelie\data (lecture seule) pour éviter de refaire CASCADE.
%
%   sessions      : cell de noms de dossiers A108 (..._sans_indice)
%   cellules_vues : cell (une par session) de cellules à tracer ; une
%                   cellule témoin (5 à 15 images avec PA / min, au hasard,
%                   graine 1) est ajoutée à chaque session
%   etape         : 'tout' (défaut), 'detecter' ou 'tracer'
%   Sorties : nocues\comparaison_detection_f0\<session>\f0_A108|f0_v4\
%   (detections.mat, caches), <session>.png, resume.csv.
if nargin < 3 || isempty(etape), etape = 'tout'; end
racine_A108 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
racine_data = 'E:\Data\Aurelie\data\nocues';
sortie = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\comparaison_detection_f0';
modele = 'GC8_EXC_10Hz_smoothing75ms_high_noise';
ici = fileparts(mfilename('fullpath'));
addpath(ici, fullfile(ici, '..', '..', '1_fonctionnel'));
F0s = {'A108', 'v4'};
methodes = {'findpeaks', 'cascade', 'discrets'};

if any(strcmp(etape, {'tout', 'detecter'}))
    for s = 1:numel(sessions)
        detecter(sessions{s}, racine_A108, racine_data, sortie, modele, F0s);
    end
end
if any(strcmp(etape, {'tout', 'tracer'}))
    res = table();
    for s = 1:numel(sessions)
        res = [res; resumer(sessions{s}, racine_A108, sortie, F0s, methodes)]; %#ok<AGROW>
        tracer_session(sessions{s}, cellules_vues{s}, racine_A108, sortie, F0s, methodes);
    end
    writetable(res, fullfile(sortie, 'resume.csv'));
    disp(res);
end
end

function detecter(session, racine_A108, racine_data, sortie, modele, F0s)
P = load(fullfile(racine_A108, session, 'pretraitement.mat'), 'DFF0', 'Fzero', 'Raster', 'WinRest', ...
    'sampling_rate', 'opts_utilisees');
fs = P.sampling_rate; ou = P.opts_utilisees;
[nc, nz] = size(P.DFF0);
repos = false(1, nz); repos(P.WinRest) = true;
p = strsplit(erase(session, '_sans_indice'), '_');
dos_brut = fullfile(racine_data, p{1}, [p{2} '_' p{3}]);
videes = [];
for k = 1:numel(F0s)
    dos = fullfile(sortie, session, ['f0_' F0s{k}]);
    if ~isfolder(dos), mkdir(dos); end
    fd = fullfile(dos, 'detections.mat');
    if isfile(fd), fprintf('%s %s : déjà fait\n', session, F0s{k}); continue, end
    if strcmp(F0s{k}, 'A108')
        DFF = P.DFF0;
        for f = {['cascade_' modele '.mat'], ['cascade_discrets_' modele '.mat']}
            if ~isfile(fullfile(dos, f{1})) && isfile(fullfile(dos_brut, f{1}))
                copyfile(fullfile(dos_brut, f{1}), fullfile(dos, f{1}));   % lecture seule de la source
            end
        end
    else
        F = double(P.Fzero) .* (1 + double(P.DFF0));
        F0 = baseline_repos_iteratif(F, repos, fs);
        DFF = single((F - F0) ./ F0);
    end
    o = struct('cascade_modele', modele, 'cascade_processus', 24, ...
        'cascade_cache', fullfile(dos, ['cascade_' modele '.mat']));
    t0 = tic;
    Tr = sgolayfilt(double(DFF)', 3, ou.SG_window)';
    R.findpeaks = transient_detection_shot_theta2(Tr, ou.MinPeakDistance, ou.threshold_peak, P.WinRest, DFF, false);
    R.cascade = transient_detection_cascade(DFF, P.WinRest, dos, fs, o);
    [R.discrets, ~, ~, ~, ~, info] = transient_detection_cascade_discrets(DFF, P.WinRest, dos, fs, o);
    if strcmp(F0s{k}, 'A108')
        % ROI vidées par A108 : Raster nul alors que CASCADE y voit des PA
        videes = find(~any(P.Raster > 0, 2) & any(R.discrets > 0, 2));
        assert(isequal(R.discrets(setdiff(1:nc, videes), :) > 0, P.Raster(setdiff(1:nc, videes), :) > 0), ...
            '%s : discrets (F0 A108) différent du Raster A108', session);
    elseif isempty(videes)
        V = load(fullfile(sortie, session, 'f0_A108', 'detections.mat'), 'videes'); videes = V.videes;
    end
    for m = fieldnames(R)', R.(m{1})(videes, :) = 0; end
    DFF = single(DFF); %#ok<NASGU>
    save(fd, 'R', 'videes', 'DFF', 'info', '-v7.3');
    fprintf('%s %s : %.0f s ; %d ROI vidées\n', session, F0s{k}, toc(t0), numel(videes));
end
end

function T = resumer(session, racine_A108, sortie, F0s, methodes)
P = load(fullfile(racine_A108, session, 'pretraitement.mat'), 'WinRest', 'sampling_rate');
min_repos = numel(P.WinRest) / P.sampling_rate / 60;
D = cell(1, 2);
for k = 1:2, D{k} = load(fullfile(sortie, session, ['f0_' F0s{k}], 'detections.mat'), 'R', 'videes'); end
garde = setdiff(1:size(D{1}.R.discrets, 1), D{1}.videes);
T = table();
for m = methodes
    a = D{1}.R.(m{1})(garde, :) > 0; b = D{2}.R.(m{1})(garde, :) > 0;
    ta = sum(a, 2) / min_repos; tb = sum(b, 2) / min_repos;
    % accord à ± 2 images : part des détections A108 retrouvées avec v4, et inversement
    da = logical(movmax(double(a), [2 2], 2)); db = logical(movmax(double(b), [2 2], 2));
    T = [T; table({erase(session, '_sans_indice')}, m, median(ta), median(tb), sum(a(:)), sum(b(:)), ...
        100 * sum(a(:) & db(:)) / max(1, sum(a(:))), 100 * sum(b(:) & da(:)) / max(1, sum(b(:))), ...
        'VariableNames', {'session', 'methode', 'med_min_A108', 'med_min_v4', 'n_A108', 'n_v4', ...
        'pc_A108_retrouves_v4', 'pc_v4_retrouves_A108'})]; %#ok<AGROW>
end
end

function tracer_session(session, cel, racine_A108, sortie, F0s, methodes)
P = load(fullfile(racine_A108, session, 'pretraitement.mat'), 'WinRest', 'WinActive', 'bad_frames', 'sampling_rate');
fs = P.sampling_rate;
D = cell(1, 2);
for k = 1:2, D{k} = load(fullfile(sortie, session, ['f0_' F0s{k}], 'detections.mat')); end
[nc, nz] = size(D{1}.DFF);
min_repos = numel(P.WinRest) / fs / 60;
taux = sum(D{1}.R.discrets > 0, 2) / min_repos;
rng(1);
cand = setdiff(find(taux >= 5 & taux <= 15), [cel(:); D{1}.videes(:)]);
cel = [cel(:)' cand(randi(numel(cand)))];
course = false(1, nz); course(P.WinActive) = true;
bad = false(1, nz); bad(P.bad_frames) = true;
t = (0:nz - 1) / fs;
couleurs = struct('findpeaks', [0 0.45 0.9], 'cascade', [0.95 0.55 0], 'discrets', [0.85 0 0]);
fig = figure('Visible', 'off', 'Position', [20 20 1800 330 * numel(cel)]);
tl = tiledlayout(fig, numel(cel), 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, {strrep(erase(session, '_sans_indice'), '_', ' '), ...
    ['gris = ΔF/F avec F0 A108 ; noir = ΔF/F avec F0 v4 ; traits au-dessus, de haut en bas : ' ...
    'findpeaks (bleu), CASCADE ancienne (orange), CASCADE PA discrets (rouge) ; pour chaque méthode, ' ...
    'ligne pleine = F0 A108, ligne claire = F0 v4'], 'orange pâle = course ; violet = bad frames ; repos seulement'});
for j = 1:numel(cel)
    c = cel(j);
    x = {double(D{1}.DFF(c, :)), double(D{2}.DFF(c, :))};
    n = zeros(3, 2);
    for mi = 1:3, for k = 1:2, n(mi, k) = sum(D{k}.R.(methodes{mi})(c, :) > 0) / min_repos; end, end
    etq = sprintf(['c%d | images détectées / min de repos, F0 A108 -> v4 : findpeaks %.1f -> %.1f ; ' ...
        'CASCADE ancienne %.1f -> %.1f ; PA discrets %.1f -> %.1f'], c, n');
    ax = nexttile(tl, [1 2]);
    dessiner(ax, t, x, D, c, methodes, couleurs, course, bad, 1:nz);
    title(ax, etq, 'FontSize', 8.5, 'FontWeight', 'normal'); ylabel(ax, 'ΔF/F');
    % zoom : 60 s où les PA discrets diffèrent le plus entre les deux F0
    dif = movsum(double(xor(D{1}.R.discrets(c, :) > 0, D{2}.R.discrets(c, :) > 0)), round(60 * fs));
    if max(dif) == 0, dif = movsum(double(D{1}.R.discrets(c, :) > 0), round(60 * fs)); end
    [~, k] = max(dif);
    w = max(1, k - round(30 * fs)):min(nz, k + round(30 * fs));
    ax = nexttile(tl);
    dessiner(ax, t, x, D, c, methodes, couleurs, course, bad, w);
    title(ax, 'zoom : 60 s où les PA discrets diffèrent le plus entre les deux F0', 'FontSize', 8.5, 'FontWeight', 'normal');
end
f = fullfile(sortie, [erase(session, '_sans_indice') '.png']);
exportgraphics(fig, f, 'Resolution', 100); close(fig);
fprintf('%s\n', f);
end

function dessiner(ax, t, x, D, c, methodes, couleurs, course, bad, w)
hold(ax, 'on');
lo = min(prctile(x{1}(w), 0.2), prctile(x{2}(w), 0.2));
hi = max(max(x{1}(w)), max(x{2}(w)));
h = hi - lo; yl = [lo - 0.05 * h, hi + 0.45 * h];
zones = {course, [1 0.85 0.6]; bad, [0.8 0.6 1]};
for z = 1:2
    cc = bwconncomp(zones{z, 1}(w));
    for i = 1:cc.NumObjects
        s = w(cc.PixelIdxList{i});
        patch(ax, t(s([1 end end 1])), yl([1 1 2 2]), zones{z, 2}, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    end
end
plot(ax, t(w), x{1}(w), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
plot(ax, t(w), x{2}(w), 'Color', [0 0 0], 'LineWidth', 0.4);
yline(ax, 0, 'b:');
ligne = 0;
for mi = 1:3
    for k = 1:2
        ligne = ligne + 1;
        y = hi + h * (0.05 + 0.065 * (ligne - 1));
        kk = w(D{k}.R.(methodes{mi})(c, w) > 0);
        col = couleurs.(methodes{mi});
        if k == 2, col = 1 - 0.45 * (1 - col); end
        plot(ax, [t(kk); t(kk)], [y - 0.022 * h; y + 0.022 * h] .* ones(1, numel(kk)), '-', 'Color', col, 'LineWidth', 1);
    end
end
xlim(ax, t(w([1 end]))); ylim(ax, yl); box(ax, 'on');
end
