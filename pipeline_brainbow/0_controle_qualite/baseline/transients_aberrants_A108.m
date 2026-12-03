function transients_aberrants_A108(animaux, n_fig, liste, nom_fichier)
% liste (1er déc.) : {session, cellule ; ...} -> trace seulement ces
% cellules (mesures relues dans diagnostic_cascade\cellules.csv) dans
% diagnostic_cascade\<nom_fichier>.png, sans refaire le calcul.
%TRANSIENTS_ABERRANTS_A108  Cherche des PA CASCADE douteux dans A108 (1er déc.
%   2026, demandé par l'utilisateur), sur les cellules très actives et très
%   bruitées. Outil de diagnostic : lecture seule (pretraitement.mat d'A108 et
%   caches CASCADE dans E:\Data\Aurelie\data, chargés sans rien écrire).
%
%   Par cellule (repos seulement, comme le Raster d'A108) :
%     événement = suite d'images consécutives avec >= 1 PA (n_pa de CASCADE)
%     amplitude = (max de ΔF/F lissé sur 3 images, de l'événement à +5 images)
%                 - médiane des 10 images avant, en σ (σ = MAD des différences
%                 de ΔF/F au repos / √2 · 1,4826)
%     faible    = amplitude < 2 σ (pas de montée nette sous le PA)
%     sous_F0   = tout l'événement sous la ligne de base (max ΔF/F lissé < 0)
%   Figures : n_fig cellules (défaut 8) les plus actives (images avec PA par
%   minute de repos) et n_fig les plus bruitées (bruit CASCADE ; au moins 1
%   image avec PA par minute). Zoom de 60 s sur la zone la plus riche en
%   événements faibles (sinon la plus riche en PA).
%   Sorties : nocues\diagnostic_cascade\ (cellules.csv, 1_actives.png,
%   2_bruitees.png).
if nargin < 1 || isempty(animaux), animaux = {'443669', '444119', '446178'}; end
if nargin < 2 || isempty(n_fig), n_fig = 8; end
racine_A108 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
racine_data = 'E:\Data\Aurelie\data\nocues';
modele = 'GC8_EXC_10Hz_smoothing75ms_high_noise';
sortie = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\diagnostic_cascade';
if ~isfolder(sortie), mkdir(sortie); end

if nargin >= 3 && ~isempty(liste)
    if nargin < 4 || isempty(nom_fichier), nom_fichier = 'cellules_choisies'; end
    T = readtable(fullfile(sortie, 'cellules.csv'), 'TextType', 'char');
    lignes = zeros(size(liste, 1), 1);
    for j = 1:size(liste, 1)
        lignes(j) = find(strcmp(T.session, liste{j, 1}) & T.cellule == liste{j, 2});
    end
    figure_groupe(T(lignes, :), 'Cellules choisies', fullfile(sortie, [nom_fichier '.png']), ...
        racine_A108, racine_data, modele);
    return
end

d = dir(racine_A108);
sessions = {d([d.isdir]).name};
sessions = sessions(endsWith(sessions, '_sans_indice') & startsWith(sessions, animaux));

T = table();
for s = 1:numel(sessions)
    [P, n_pa, sp] = charger(racine_A108, racine_data, modele, sessions{s});
    if isempty(P), continue, end
    T = [T; mesurer(P, n_pa, sessions{s})]; %#ok<AGROW>
    fprintf('%s : %d cellules\n', sessions{s}, size(P.DFF0, 1));
    clear sp
end
writetable(T, fullfile(sortie, 'cellules.csv'));
fprintf('cellules vidées par le pipeline (doublons) : %d / %d, exclues\n', sum(T.videe_par_pipeline), height(T));
T = T(~T.videe_par_pipeline, :);

% groupes
[~, o] = sort(T.images_PA_min, 'descend'); actives = o(1:n_fig);
cand = find(T.images_PA_min >= 1);
[~, o] = sort(T.bruit_cascade(cand), 'descend'); bruitees = cand(o(1:n_fig));
q = @(v) sprintf('%.2f [%.2f-%.2f]', median(v, 'omitnan'), prctile(v, 10), prctile(v, 90));
fprintf('\n%d cellules, %d sessions\n', height(T), numel(unique(T.session)));
fprintf('toutes   : images PA/min %s | bruit %s | %% faibles %s | %% sous F0 %s\n', q(T.images_PA_min), ...
    q(T.bruit_cascade), q(T.pc_faibles), q(T.pc_sous_F0));
for g = {actives, bruitees}
    G = T(g{1}, :);
    fprintf('groupe   : images PA/min %s | bruit %s | %% faibles %s | %% sous F0 %s\n', q(G.images_PA_min), ...
        q(G.bruit_cascade), q(G.pc_faibles), q(G.pc_sous_F0));
end
fprintf('Spearman %% faibles / bruit : %.2f ; %% faibles / activité : %.2f\n', ...
    corr(T.pc_faibles, T.bruit_cascade, 'type', 'Spearman', 'rows', 'complete'), ...
    corr(T.pc_faibles, T.images_PA_min, 'type', 'Spearman', 'rows', 'complete'));

figure_groupe(T(actives, :), 'Cellules les plus actives (images avec PA par minute de repos)', ...
    fullfile(sortie, '1_actives.png'), racine_A108, racine_data, modele);
figure_groupe(T(bruitees, :), 'Cellules les plus bruitées (bruit CASCADE ; >= 1 image avec PA / min)', ...
    fullfile(sortie, '2_bruitees.png'), racine_A108, racine_data, modele);
end

function [P, n_pa, sp] = charger(racine_A108, racine_data, modele, session)
P = load(fullfile(racine_A108, session, 'pretraitement.mat'), 'DFF0', 'Raster', 'WinRest', 'WinActive', ...
    'bad_frames', 'sampling_rate');
p = strsplit(erase(session, '_sans_indice'), '_');          % animal, date, planeK
dos = fullfile(racine_data, p{1}, [p{2} '_' p{3}]);
fd = fullfile(dos, ['cascade_discrets_' modele '.mat']);
fp = fullfile(dos, ['cascade_' modele '.mat']);
n_pa = []; sp = [];
if ~isfile(fd) || ~isfile(fp)
    warning('%s : caches CASCADE absents', session); P = []; return
end
C = load(fd, 'n_pa'); n_pa = double(C.n_pa);
S = load(fp); f = fieldnames(S);
sp = double(S.(f{find(cellfun(@(k) isequal(size(S.(k)), size(P.DFF0)), f), 1)}));
assert(isequal(size(n_pa), size(P.DFF0)), '%s : n_pa ne correspond pas à DFF0', session);
% contrôle : le Raster d'A108 = (n_pa > 0) au repos, sauf pour les cellules
% vidées ensuite par le pipeline (doublons) : Raster entièrement nul
repos = false(1, size(P.DFF0, 2)); repos(P.WinRest) = true;
R = P.Raster > 0; N = (n_pa > 0) & repos;
diff_l = any(R ~= N, 2);
assert(~any(R(:) & ~N(:)) && ~any(any(R(diff_l, :))), '%s : Raster différent de n_pa', session);
P.videes = diff_l;
n_pa(diff_l, :) = 0;
end

function T = mesurer(P, n_pa, session)
fs = P.sampling_rate;
X = double(P.DFF0);
[nc, nz] = size(X);
repos = false(1, nz); repos(P.WinRest) = true;
dd = diff(X, 1, 2); dd(:, ~(repos(1:end - 1) & repos(2:end))) = NaN;
sig = 1.4826 * median(abs(dd), 2, 'omitnan') / sqrt(2);
bruit = median(abs(diff(X, 1, 2)), 2, 'omitnan') / sqrt(fs) * 100;
Xs = movmean(X, 3, 2);
min_repos = sum(repos) / fs / 60;
n_ev = zeros(nc, 1); n_faible = n_ev; n_sous = n_ev; pa_ev = n_ev;
for i = 1:nc
    e = (n_pa(i, :) > 0) & repos;
    dl = diff([false e false]);
    a = find(dl == 1); b = find(dl == -1) - 1;
    for k = 1:numel(a)
        pre = median(X(i, max(1, a(k) - 10):max(1, a(k) - 1)));
        pic = max(Xs(i, a(k):min(nz, b(k) + 5)));
        amp = (pic - pre) / sig(i);
        n_faible(i) = n_faible(i) + (amp < 2);
        n_sous(i) = n_sous(i) + (pic < 0);
    end
    n_ev(i) = numel(a);
    pa_ev(i) = sum(n_pa(i, e)) / max(1, numel(a));
end
T = table(repmat({session}, nc, 1), (1:nc)', sum(P.Raster > 0, 2) / min_repos, sum(n_pa(:, repos), 2) / min_repos, ...
    bruit, sig, n_ev, pa_ev, 100 * n_faible ./ max(1, n_ev), 100 * n_sous ./ max(1, n_ev), ...
    P.videes, 'VariableNames', {'session', 'cellule', 'images_PA_min', 'PA_min', 'bruit_cascade', 'sigma_dff', ...
    'n_evenements', 'PA_par_evenement', 'pc_faibles', 'pc_sous_F0', 'videe_par_pipeline'});
T.pc_faibles(n_ev == 0) = NaN; T.pc_sous_F0(n_ev == 0) = NaN;
end

function figure_groupe(G, titre, fichier, racine_A108, racine_data, modele)
fig = figure('Visible', 'off', 'Position', [20 20 1800 2000]);
tl = tiledlayout(fig, height(G), 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, {titre, ['gris = ΔF/F (DFF0, non lissé, entrée de CASCADE) ; points = images avec PA au repos ' ...
    '(rouge : montée >= 2σ ; noir : < 2σ = douteux) ; orange = course ; violet = bad frames'], ...
    'zoom : vert = probabilité de PA de CASCADE (axe de droite)'});
for j = 1:height(G)
    [P, n_pa, sp] = charger(racine_A108, racine_data, modele, G.session{j});
    c = G.cellule(j); fs = P.sampling_rate;
    x = double(P.DFF0(c, :)); nz = numel(x); t = (0:nz - 1) / fs;
    repos = false(1, nz); repos(P.WinRest) = true;
    course = false(1, nz); course(P.WinActive) = true;
    bad = false(1, nz); bad(P.bad_frames) = true;
    sig = G.sigma_dff(j);
    xs = movmean(x, 3);
    e = (n_pa(c, :) > 0) & repos;
    dl = diff([false e false]); a = find(dl == 1); b = find(dl == -1) - 1;
    faible = false(1, nz);
    for k = 1:numel(a)
        pre = median(x(max(1, a(k) - 10):max(1, a(k) - 1)));
        if (max(xs(a(k):min(nz, b(k) + 5))) - pre) / sig < 2, faible(a(k):b(k)) = true; end
    end
    etq = sprintf('%s c%d | %.0f images PA/min (%.0f PA/min) | bruit %.2f | %.0f %% événements < 2σ, %.0f %% sous F0', ...
        strrep(erase(G.session{j}, '_sans_indice'), '_', ' '), c, G.images_PA_min(j), G.PA_min(j), ...
        G.bruit_cascade(j), G.pc_faibles(j), G.pc_sous_F0(j));
    ax = nexttile(tl, [1 2]);
    tracer(ax, t, x, e, faible, course, bad, 1:nz, []);
    title(ax, etq, 'FontSize', 8.5, 'FontWeight', 'normal'); ylabel(ax, 'ΔF/F');
    % zoom : 60 s les plus riches en événements faibles, sinon en PA
    dens = movsum(double(faible), round(60 * fs));
    if max(dens) == 0, dens = movsum(double(e), round(60 * fs)); end
    [~, k] = max(dens);
    w = max(1, k - round(30 * fs)):min(nz, k + round(30 * fs));
    ax = nexttile(tl);
    tracer(ax, t, x, e, faible, course, bad, w, sp(c, :));
    title(ax, sprintf('zoom ; σ = %.3f', sig), 'FontSize', 8.5, 'FontWeight', 'normal');
end
exportgraphics(fig, fichier, 'Resolution', 100); close(fig);
fprintf('%s\n', fichier);
end

function tracer(ax, t, x, e, faible, course, bad, w, sp)
hold(ax, 'on');
yl = [prctile(x(w), 0.2), max(x(w))]; yl = yl + [-0.05 0.12] * diff(yl);
zones = {course, [1 0.85 0.6]; bad, [0.8 0.6 1]};
for z = 1:2
    cc = bwconncomp(zones{z, 1}(w));
    for i = 1:cc.NumObjects
        s = w(cc.PixelIdxList{i});
        patch(ax, t(s([1 end end 1])), yl([1 1 2 2]), zones{z, 2}, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    end
end
plot(ax, t(w), x(w), 'Color', [0.45 0.45 0.45], 'LineWidth', 0.5);
yline(ax, 0, 'b:');
k = w(e(w) & ~faible(w)); plot(ax, t(k), repmat(yl(2) - 0.04 * diff(yl), size(k)), 'r.', 'MarkerSize', 7);
k = w(faible(w)); plot(ax, t(k), repmat(yl(2) - 0.08 * diff(yl), size(k)), 'k.', 'MarkerSize', 7);
xlim(ax, t(w([1 end]))); ylim(ax, yl); box(ax, 'on');
if ~isempty(sp)
    yyaxis(ax, 'right'); plot(ax, t(w), sp(w), 'Color', [0 0.6 0], 'LineWidth', 0.8);
    ylabel(ax, 'PA / image'); ax.YAxis(2).Color = [0 0.6 0];
    yyaxis(ax, 'left'); ax.YAxis(1).Color = [0 0 0];
end
end
