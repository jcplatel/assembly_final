function diagnostic_baseline(animaux, max_sessions)
%DIAGNOSTIC_BASELINE  Compare la ligne de base actuelle (percentile 10 sur
%   120 s, toutes les images sauf bad frames : baseline_calculation_glissante2)
%   à une ligne de base estimée sur le REPOS seulement, en enlevant les pics
%   par itérations (v3 : σ global par cellule = 1,4826·MAD des différences
%   image à image au repos / √2 ; fenêtre 600 s ; départ au percentile 10 ;
%   m = médiane des images < m + 3σ jusqu'à stabilité ; ancrages lissés sur
%   25 s), interpolée pendant la course.
%   Aucun changement du pipeline.
%   28 nov. 2026 (demandé par l'utilisateur).
%
%   Entrées lues (lecture seule) : pretraitement.mat d'A108
%   (resultats_cascade75_mpd6) ; Fall.mat suite2p (neuropile) via la table
%   des sessions. F utilisé par A108 = Fzero .* (1 + DFF0) (pas de neuropile
%   retiré dans A108).
%
%   Sorties : E:\Data\Aurelie\analysis\Final\assembly\nocues\diagnostic_baseline\
%     cellules.csv  (une ligne par cellule)
%     sessions.csv  (une ligne par session)
%     <session>.png (4 cellules exemples + histogrammes)
%
%   Mesures (σ = bruit de la cellule en unités de F, MAD au repos sans pics) :
%     decal_repos_sigma  médiane au repos de (F0_nouveau - F0_actuel)/σ :
%                        > 0 = F0 actuel trop bas (ΔF/F actuel décalé vers le haut)
%     gain_repos         médiane au repos de F0_nouveau / F0_actuel : facteur
%                        d'échelle de ΔF/F actuel par rapport au nouveau
%     bruit_cascade_*    médiane(|diff ΔF/F|)/√fs·100, comme CASCADE
%     montee_course_sigma (médiane F en course - médiane F au repos proche)/σ,
%                        sur F - F0_nouveau
%     neuropile : même montée sur Fneu, et r entre ΔF/F moyen des cellules et
%                 ΔF/F du neuropile moyen pendant la course
if nargin < 1 || isempty(animaux), animaux = {'443669', '444119', '446178'}; end
if nargin < 2, max_sessions = Inf; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(fileparts(ici))));

racine_A108 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
sortie = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\diagnostic_baseline';
if ~isfolder(sortie), mkdir(sortie); end

% table des sessions (pour Fall.mat et data_recording.F)
cfg = config_brainbow();
q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p'}, q.VariableNames), 'char');
T = readtable(cfg.fichier_sessions, q);

d = dir(fullfile(racine_A108, '*_sans_indice'));
d = d([d.isdir]);
noms = {d.name};
garder = false(size(noms));
for a = 1:numel(animaux), garder = garder | startsWith(noms, [animaux{a} '_']); end
noms = noms(garder);
noms = noms(1:min(end, max_sessions));

tab_cell = {}; tab_sess = {};
for s = 1:numel(noms)
    nom = noms{s};
    f = fullfile(racine_A108, nom, 'pretraitement.mat');
    if ~isfile(f), continue, end
    fprintf('[%d/%d] %s\n', s, numel(noms), nom);
    P = load(f, 'DFF0', 'Fzero', 'WinRest', 'WinActive', 'bad_frames', 'speedsm', 'Raster', 'sampling_rate');
    fs = P.sampling_rate;
    F = double(P.Fzero) .* (1 + double(P.DFF0));
    F0a = double(P.Fzero);
    [nc, nz] = size(F);
    repos = false(1, nz); repos(P.WinRest) = true;
    course = false(1, nz); course(P.WinActive) = true;
    course = course & ~P.bad_frames;

    % --- nouvelle ligne de base
    [F0n, sig] = baseline_repos_iteratif(F, repos, fs);

    % --- ΔF/F
    dffa = double(P.DFF0);
    dffn = (F - F0n) ./ F0n;

    % --- mesures par cellule
    decal = median((F0n(:, repos) - F0a(:, repos)) ./ sig(:, repos), 2, 'omitnan');
    gain = median(F0n(:, repos) ./ F0a(:, repos), 2, 'omitnan');
    bruit_a = median(abs(diff(dffa, 1, 2)), 2, 'omitnan') / sqrt(fs) * 100;
    bruit_n = median(abs(diff(dffn, 1, 2)), 2, 'omitnan') / sqrt(fs) * 100;
    taux = sum(P.Raster(:, repos), 2) / (sum(repos) / fs / 60);   % images avec PA / min de repos

    % repos proche de la course (< 60 s) contre repos loin
    dist_course = bwdist_1d(course) / fs;
    pres = repos & dist_course < 60; loin = repos & dist_course >= 60;
    decal_pres = median((F0n(:, pres) - F0a(:, pres)) ./ sig(:, pres), 2, 'omitnan');
    decal_loin = median((F0n(:, loin) - F0a(:, loin)) ./ sig(:, loin), 2, 'omitnan');

    % montée pendant la course (F - F0n en σ), contre repos proche
    if any(course) && any(pres)
        montee = (median(F(:, course), 2, 'omitnan') - median(F(:, pres), 2, 'omitnan')) ./ median(sig, 2, 'omitnan');
    else
        montee = nan(nc, 1);
    end

    % --- neuropile
    montee_neu = NaN; r_neu = NaN; montee_champ = NaN;
    try
        cle = strcat(T.id_animal, '_', T.id_session, '_', T.id_champ, '_', T.id_condition);
        i = find(strcmp(cle, nom), 1);
        assert(~isempty(i), 'session %s absente de la table', nom);
        R = load(T.fichier_data{i}, 'data_recording');
        Fneu = neuropile_suite2p(avec_sep(T.dossier_suite2p{i}), R.data_recording.F);
        clear R
        Fneu = Fneu(:, 1:nz);
        Fneu(:, P.bad_frames) = NaN;
        Fneu = fillmissing(Fneu, 'linear', 2, 'EndValues', 'nearest');
        fneu_m = mean(Fneu, 1);
        [F0neu, signeu] = baseline_repos_iteratif(fneu_m, repos, fs);
        dneu = smoothdata((fneu_m - F0neu) ./ F0neu, 'movmean', round(fs));
        dcel = smoothdata(median(dffn, 1, 'omitnan'), 'movmean', round(fs));
        if any(course) && any(pres)
            montee_neu = (median(fneu_m(course)) - median(fneu_m(pres))) / median(signeu, 'omitnan');
            montee_champ = (median(dcel(course)) - median(dcel(pres))) / (1.4826 * mad(dcel(pres), 1));
            r_neu = corr(dcel(course)', dneu(course)', 'rows', 'complete');
        end
    catch ME
        fprintf('  neuropile indisponible : %s\n', ME.message);
    end

    % part des cellules avec montée > 2σ
    frac_montee = mean(montee > 2, 'omitnan');
    % lien décalage / activité
    rho = corr(decal, taux, 'type', 'Spearman', 'rows', 'complete');

    tab_cell{end+1} = table(repmat({nom}, nc, 1), (1:nc)', decal, decal_pres, decal_loin, gain, ...
        bruit_a, bruit_n, taux, montee, 'VariableNames', {'session', 'cellule', 'decal_repos_sigma', ...
        'decal_repos_pres_course', 'decal_repos_loin_course', 'gain_repos', 'bruit_cascade_actuel', ...
        'bruit_cascade_nouveau', 'taux_PA_repos_min', 'montee_course_sigma'}); %#ok<AGROW>
    tab_sess{end+1} = table({nom}, nc, sum(repos) / fs / 60, sum(course) / fs / 60, ...
        median(decal, 'omitnan'), prctile(decal, 90), median(decal_pres, 'omitnan'), median(decal_loin, 'omitnan'), ...
        median(gain, 'omitnan'), prctile(gain, 10), prctile(gain, 90), ...
        median(bruit_a, 'omitnan'), median(bruit_n, 'omitnan'), rho, ...
        median(montee, 'omitnan'), frac_montee, montee_champ, montee_neu, r_neu, ...
        'VariableNames', {'session', 'n_cellules', 'repos_min', 'course_min', 'decal_med', 'decal_p90', ...
        'decal_pres_course', 'decal_loin_course', 'gain_med', 'gain_p10', 'gain_p90', ...
        'bruit_actuel', 'bruit_nouveau', 'rho_decal_taux', 'montee_med', 'frac_montee_2sig', ...
        'montee_champ', 'montee_neuropile', 'r_champ_neuropile_course'}); %#ok<AGROW>

    figure_session(fullfile(sortie, [nom '.png']), nom, F, F0a, F0n, repos, course, decal, gain, montee, fs);
end

C = vertcat(tab_cell{:}); S = vertcat(tab_sess{:});
writetable(C, fullfile(sortie, 'cellules.csv'));
writetable(S, fullfile(sortie, 'sessions.csv'));
fprintf('\n%d sessions, %d cellules -> %s\n', height(S), height(C), sortie);
fprintf('Décalage médian (σ) : %.2f [p90 %.2f] ; gain médian %.3f [p10 %.3f, p90 %.3f]\n', ...
    median(C.decal_repos_sigma, 'omitnan'), prctile(C.decal_repos_sigma, 90), median(C.gain_repos, 'omitnan'), ...
    prctile(C.gain_repos, 10), prctile(C.gain_repos, 90));
fprintf('Bruit CASCADE médian : actuel %.2f, nouveau %.2f\n', median(C.bruit_cascade_actuel, 'omitnan'), ...
    median(C.bruit_cascade_nouveau, 'omitnan'));
fprintf('Montée en course (σ) médiane %.2f ; cellules > 2σ : %.0f %%\n', median(C.montee_course_sigma, 'omitnan'), ...
    100 * mean(C.montee_course_sigma > 2, 'omitnan'));
end

function d = bwdist_1d(m)
% distance (en images) à l'image vraie la plus proche
nz = numel(m); d = inf(1, nz);
v = find(m);
if isempty(v), return, end
d = min(abs((1:nz)' - v(:)'), [], 2)';
end

function p = avec_sep(p)
p = [regexprep(p, '[\\/]+$', '') filesep];
end

function figure_session(fichier, nom, F, F0a, F0n, repos, course, decal, gain, montee, fs)
fig = figure('Visible', 'off', 'Position', [50 50 1500 950]);
tl = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact');
title(tl, strrep(nom, '_', ' '));
[~, o] = sort(abs(decal), 'descend', 'MissingPlacement', 'last');
ex = [o(1:min(3, end)); find(~isnan(decal), 1)];   % 3 plus grands décalages + 1 quelconque
ex = unique(ex, 'stable');
t = (0:size(F, 2) - 1) / fs;
for j = 1:min(4, numel(ex))
    ax = nexttile(tl, [1 1]);
    c = ex(j);
    plot(ax, t, F(c, :), 'Color', [0.6 0.6 0.6]); hold(ax, 'on');
    yl = [min(F(c, :)) prctile(F(c, :), 99.5)];
    area(ax, t, course * yl(2) + ~course * yl(1), yl(1), 'FaceColor', [1 0.85 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.4);
    plot(ax, t, F0a(c, :), 'b', 'LineWidth', 1.2);
    plot(ax, t, F0n(c, :), 'r', 'LineWidth', 1.2);
    ylim(ax, yl); xlim(ax, t([1 end]));
    title(ax, sprintf('cell %d : décal %.1f σ, gain %.2f', c, decal(c), gain(c)));
    if j == 1, legend(ax, {'F', 'course', 'F0 actuel', 'F0 repos itératif'}, 'Location', 'best'); end
end
ax = nexttile(tl); histogram(ax, decal, 40); xlabel(ax, 'décalage au repos (σ)'); title(ax, '(F0 nouveau - F0 actuel)/σ');
ax = nexttile(tl); histogram(ax, gain, 40); xlabel(ax, 'F0 nouveau / F0 actuel'); title(ax, 'gain');
ax = nexttile(tl); histogram(ax, montee, 40); xlabel(ax, 'montée en course (σ)'); title(ax, 'course - repos proche');
ax = nexttile(tl); plot(ax, t, double(repos), 'g'); hold(ax, 'on'); plot(ax, t, 1.1 * double(course), 'Color', [1 0.6 0]);
ylim(ax, [-0.1 1.3]); title(ax, 'repos (vert) / course (orange)'); xlim(ax, t([1 end]));
exportgraphics(fig, fichier, 'Resolution', 110);
close(fig);
end
