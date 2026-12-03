function T = controle_qualite_sessions(quoi, figures)
%% =========================================================================
%  CONTROLE_QUALITE_SESSIONS (25 nov. 2026, demandé par l'utilisateur)
%  Pour TOUTES les sessions de sessions_brainbow.xlsx (inclure 0 et 1, sans
%  et avec indices) : masques suite2p, activité, SCE, images Brainbow,
%  couleurs (et leur cohérence entre sessions, plans, animaux), course ; et
%  ce que chaque session permet : assemblées, séquences, place cells.
%  DONNÉES BRUTES : LECTURE SEULE. Écrit seulement dans cq_options().sortie.
%
%    controle_qualite_sessions                 tout, avec les figures
%    controle_qualite_sessions(1:3, false)     lignes 1 à 3 de la table, sans figures
%
%  Écrit : qualite_sessions.xlsx (feuilles sessions, drapeaux, animaux,
%  paires, seuils), cache\<session>.mat, figures\<session>.png, resume.png
%  Les drapeaux sont des propositions : RIEN n'est exclu automatiquement.
%  =========================================================================
if nargin < 2, figures = true; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici)));
addpath(fullfile(fileparts(fileparts(ici)), 'color_maxwellV2'));   % charger_masques
o = cq_options();
for x = {o.sortie, fullfile(o.sortie, 'cache'), fullfile(o.sortie, 'figures')}
    if ~isfolder(x{1}), mkdir(x{1}); end
end

%% Table : toutes les lignes (lire_table_sessions ne garde que inclure = 1)
q = detectImportOptions(o.fichier_sessions);
q = setvartype(q, {'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', 'dossier_suite2p', ...
    'fichier_colorcell'}, 'char');
S = readtable(o.fichier_sessions, q);
S.nom = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
S.graine = cellfun(@(s) 1 + mod(sum(double(s) .* (1:numel(s))), 1e6), S.nom);
if nargin < 1 || isempty(quoi), quoi = 1:height(S); end
S = S(quoi, :); n = height(S);

%% Mesures par session (cache)
M = cell(n, 1); C = cell(n, 1);
S2 = table2struct(S);
a_faire = false(n, 1);
for s = 1:n
    f = fullfile(o.sortie, 'cache', [S.nom{s} '.mat']);
    a_faire(s) = true;
    if isfile(f)
        Q = load(f, 'version'); a_faire(s) = ~strcmp(Q.version, o.version);
    end
end
fprintf('%d sessions, %d à calculer\n', n, sum(a_faire));
% TOUJOURS un pool limité : sinon le premier parfor ouvre le pool par défaut
% (30 processus ; le 25 nov., cela a fait planter un screening en cours)
pool = gcp('nocreate');
if isempty(pool), parpool('Processes', o.n_workers);
elseif pool.NumWorkers > o.n_workers
    fprintf('Pool déjà ouvert : %d processus (limite conseillée %d)\n', pool.NumWorkers, o.n_workers);
end
liste = find(a_faire)';
parfor k = 1:numel(liste)
    s = liste(k); t0 = tic;
    try
        [m, c] = cq_session(S2(s), o); %#ok<PFBNS>
        ecrire(fullfile(o.sortie, 'cache', [S2(s).nom '.mat']), m, c, o.version);
        fprintf('%s : %.0f s\n', S2(s).nom, toc(t0));
    catch err
        fprintf('ERREUR %s : %s (%s, ligne %d)\n', S2(s).nom, err.message, err.stack(1).name, err.stack(1).line);
    end
end
for s = 1:n
    f = fullfile(o.sortie, 'cache', [S.nom{s} '.mat']);
    if isfile(f), Q = load(f); M{s} = Q.m; C{s} = Q.c; end
end
ok = ~cellfun(@isempty, M);
if ~all(ok), fprintf('Sessions en erreur : %s\n', strjoin(S.nom(~ok), ', ')); end
S = S(ok, :); M = M(ok); C = C(ok); n = height(S);
for s = 1:n, M{s}.erreur = {M{s}.erreur}; M{s}.canal_decale = {M{s}.canal_decale}; M{s}.source_couleur = {M{s}.source_couleur}; end
T = [S(:, {'nom', 'inclure', 'id_animal', 'id_session', 'id_champ', 'id_condition'}), struct2table(vertcat(M{:}), 'AsArray', true)];
[T, P] = cq_coherence_couleurs(T, C, o);

%% Drapeaux
fam = {'masques', 'activite', 'SCE', 'images', 'couleurs', 'course'};
niv = zeros(n, numel(fam)); txt = repmat({{}}, n, 1);
for k = 1:size(o.seuils, 1)
    [nom, f, sens, so, sr_] = o.seuils{k, :};
    v = T.(nom); sg = 1; if sens == '<', sg = -1; end
    x = double(sg * v > sg * so) + double(sg * v > sg * sr_);
    j = find(strcmp(fam, f)); niv(:, j) = max(niv(:, j), x);
    for s = find(x > 0)'
        e = ''; if x(s) == 2, e = '!'; end
        txt{s}{end+1} = sprintf('%s%s=%.3g', e, nom, v(s));
    end
end
incoherent = T.couleur_taille_ok == 0 | T.n_iscell ~= T.n_cellules;
niv(incoherent, 1) = 2;
for s = find(incoherent)', txt{s}{end+1} = '!tailles différentes (F / iscell / couleurs)'; end
mots = {'ok', 'orange', 'ROUGE'};
for j = 1:numel(fam), T.(['cq_' fam{j}]) = mots(niv(:, j) + 1)'; end
T.drapeaux = cellfun(@(c) strjoin(c, ' ; '), txt, 'UniformOutput', false);

%% Course et niveaux d'analyse permis
% classe de course (décision laissée à l'utilisateur) :
%   ne court pas : moins de 5 courses ET moins de 4 m
%   court peu    : (moins de 10 % du temps OU moins de 10 courses) ET moins de 15 m
%   (446198 13 juin : 6 courses seulement, mais 96 m : court)
T.course = repmat({'court'}, n, 1);
peu = (T.pct_course < 10 | T.n_courses < 10) & T.distance_m < 15;
pas = T.n_courses < 5 & T.distance_m < 4;
T.course(peu) = {'court peu'}; T.course(pas) = {'ne court pas'};
niv(:, 6) = max(double(peu), 2 * double(pas));
T.cq_course = mots(niv(:, 6) + 1)';
base = niv(:, 1) < 2 & niv(:, 2) < 2;
T.ok_assemblees = base & niv(:, 3) < 2;
T.ok_sequences  = base & T.n_courses >= 5;                                % config.seq.min_courses
T.ok_place_cells = base & T.n_tours >= 5 & T.course_min >= 1 & strcmp(T.id_condition, 'avec_indice');
T.ok_couleurs   = niv(:, 4) < 2 & niv(:, 5) < 2;
T.verdict = repmat({'OK'}, n, 1);
mauvais = @(v) arrayfun(@(s) strjoin(fam(niv(s, :) == v), '+'), (1:n)', 'UniformOutput', false);
r = mauvais(2); g = mauvais(1);
for s = 1:n
    if ~isempty(r{s}), T.verdict{s} = ['ROUGE ' r{s}];
    elseif ~isempty(g{s}), T.verdict{s} = ['ORANGE ' g{s}]; end
end

%% Par animal et condition
num = {'pct_course', 'n_courses', 'distance_m', 'repos_min', 'n_cellules', 'diam_um', 'contraste_masque', 'pct_cell_grands', 'grands_cell_min', ...
    'bruit_nu', 'n_SCE', 'SCE_min', 'casc_SCE_min', 'snr_R', 'snr_V', 'snr_B', 'pct_colorees', 'pct_R', 'pct_V', 'pct_B', ...
    'pct_RV', 'pct_RB', 'pct_VB', 'exces_plan', 'exces_animal', 'exces_global', 'accord_couleur_pct', 'accord_hasard_pct'};
[gr, TA] = findgroups(T(:, {'id_animal', 'id_condition'}));
TA.n_sessions = splitapply(@numel, T.inclure, gr); TA.n_incluses = splitapply(@sum, T.inclure, gr);
for j = 1:numel(fam), TA.(['rouge_' fam{j}]) = splitapply(@(v) sum(v == 2), niv(:, j), gr); end
for k = 1:numel(num), TA.(num{k}) = splitapply(@(v) median(v, 'omitnan'), T.(num{k}), gr); end

%% Fichiers
fx = fullfile(o.sortie, 'qualite_sessions.xlsx');
if isfile(fx), delete(fx); end
av = {'nom', 'inclure', 'verdict', 'cq_masques', 'cq_activite', 'cq_SCE', 'cq_images', 'cq_couleurs', 'cq_course', ...
    'course', 'ok_assemblees', 'ok_sequences', 'ok_place_cells', 'ok_couleurs', 'drapeaux'};
writetable(T(:, av), fx, 'Sheet', 'drapeaux');
writetable(T, fx, 'Sheet', 'sessions');
writetable(TA, fx, 'Sheet', 'animaux');
if ~isempty(P), writetable(P, fx, 'Sheet', 'paires'); end
writetable(cell2table(o.seuils, 'VariableNames', {'mesure', 'famille', 'sens', 'orange', 'rouge'}), fx, 'Sheet', 'seuils');
save(fullfile(o.sortie, 'qualite_sessions.mat'), 'T', 'TA', 'P', 'niv', 'fam', 'o');

%% Figure résumé : sessions x familles
try
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [20 20 900 max(400, 13 * n)]);
    ax = axes(fig); imagesc(ax, niv, [0 2]); colormap(ax, [.75 .9 .75; 1 .75 .3; .85 .25 .25]);
    nm = T.nom; for s = 1:n, if T.inclure(s) == 0, nm{s} = ['(excl) ' nm{s}]; end, end
    set(ax, 'XTick', 1:numel(fam), 'XTickLabel', {'masks', 'activity', 'SCE', 'images', 'colours', 'running'}, 'YTick', 1:n, ...
        'YTickLabel', nm, 'TickLabelInterpreter', 'none', 'FontSize', 6, 'XAxisLocation', 'top');
    exportgraphics(fig, fullfile(o.sortie, 'resume.png'), 'Resolution', 130); close(fig);
catch err
    fprintf('resume.png : %s\n', err.message);
end
if figures
    Tt = T; Cc = C; dossier = fullfile(o.sortie, 'figures');
    parfor (s = 1:n, o.n_workers)
        try
            cq_figure_session(Tt(s, :), Tt, Cc{s}, fullfile(dossier, [Tt.nom{s} '.png'])); %#ok<PFBNS>
        catch err
            fprintf('figure %s : %s\n', Tt.nom{s}, err.message);
        end
    end
end
fprintf('Écrit dans %s\n', o.sortie);
end


function ecrire(f, m, c, version) %#ok<INUSD>
save(f, 'm', 'c', 'version');
end
