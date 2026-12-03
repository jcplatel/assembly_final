function R = lancer_cytbow_A108(liste_K, n_coeurs, min_cellules)
%LANCER_CYTBOW_A108  Détection d'assemblées (étape 1, réglage A108) sur les
%   sessions cytbow (NAS) pas encore analysées, pour quelques K seulement.
%   1) inventaire_cytbow : sessions avec .npy suite2p, absentes de sessions_brainbow.xlsx
%   2) dossier local par session (rien n'est écrit sur le NAS) :
%      <racine>\donnees\<animal>_<date>_<plan>\source_suite2p.txt (-> .npy)
%      et data_recording.mat (F des iscell, vitesse ABF sinon NWB, sampling_rate)
%      min_cellules (défaut 100) : en dessous, session ni préparée ni analysée
%   3) étape 1 du pipeline avec les options de prétraitement d'A108 (lues
%      dans un pretraitement.mat d'A108) et les réglages k-means d'A108
%   4) tableau : nb d'assemblées par session et par K -> reports\
%   26 nov. 2026.
if nargin < 1 || isempty(liste_K), liste_K = [5 10]; end
if nargin < 2 || isempty(n_coeurs), n_coeurs = 10; end
if nargin < 3 || isempty(min_cellules), min_cellules = 100; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici)));
addpath('C:\Users\jcplatel\Desktop\matlab\assemblyJC');            % abfload
racine = 'E:\Data\Aurelie\analysis\Final\assembly\cytbow';
ref = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
rapport = 'D:\claude\brainbow project\reports';
if ~isfolder(racine), mkdir(racine); end

%% 1. inventaire
T = inventaire_cytbow([], [], fullfile(rapport, 'inventaire_cytbow.csv'));
A = T(T.npy_ok & ~T.deja_analysee & T.n_abf > 0, :);
fprintf('%d sessions à analyser\n', height(A));

%% 2. données locales (en parallèle : lecture réseau + ABF)
n = height(A);
dossier = fullfile(racine, 'donnees', strcat(A.id_animal, '_', A.id_session, '_', A.id_champ));
fichier_data = fullfile(dossier, 'data_recording.mat');
p = gcp('nocreate');
if ~isempty(p) && p.NumWorkers ~= n_coeurs, delete(p); p = []; end
if isempty(p), parpool('Processes', n_coeurs); end
ok = true(n, 1); n_iscell = nan(n, 1);
src = A.dossier_suite2p; fabf = A.fichier_abf; champ = A.id_champ;
parfor i = 1:n
    [ok(i), n_iscell(i)] = preparer_session(src{i}, fabf{i}, champ{i}, dossier{i}, fichier_data{i}, min_cellules);
end
fprintf('préparation : %d/%d sessions prêtes ; %d exclues (< %d cellules)\n', ...
    sum(ok), n, sum(n_iscell < min_cellules), min_cellules);

%% 3. table et configuration A108 (étape 1 seulement)
cond = repmat({'sans_indice'}, n, 1); cond(strcmp(A.ceinture, 'cued')) = {'avec_indice'};
S = table(double(ok), A.id_animal, A.id_champ, A.id_session, cond, fichier_data, ...
    strcat(dossier, filesep), repmat({''}, n, 1), nan(n, 1), ...
    'VariableNames', {'inclure', 'id_animal', 'id_champ', 'id_session', 'id_condition', ...
    'fichier_data', 'dossier_suite2p', 'fichier_colorcell', 'um_par_px'});
cfg = config_brainbow();
cfg.PathSave = fullfile(racine, sprintf('resultats_A108_K%s', strjoin(string(liste_K), '_')));
if ~isfolder(cfg.PathSave), mkdir(cfg.PathSave); end
cfg.fichier_sessions = fullfile(cfg.PathSave, 'sessions_cytbow.xlsx');
writetable(S, cfg.fichier_sessions);
cfg.conditions = {};
cfg.analyse = '';
cfg.version_assemblees = 'v1';
d = dir(fullfile(ref, '*', 'pretraitement.mat'));
o = load(fullfile(d(1).folder, d(1).name), 'opts_utilisees');
cfg.pre = o.opts_utilisees;                  % options de prétraitement d'A108 (CASCADE, MPD 6, ...)
cfg.asm.seuil_clusters = 'rang';             % A108 (parametres_analyse.txt)
cfg.asm.percentile_seuil = 90;
cfg.liste_K = liste_K;
cfg.faire_etape1 = true; cfg.faire_etape2 = false; cfg.faire_etape3 = false;
cfg.faire_etape3b = false; cfg.faire_etape4 = false; cfg.faire_etape5 = false;
cfg.faire_figures = false; cfg.executer_scripts_anciens = false;

p = gcp('nocreate');
if ~isempty(p) && p.NumWorkers ~= n_coeurs, delete(p); p = []; end
if isempty(p), parpool('Processes', n_coeurs); end
main_brainbow(cfg);

%% 4. comptes
R = S(:, {'id_animal', 'id_session', 'id_champ', 'id_condition'});
R.n_iscell = n_iscell;
R.n_cellules = nan(n, 1); R.n_SCE = nan(n, 1);
for k = liste_K, R.(sprintf('asm_K%d', k)) = nan(n, 1); end
R.vitesse = repmat({''}, n, 1);
for i = 1:n
    if isfile(fichier_data{i})
        m = load(fichier_data{i}, 'data_recording');
        if isfield(m.data_recording, 'source_vitesse'), R.vitesse{i} = m.data_recording.source_vitesse;
        else, R.vitesse{i} = 'abf'; end
    end
    ds = fullfile(cfg.PathSave, sprintf('%s_%s_%s_%s', S.id_animal{i}, S.id_session{i}, S.id_champ{i}, S.id_condition{i}));
    fp = fullfile(ds, 'pretraitement.mat');
    if isfile(fp)
        m = load(fp, 'NCell', 'Race'); R.n_cellules(i) = m.NCell; R.n_SCE(i) = size(m.Race, 2);
    end
    for k = liste_K
        fa = fullfile(ds, sprintf('k%d', k), 'assemblees.mat');
        if isfile(fa)
            m = load(fa, 'assemblyortho'); R.(sprintf('asm_K%d', k))(i) = numel(m.assemblyortho);
        end
    end
end
writetable(R, fullfile(rapport, 'cytbow_assemblees_par_session.csv'));
writetable(R, fullfile(cfg.PathSave, 'assemblees_par_session.csv'));
disp(groupsummary(R, {'id_animal', 'id_condition'}, 'sum', R.Properties.VariableNames(startsWith(R.Properties.VariableNames, 'asm_'))));
end


function [ok, ncell] = preparer_session(src, fabf, champ, dossier, fichier_data, min_cellules)
% Dossier local de travail : source_suite2p.txt (-> .npy du NAS, lus par
% lire_suite2p) + data_recording.mat (F iscell, vitesse ABF, sinon NWB). Pas de Fall.mat.
ok = true; ncell = NaN;
[~, nom] = fileparts(dossier);
if ~isfolder(dossier), mkdir(dossier); end
fall_local = fullfile(dossier, 'Fall.mat');          % copies des 1ers lancements : retirées
if isfile(fall_local), delete(fall_local); end
fid = fopen(fullfile(dossier, 'source_suite2p.txt'), 'w'); fprintf(fid, '%s', src); fclose(fid);
try
    I = lire_suite2p(dossier, {'iscell'});       % seuil de cellules avant tout le reste
    ncell = sum(I.iscell(:, 1) > 0);
catch err
    ok = false;
    fprintf(2, '%s : ERREUR %s\n', nom, err.message);
    return
end
if ncell < min_cellules
    ok = false;
    if isfile(fichier_data), delete(fichier_data); end
    fprintf('%s : %d cellules < %d, exclue\n', nom, ncell, min_cellules);
    return
end
if isfile(fichier_data)                  % déjà prêt, sauf vitesse ratée (tout NaN) : refait
    m = load(fichier_data, 'data_recording');
    if any(~isnan(m.data_recording.speed)), return, end
    delete(fichier_data);
end
try
    Fa = lire_suite2p(dossier, {'F', 'iscell'});
    garde = Fa.iscell(:, 1) > 0;
    nt = size(Fa.F, 2);
    p = strsplit(nom, '_');                      % animal_aammjj_planeN
    % vitesse : ABF, sinon (erreur, pas de calibration par tours) NWB
    source_vitesse = 'abf'; note = '';
    try
        plan = str2double(champ(end));
        n_plans = 2;
        y = dir(fullfile(fileparts(src), 'nwb_abf_*.yaml'));
        if ~isempty(y)
            t = regexp(fileread(fullfile(y(1).folder, y(1).name)), 'n_imaging_planes:\s*(\d+)', 'tokens', 'once');
            if ~isempty(t), n_plans = str2double(t{1}); end
        end
        [speed, info] = vitesse_abf(fabf, plan, n_plans, nt);
        if isnan(info.cm_par_pas), error('%d tours dans l''ABF : pas de calibration', info.n_tours); end
        note = sprintf('%d tours, CV pas/tour %.2f', info.n_tours, info.cv_pas_par_tour);
    catch e_abf
        [speed, info] = vitesse_nwb(p{1}, p{2}, p{3}, nt);
        info.erreur_abf = e_abf.message;
        source_vitesse = 'nwb';
        note = sprintf('ABF : %s', e_abf.message);
    end
    fs = info.fs_imagerie;
    if isnan(fs), error('fréquence d''imagerie inconnue'); end
    data_recording = struct('identifier', nom, 'F', double(Fa.F(garde, :)), ...
        'sampling_rate', fs, 'speed', speed, 'position', [], 'path', dossier, ...
        'source_vitesse', source_vitesse, 'info_vitesse', info, 'source', src); %#ok<NASGU>
    save(fichier_data, 'data_recording', '-v7.3');
    fprintf('%s : %d cellules, vitesse %s (%s)\n', nom, sum(garde), upper(source_vitesse), note);
catch err
    ok = false;
    fprintf(2, '%s : ERREUR %s\n', nom, err.message);
end
end
