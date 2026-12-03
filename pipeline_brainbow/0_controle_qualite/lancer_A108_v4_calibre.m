function lancer_A108_v4_calibre(sessions, etapes, n_sessions_paralleles, variante)
% 3 déc. 2026 : variante (facultatif, struct) pour une version de quelques
% sessions avec les mêmes réglages :
%   .dossier       nom du dossier de sortie (au lieu de resultats_v4_calibre)
%   .roi_exclues   texte 'session:i,j;...' ajouté aux ROI retirées
%   .roi_nan       true : activité des ROI retirées en NaN
%   .table         struct array (session, colonne, valeur) : remplace une
%                  case de la table des sessions (fichier_colorcell, ...)
%LANCER_A108_V4_CALIBRE  Nouvelle analyse sur les réglages d'A108
%   (resultats_cascade75_mpd6, consensus K8-14), avec (1er déc. 2026,
%   demandé par l'utilisateur) :
%     - F brut relu dans data_recording.mat (lecture seule) ;
%     - bad frames remplies par rampe + bruit blanc local ('lineaire_bruit') ;
%     - F0 v4 (opts.ligne_de_base = 'repos_iteratif') ;
%     - détection CASCADE calibrée (opts.detection = 'cascade_calibre',
%       même modèle qu'A108 GC8_EXC_10Hz_smoothing75ms_high_noise, 0,05 faux
%       événement / min, validation croisée en blocs de 150 s, 4 groupes) ;
%     - ROI retirée à la main : 444119 220923 p0 c277 (ROI sans signal).
%   Reste identique à A108 : config 'valide' + MinPeakDistancesce 6,
%   hyperactives gardées, consensus k_start 8, assemblées v1.
%   Écrit dans nocues\resultats_v4_calibre ; caches dans <session>\cache
%   (jamais dans les données brutes). A108 n'est pas touché.
%   sessions : noms 'animal_date_planeK_sans_indice' ({} = toutes celles
%              d'A108) ; etapes : vecteur parmi 1, 2, 3 (défaut 1:3).
if nargin < 2 || isempty(etapes), etapes = 1:3; end
% 2 déc. : nombre de sessions en parallèle (hors opts : ne relance rien) ;
% chaque session lance cascade_processus processus CASCADE
if nargin < 3 || isempty(n_sessions_paralleles), n_sessions_paralleles = 4; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici)));
cfg = config_brainbow();
racine = fileparts(regexprep(cfg.PathSave, '[\\/]+$', ''));
if nargin < 4, variante = struct(); end
nom_sortie = 'resultats_v4_calibre';
if isfield(variante, 'dossier'), nom_sortie = variante.dossier; end
cfg.PathSave = fullfile(racine, nom_sortie);
if ~isfolder(cfg.PathSave), mkdir(cfg.PathSave); end
cfg.analyse = 'consensus_K8-14';
cfg.version_assemblees = 'v1';
cfg.pre.MinPeakDistancesce = 6;
cfg.pre.retirer_hyperactives = false;
cfg.pre.detection = 'cascade_calibre';
cfg.pre.cascade_modele = 'GC8_EXC_10Hz_smoothing75ms_high_noise';
cfg.pre.cascade_processus = 8;          % 8 processus CASCADE par session (4 sessions en parallèle au plus)
cfg.pre.cascade_calibre_lambda = 0.05;
cfg.pre.cascade_calibre_blocs_s = 150;
cfg.pre.cascade_calibre_groupes = 4;
% 1er déc. (demandé par l'utilisateur, option B) : seuil propre à chaque
% cellule (aucune voisine), modèle nul nettoyé, plancher de masse 1
cfg.pre.cascade_calibre_voisins = 1;
cfg.pre.cascade_calibre_masque_eleve_sigma = 2;
cfg.pre.cascade_calibre_masque_creux_sigma = 4;
cfg.pre.cascade_calibre_marge_course_s = [2 3];
cfg.pre.cascade_calibre_seuil_min = 1;
% 1er déc., réglage choisi à l'œil par l'utilisateur dans visionneuse_traces_v4 :
% inférence originale de CASCADE, PA gardés si l'événement a une masse >= 0,7
% et un pic de probabilité >= 0,25, même seuil pour toutes les cellules
% (remplace le seuil calibré ; les options ci-dessus ne servent plus qu'à
% l'estimation des faux sur la trace inversée)
cfg.pre.cascade_calibre_mode = 'fixe';
cfg.pre.cascade_calibre_masse_min = 0.7;
cfg.pre.cascade_calibre_pic_min = 0.25;
cfg.pre.ligne_de_base = 'repos_iteratif';
cfg.pre.remplissage_badframes = 'lineaire_bruit';
cfg.pre.roi_exclues = '444119_220923_plane0_sans_indice:277';
if isfield(variante, 'roi_exclues') && ~isempty(variante.roi_exclues)
    cfg.pre.roi_exclues = [cfg.pre.roi_exclues ';' variante.roi_exclues];
end
if isfield(variante, 'roi_nan') && variante.roi_nan, cfg.pre.roi_exclues_nan = true; end
cfg.cache_session = true;
cfg.choixK.regle = 'consensus';
cfg.choixK.k_start = 8;
cfg.faire_etape1 = ismember(1, etapes); cfg.faire_etape2 = ismember(2, etapes);
cfg.faire_etape3 = ismember(3, etapes);
cfg.faire_etape3b = false; cfg.faire_etape4 = false; cfg.faire_etape5 = false;
cfg.faire_figures = false;

% table : copie de la table d'A108, seules les sessions demandées incluses
q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p', 'fichier_colorcell'}, q.VariableNames), 'char');
S = readtable(cfg.fichier_sessions, q);
nom = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
if ~isempty(sessions)
    manque = setdiff(sessions, nom(S.inclure == 1));
    assert(isempty(manque), 'sessions absentes de la table ou non incluses : %s', strjoin(manque, ', '));
    S.inclure = double(S.inclure == 1 & ismember(nom, sessions));
end
if isfield(variante, 'table')
    for v = variante.table(:)'
        j = find(strcmp(nom, v.session));
        assert(numel(j) == 1, 'session %s absente de la table', v.session);
        S.(v.colonne){j} = v.valeur;
        fprintf('table : %s.%s = %s\n', v.session, v.colonne, v.valeur);
    end
end
cfg.fichier_sessions = fullfile(cfg.PathSave, 'sessions_v4_calibre.xlsx');
writetable(S, cfg.fichier_sessions);
fprintf('%d sessions : %s\n', sum(S.inclure), strjoin(nom(S.inclure == 1), ', '));

if sum(S.inclure) > 1 && n_sessions_paralleles > 1 && isempty(gcp('nocreate'))
    parpool('Processes', n_sessions_paralleles);
end
main_brainbow(cfg);
end
