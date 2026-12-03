function lancer_A108_411582_s2p20261129(dossier_s2p)
%   dossier_s2p : 'suite2p_20261129' (max_overlap 0,75, défaut) ou
%   'suite2p_20261129_ov50' (max_overlap 0,5) ; sortie suffixée en conséquence.
%LANCER_A108_411582_S2P20261129  Refait A108 (resultats_cascade75_mpd6,
%   consensus_K8-14) sur 411582 230320 p0/p1 avec le suite2p refait le
%   29 nov. 2026 (suite2p 1.1.0, suite2p_reglageA.py, film MotCorr), demandé
%   par l'utilisateur.
%   1. brancher_suite2p_refait : data_recording + couleurs MaxwellAuto dans
%      <session>\suite2p_20261129\plane0 (nouveau dossier, rien d'existant modifié)
%   2. prétraitement = opts_utilisees d'A108 (CASCADE discrets 75 ms, MPD 6...),
%      assemblées et choix du K comme parametres_analyse.txt d'A108
%      (seuil_clusters rang / 90 : NON par défaut dans config_brainbow).
%   Caches CASCADE dans <dossier de la session>\cache (cache_session). Sortie :
%   nocues\resultats_cascade75_mpd6_s2p20261129_411582 (A108 intact).
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici)));
addpath('C:\Users\jcplatel\Desktop\matlab\assembly_final\color_maxwellV2');   % sans sous-dossiers (worktrees : vieilles copies)
if nargin < 1 || isempty(dossier_s2p), dossier_s2p = 'suite2p_20261129'; end
sous = fullfile(dossier_s2p, 'plane0');
suffixe = strrep(dossier_s2p, 'suite2p_', 's2p');
champs = {'plane0', 'plane1'};

cfg = config_brainbow();
racine = fileparts(regexprep(cfg.PathSave, '[\\/]+$', ''));
d108 = fullfile(racine, 'resultats_cascade75_mpd6');
cfg.PathSave = fullfile(racine, ['resultats_cascade75_mpd6_' suffixe '_411582']);
if ~isfolder(cfg.PathSave), mkdir(cfg.PathSave); end
cfg.analyse = 'consensus_K8-14';
cfg.version_assemblees = 'v1';
cfg.asm.seuil_clusters = 'rang';
cfg.asm.percentile_seuil = 90;
cfg.asm.FDR_Q = 0.10; cfg.asm.FDR_Q_activations = 0.10;
cfg.choixK.regle = 'consensus';
cfg.choixK.k_start = 8;
cfg.faire_etape1 = true; cfg.faire_etape2 = true; cfg.faire_etape3 = true;
cfg.faire_etape3b = false; cfg.faire_etape4 = false; cfg.faire_etape5 = false;
cfg.faire_figures = false;

% prétraitement : exactement celui d'A108 (relu), plus le cache hors données brutes
P = load(fullfile(d108, '411582_230320_plane0_sans_indice', 'pretraitement.mat'), 'opts_utilisees');
cfg.pre = P.opts_utilisees;
cfg.cache_session = true;     % caches CASCADE / badframes dans <session résultats>\cache
fprintf('detection = %s ; modele = %s ; MPD sce = %g ; hyperactives retirees = %d\n', ...
    cfg.pre.detection, cfg.pre.cascade_modele, cfg.pre.MinPeakDistancesce, cfg.pre.retirer_hyperactives);

q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p', 'fichier_colorcell'}, q.VariableNames), 'char');
S = readtable(cfg.fichier_sessions, q);
S.inclure(:) = 0;
for c = 1:numel(champs)
    g = find(strcmp(S.id_animal, '411582') & strcmp(S.id_session, '230320') & ...
        strcmp(S.id_champ, champs{c}) & strcmp(S.id_condition, 'sans_indice'));
    assert(numel(g) == 1, '%d lignes pour 411582 230320 %s', numel(g), champs{c});
    session = regexprep(S.dossier_suite2p{g}, '[\\/]+$', '');
    info = brancher_suite2p_refait(session, sous);
    if ~isempty(info.erreur), error('%s : %s', session, info.erreur); end
    fprintf('%s : %d cellules, %d images, %.1f %% colorees\n', session, info.n_cellules, info.n_images, info.pct_colorees);
    nd = fullfile(session, sous);
    S.inclure(g) = 1; S.dossier_suite2p{g} = [nd filesep];
    S.fichier_data{g} = fullfile(nd, 'data_recording.mat');
    S.fichier_colorcell{g} = fullfile(nd, 'colorcell_MaxwellAuto.mat');
end
cfg.fichier_sessions = fullfile(cfg.PathSave, ['sessions_411582_' suffixe '.xlsx']);
writetable(S, cfg.fichier_sessions);

if isempty(gcp('nocreate')), parpool('Processes', 4); end
main_brainbow(cfg);
end
