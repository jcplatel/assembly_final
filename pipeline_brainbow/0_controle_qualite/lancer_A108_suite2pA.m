function lancer_A108_suite2pA(animaux)
%LANCER_A108_SUITE2PA  Refait l'analyse A108 (resultats_cascade75_mpd6,
%   consensus K8-14) sur les sessions dont suite2p a été refait en réglage A
%   (dossier suite2p_20261126\plane0 avec data_recording.mat et
%   colorcell_MaxwellAuto.mat). Mêmes réglages qu'A108 : config 'valide' +
%   MinPeakDistancesce 6, retirer_hyperactives false, choix du K consensus
%   k_start 8. Écrit dans resultats_cascade75_mpd6_suite2pA (A108 intact).
%   Table : copie de sessions_brainbow.xlsx où seules ces sessions sont à
%   inclure = 1 et pointent vers les nouveaux fichiers. 26 nov. 2026.
if nargin < 1, animaux = {'446178'}; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici)));
cfg = config_brainbow();
racine = fileparts(regexprep(cfg.PathSave, '[\\/]+$', ''));
cfg.PathSave = fullfile(racine, 'resultats_cascade75_mpd6_suite2pA');
if ~isfolder(cfg.PathSave), mkdir(cfg.PathSave); end
cfg.analyse = 'consensus_K8-14';
cfg.version_assemblees = 'v1';   % comme A108 (une assemblée par cellule)
cfg.pre.MinPeakDistancesce = 6;
cfg.pre.retirer_hyperactives = false;
cfg.choixK.regle = 'consensus';
cfg.choixK.k_start = 8;
cfg.faire_etape1 = true; cfg.faire_etape2 = true; cfg.faire_etape3 = true;
cfg.faire_etape3b = false; cfg.faire_etape4 = false; cfg.faire_etape5 = false;
cfg.faire_figures = false;

% table : uniquement les sessions refaites, vers les nouveaux fichiers
q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p', 'fichier_colorcell'}, q.VariableNames), 'char');
S = readtable(cfg.fichier_sessions, q);
S.inclure(:) = 0;
for i = 1:height(S)
    if ~ismember(S.id_animal{i}, animaux) || ~strcmp(S.id_condition{i}, 'sans_indice'), continue, end
    nd = fullfile(regexprep(S.dossier_suite2p{i}, '[\\/]+$', ''), 'suite2p_20261126', 'plane0');
    fd = fullfile(nd, 'data_recording.mat'); fc = fullfile(nd, 'colorcell_MaxwellAuto.mat');
    if isfile(fd) && isfile(fc)
        S.inclure(i) = 1; S.dossier_suite2p{i} = [nd filesep];
        S.fichier_data{i} = fd; S.fichier_colorcell{i} = fc;
    end
end
cfg.fichier_sessions = fullfile(cfg.PathSave, 'sessions_suite2pA.xlsx');
writetable(S, cfg.fichier_sessions);
fprintf('%d sessions : %s\n', sum(S.inclure), strjoin(strcat(S.id_animal(S.inclure == 1), '_', ...
    S.id_session(S.inclure == 1), '_', S.id_champ(S.inclure == 1)), ', '));

if isempty(gcp('nocreate')), parpool('Processes', 4); end   % sinon 30 processus
main_brainbow(cfg);
end
