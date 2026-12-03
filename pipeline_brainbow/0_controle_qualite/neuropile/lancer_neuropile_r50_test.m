function lancer_neuropile_r50_test(r)
%LANCER_NEUROPILE_R50_TEST  Contrôle (28 nov. 2026, demandé par l'utilisateur) :
%   refait A108 (resultats_cascade75_mpd6, consensus_K8-14) sur 443669 220614
%   plane0 seulement, avec F - r (Fneu - Fneu0) (opts.neuropile_r), pour voir
%   si Race, les SCE et les assemblées changent. Prétraitement identique à
%   A108 (opts_utilisees relues dans pretraitement.mat d'A108) + neuropile_r.
%   Caches CASCADE et badframes.mat écrits dans <PathSave>\cache (jamais dans
%   les données brutes). Sortie : resultats_cascade75_mpd6_neuropile_r50_test.
if nargin < 1, r = 0.5; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(fileparts(ici))));
cfg = config_brainbow();
racine = fileparts(regexprep(cfg.PathSave, '[\\/]+$', ''));
d108 = fullfile(racine, 'resultats_cascade75_mpd6', '443669_220614_plane0_sans_indice');
cfg.PathSave = fullfile(racine, sprintf('resultats_cascade75_mpd6_neuropile_r%02d_test', round(100 * r)));
if ~isfolder(cfg.PathSave), mkdir(cfg.PathSave); end
cfg.analyse = 'consensus_K8-14';
cfg.version_assemblees = 'v1';
cfg.pre.MinPeakDistancesce = 6;
cfg.pre.retirer_hyperactives = false;
cfg.choixK.regle = 'consensus';
cfg.choixK.k_start = 8;
cfg.faire_etape1 = true; cfg.faire_etape2 = true; cfg.faire_etape3 = true;
cfg.faire_etape3b = false; cfg.faire_etape4 = false; cfg.faire_etape5 = false;
cfg.faire_figures = false;

% prétraitement : exactement celui d'A108, plus le neuropile et le cache
P = load(fullfile(d108, 'pretraitement.mat'), 'opts_utilisees');
diff_opts = setdiff(fieldnames(P.opts_utilisees), fieldnames(cfg.pre));
if ~isempty(diff_opts), fprintf('Champs d''A108 absents de cfg.pre : %s\n', strjoin(diff_opts', ', ')); end
cfg.pre = P.opts_utilisees;
cfg.pre.neuropile_r = r;
cfg.pre.dossier_cache = fullfile(cfg.PathSave, 'cache', '443669_220614_plane0');

q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p', 'fichier_colorcell'}, q.VariableNames), 'char');
S = readtable(cfg.fichier_sessions, q);
garde = strcmp(S.id_animal, '443669') & strcmp(S.id_session, '220614') & ...
    contains(S.id_champ, '0') & strcmp(S.id_condition, 'sans_indice') & S.inclure == 1;
assert(sum(garde) == 1, '%d lignes trouvées pour 443669 220614 plane0 sans_indice', sum(garde));
S.inclure(:) = 0; S.inclure(garde) = 1;
cfg.fichier_sessions = fullfile(cfg.PathSave, 'sessions_neuropile.xlsx');
writetable(S, cfg.fichier_sessions);
fprintf('Session : %s %s %s, r = %.2f\n', S.id_animal{garde}, S.id_session{garde}, S.id_champ{garde}, r);

if isempty(gcp('nocreate')), parpool('Processes', 4); end
main_brainbow(cfg);
end
