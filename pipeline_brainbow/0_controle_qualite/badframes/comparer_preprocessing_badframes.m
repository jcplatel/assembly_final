function T = comparer_preprocessing_badframes(dossier_cache, sessions)
%COMPARER_PREPROCESSING_BADFRAMES  preprocessing_7 « avant » (bad frames
%   règle 'rms', remplissage linéaire) contre « après » (règle 'mad' k = 4,
%   linéaire + bruit), réglages A108 (MinPeakDistancesce 6, hyperactives
%   gardées) mais détection findpeaks (pas de CASCADE : rapide).
%   Caches dans dossier_cache (jamais dans les données brutes). 3 déc. 2026.
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(fileparts(ici))));
racine = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6\';
if nargin < 2 || isempty(sessions)
    d = dir([racine 'analyses\consensus_K8-14\*_sans_indice']); sessions = {d.name};
end
cfg = config_brainbow();
cfg.pre.MinPeakDistancesce = 6; cfg.pre.retirer_hyperactives = false;
q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p'}, q.VariableNames), 'char');
S = readtable(cfg.fichier_sessions, q);
cle = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
var = {'avant', 'rms', 'lineaire'; 'apres', 'mad', 'lineaire_bruit'};
L = {};
for s = 1:numel(sessions)
    i = find(strcmp(cle, sessions{s}), 1);
    D = load(S.fichier_data{i}, 'data_recording'); D = D.data_recording;
    chemin = [regexprep(S.dossier_suite2p{i}, '[\\/]+$', '') filesep];
    for v = 1:2
        o = cfg.pre; o.badframes_regle = var{v, 2}; o.badframes_k = 4;
        o.remplissage_badframes = var{v, 3};
        o.dossier_cache = fullfile(dossier_cache, sessions{s});
        [~, ~, Raster, ~, ~, ~, ~, WinRest, ~, TRace, ~, ~, ~, bad, ~, ~, ~, ~, ~, o2, dg] = ...
            evalc_silencieux(D, o, chemin, cfg.graine);
        L(end+1, :) = {sessions{s}, var{v, 1}, 100 * mean(logical(bad)), numel(WinRest) / D.sampling_rate / 60, ...
            sum(Raster(:) > 0), o2.sce_n_cells_threshold_calcule, numel(TRace), dg.n_SCE_hasard}; %#ok<AGROW>
    end
    fprintf('%s fait\n', sessions{s});
end
T = cell2table(L, 'VariableNames', {'session', 'version', 'pct_bad', 'repos_min', 'n_transitoires', ...
    'seuil_SCE', 'n_SCE', 'n_SCE_hasard'});
end

function varargout = evalc_silencieux(D, o, chemin, graine)
varargout = cell(1, 21);
[~, varargout{:}] = evalc('preprocessing_7(D.F, o, D.speed, chemin, D.sampling_rate, '''', graine)');
end
