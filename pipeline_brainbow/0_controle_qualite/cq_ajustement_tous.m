function T = cq_ajustement_tous()
%CQ_AJUSTEMENT_TOUS  cq_ajustement_brainbow sur toutes les sessions de
%   sessions_brainbow.xlsx (inclure 0 et 1), pool de 4 processus. Écrit
%   <sortie>\ajustement_brainbow.csv et un résumé par animal à l'écran.
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici))); addpath(fullfile(fileparts(fileparts(ici)), 'color_maxwellV2'));
o = cq_options();
q = detectImportOptions(o.fichier_sessions);
q = setvartype(q, {'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', 'dossier_suite2p', ...
    'fichier_colorcell'}, 'char');
S = readtable(o.fichier_sessions, q);
S.nom = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
n = height(S); M = cell(n, 1);
if isempty(gcp('nocreate')), parpool('Processes', o.n_workers); end
dossiers = S.dossier_suite2p;
parfor (s = 1:n, o.n_workers)
    try
        M{s} = cq_ajustement_brainbow(dossiers{s});
    catch err
        M{s} = struct('n_cell', NaN, 'contraste_med', NaN, 'decal_med_px', NaN, 'recouvr_med', NaN, ...
            'precision_med', NaN, 'homog_med', NaN, 'pct_contraste_ok', NaN, 'pct_colle', NaN, 'image', '', 'erreur', err.message);
    end
end
T = [S(:, {'nom', 'inclure', 'id_animal', 'id_condition'}), struct2table(vertcat(M{:}), 'AsArray', true)];
writetable(T, fullfile(o.sortie, 'ajustement_brainbow.csv'));
v = {'contraste_med', 'decal_med_px', 'recouvr_med', 'precision_med', 'homog_med', 'pct_colle'};
G = groupsummary(T(T.n_cell > 0, :), 'id_animal', 'median', v);
disp(G)
fprintf('Erreurs : %d\n', sum(~cellfun(@isempty, T.erreur)));
end
