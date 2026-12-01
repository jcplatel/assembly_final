function T = tester_remplissage_preprocessing(nom, dossier_cache)
%TESTER_REMPLISSAGE_PREPROCESSING  preprocessing_7 avec 'lineaire' puis
%   'lineaire_bruit' sur une session de la table (config 'valide'),
%   caches écrits dans dossier_cache (jamais dans les données brutes).
%   Compare bruit dans les bad frames, transitoires et SCE. 1 déc. 2026.
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(fileparts(ici))));
cfg = config_brainbow();
q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p'}, q.VariableNames), 'char');
S = readtable(cfg.fichier_sessions, q);
i = find(strcmp(strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition), nom), 1);
assert(~isempty(i), 'session %s introuvable', nom);
D = load(S.fichier_data{i}, 'data_recording'); D = D.data_recording;
chemin = [regexprep(S.dossier_suite2p{i}, '[\\/]+$', '') filesep];
meth = {'lineaire', 'lineaire_bruit'};
for m = 1:2
    o = cfg.pre; o.remplissage_badframes = meth{m}; o.dossier_cache = dossier_cache;
    [Tr1b, ~, Raster, ~, ~, Race, ~, ~, ~, ~, ~, DFF0, ~, bad] = ...
        preprocessing_7(D.F, o, D.speed, chemin, D.sampling_rate, '', cfg.graine);
    bad = logical(bad);
    sb = 1.4826 * median(mad(diff(double(DFF0(:, bad)), 1, 2), 1, 2)) / sqrt(2);
    so = 1.4826 * median(mad(diff(double(DFF0(:, ~bad)), 1, 2), 1, 2)) / sqrt(2);
    res(m, :) = [mean(bad) * 100, sb / so, sum(Raster(:)), size(Race, 2)]; %#ok<AGROW>
    if m == 1, Tr1 = Tr1b; else, Tr2 = Tr1b; end
end
T = array2table(res, 'RowNames', meth, 'VariableNames', ...
    {'pct_bad', 'bruit_bad_sur_autour', 'n_transitoires', 'n_SCE'});
fprintf('écart max hors bad frames (Tr1b lissé) : %.3g\n', max(abs(Tr1(:, ~bad) - Tr2(:, ~bad)), [], 'all'));
end
