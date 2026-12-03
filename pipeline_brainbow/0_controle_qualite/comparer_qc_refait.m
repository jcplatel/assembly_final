function T = comparer_qc_refait(noms, sous_dossier)
%COMPARER_QC_REFAIT  Branche les suite2p refaits (brancher_suite2p_refait) et
%   passe l'ancienne et la nouvelle version au même contrôle (cq_session).
%   noms : noms de sessions de la table (id_animal_id_session_id_champ_id_condition)
%   Écrit E:\...\controle_qualite\suite2p_refait\qc_ancien_nouveau.csv (ajoute
%   les sessions aux lignes déjà présentes). 26 nov. 2026.
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici))); addpath(fullfile(fileparts(fileparts(ici)), 'color_maxwellV2'));
o = cq_options();
% 26 nov. : sous_dossier facultatif (ex. 'suite2p_20261126_corrige\plane0') ; la version
% s'appelle alors 'nouveau_<dossier>'
if nargin < 2, sous_dossier = ''; end
% pool limité : sinon un parfor interne ouvre le pool par défaut (30 processus)
if isempty(gcp('nocreate')), parpool('Processes', o.n_workers); end
q =detectImportOptions(o.fichier_sessions);
q = setvartype(q, {'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', 'dossier_suite2p', 'fichier_colorcell'}, 'char');
S = readtable(o.fichier_sessions, q);
S.nom = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
S.graine = cellfun(@(s) 1 + mod(sum(double(s) .* (1:numel(s))), 1e6), S.nom);
sortie = fullfile(o.sortie, 'suite2p_refait'); fcsv = fullfile(sortie, 'qc_ancien_nouveau.csv');
garder = {'n_roi', 'n_cellules', 'diam_um', 'contraste_masque', 'pct_doublons', 'pct_cell_grands', 'grands_cell_min', 'bruit_nu', ...
    'n_SCE', 'SCE_min', 'part_SCE_hasard', 'pct_colorees', 'n_colorees', 'pct_R', 'pct_V', 'pct_B', 'pct_RV', 'pct_RB', 'pct_VB', ...
    'snr_R', 'snr_V', 'snr_B', 'decal_gcamp_px', 'n_courses', 'pct_course'};
T = table();
for k = 1:numel(noms)
    i = find(strcmp(S.nom, noms{k}));
    s = table2struct(S(i, :));
    session = regexprep(s.dossier_suite2p, '[\\/]+$', '');
    b = brancher_suite2p_refait(session, sous_dossier);
    if ~isempty(b.erreur), fprintf('%s : %s\n', noms{k}, b.erreur); continue; end
    s2 = s; s2.dossier_suite2p = [b.dossier filesep];
    s2.fichier_data = fullfile(b.dossier, 'data_recording.mat');
    s2.fichier_colorcell = fullfile(b.dossier, 'colorcell_MaxwellAuto.mat');
    for v = 1:2
        if v == 1, x = s; nv = 'ancien'; else, x = s2; nv = 'nouveau'; if ~isempty(sous_dossier), nv = ['nouveau_' strtok(sous_dossier, '\/')]; end, end
        m = cq_session(x, o);
        L = table(string(noms{k}), string(nv), 'VariableNames', {'session', 'version'});
        for g = garder, if isfield(m, g{1}), L.(g{1}) = m.(g{1}); else, L.(g{1}) = NaN; end, end
        T = [T; L]; %#ok<AGROW>
        fprintf('%s %s : %d cellules, %.0f%% grands transients, %d SCE, %.0f%% colorées\n', noms{k}, nv, ...
            m.n_cellules, m.pct_cell_grands, m.n_SCE, m.pct_colorees);
    end
end
if isfile(fcsv)
    A = readtable(fcsv, 'TextType', 'string'); A = A(~ismember(A.session + "|" + A.version, T.session + "|" + T.version), :); T = [A; T];
end
writetable(T, fcsv);
end
