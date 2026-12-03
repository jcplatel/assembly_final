function T = inventaire_cytbow(racine, fichier_table, fichier_sortie)
%INVENTAIRE_CYTBOW  Liste les sessions de racine\<animal>\<aammjj>_planeN\
%   (fichiers suite2p, ABF, ceinture avec/sans indice d'après le YAML) et
%   marque celles déjà présentes dans sessions_brainbow.xlsx (déjà analysées).
%   Lecture seule sur racine. Écrit fichier_sortie (.csv). 26 nov. 2026.
if nargin < 1 || isempty(racine)
    racine = '\\CossartLab\CossartNAS\Aurelie\data_hne\nwb_to_create\cytbow';
end
if nargin < 2 || isempty(fichier_table)
    fichier_table = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\sessions_brainbow.xlsx';
end
if nargin < 3 || isempty(fichier_sortie)
    fichier_sortie = 'D:\claude\brainbow project\reports\inventaire_cytbow.csv';
end

% sessions déjà connues (toutes lignes, toutes conditions)
q = detectImportOptions(fichier_table);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session'}, q.VariableNames), 'char');
S = readtable(fichier_table, q);
ids = S.id_session;                       % jjmmaaaa (2025) ou aammjj -> aammjj
huit = cellfun(@numel, ids) == 8;
ids(huit) = cellfun(@(x) [x(7:8) x(3:4) x(1:2)], ids(huit), 'UniformOutput', false);
connues = strcat(S.id_animal, '_', ids, '_', S.id_champ);

animaux = dir(racine);
animaux = animaux([animaux.isdir] & ~startsWith({animaux.name}, '.'));
L = {};
for a = 1:numel(animaux)
    an = animaux(a).name;
    ses = dir(fullfile(racine, an));
    ses = ses([ses.isdir] & ~cellfun(@isempty, regexp({ses.name}, '^\d{6}_plane\d$', 'once')));
    for s = 1:numel(ses)
        nom = ses(s).name; d = fullfile(racine, an, nom);
        date = nom(1:6); plan = nom(8:end);
        ds2p = fullfile(d, sprintf('suite2p_%s_%s', an, nom));
        fall = fullfile(ds2p, 'Fall.mat');
        npy_ok = all(cellfun(@(x) isfile(fullfile(ds2p, x)), {'F.npy', 'iscell.npy', 'stat.npy', 'ops.npy'}));
        abf = dir(fullfile(d, sprintf('abf_%s_%s', an, nom), '*.abf'));
        y = dir(fullfile(d, 'nwb_session_data_*.yaml'));
        ceinture = '';
        if ~isempty(y)
            txt = fileread(fullfile(d, y(1).name));
            t = regexp(txt, 'on (\w+) belt', 'tokens', 'once');
            if ~isempty(t), ceinture = t{1}; end
        end
        fabf = '';
        if ~isempty(abf), fabf = fullfile(abf(1).folder, abf(1).name); end
        L(end+1, :) = {an, date, plan, ceinture, isfile(fall), npy_ok, numel(abf), ...
            ismember(sprintf('%s_%s_%s', an, date, plan), connues), ds2p, fabf}; %#ok<AGROW>
    end
end
T = cell2table(L, 'VariableNames', {'id_animal', 'id_session', 'id_champ', 'ceinture', ...
    'fall_ok', 'npy_ok', 'n_abf', 'deja_analysee', 'dossier_suite2p', 'fichier_abf'});
writetable(T, fichier_sortie);
fprintf('%d sessions, %d animaux ; Fall.mat : %d ; npy : %d ; ABF : %d ; déjà analysées : %d ; à faire : %d\n', ...
    height(T), numel(unique(T.id_animal)), sum(T.fall_ok), sum(T.npy_ok), sum(T.n_abf > 0), sum(T.deja_analysee), ...
    sum(T.npy_ok & ~T.deja_analysee));
end
