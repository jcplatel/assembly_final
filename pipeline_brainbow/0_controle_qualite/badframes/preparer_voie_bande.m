function roi = preparer_voie_bande(sessions, dossier_bandes, dossier_sortie)
%PREPARER_VOIE_BANDE  Voie 2 (3 déc. 2026, demandé par l'utilisateur) :
%   pour chaque session, lit cellules_bande_<session>.csv (cellules_dans_bande,
%   règle ≥ 1 % des images) et écrit dans dossier_sortie une copie du fichier
%   couleur de la table où ces cellules sont noires (8 = none). Les données
%   brutes ne sont pas touchées.
%   Renvoie le texte roi_exclues ('session:i,j;...') pour cfg.pre.roi_exclues.
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
f_table = fullfile(r, 'resultats_v4_calibre', 'sessions_v4_calibre.xlsx');
q = detectImportOptions(f_table);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p', 'fichier_colorcell'}, q.VariableNames), 'char');
S = readtable(f_table, q);
nom = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
if ~isfolder(dossier_sortie), mkdir(dossier_sortie); end
morceaux = {};
for k = 1:numel(sessions)
    i = find(strcmp(nom, sessions{k}), 1);
    court = erase(sessions{k}, '_sans_indice');
    T = readtable(fullfile(dossier_bandes, ['cellules_bande_' court '.csv']));
    ex = T.cellule(T.exclue == 1)';
    d = S.dossier_suite2p{i}; if ~any(d(end) == '\/'), d = [d filesep]; end
    [colorcell, src] = charger_couleurs(d, S.fichier_colorcell{i});
    assert(numel(colorcell) == height(T), '%s : %d couleurs, %d cellules', court, numel(colorcell), height(T));
    avant = colorcell(ex)';
    colorcell(ex) = 8;
    f = fullfile(dossier_sortie, ['colorcell_bande_' court '.mat']);
    source = src; cellules_noircies = ex; couleurs_avant = avant; %#ok<NASGU>
    save(f, 'colorcell', 'source', 'cellules_noircies', 'couleurs_avant');
    fprintf('%s : %d cellules noircies %s (couleurs avant %s) ; source %s\n', court, numel(ex), mat2str(ex), mat2str(avant), src);
    morceaux{end+1} = sprintf('%s:%s', sessions{k}, strjoin(arrayfun(@num2str, ex, 'uni', 0), ',')); %#ok<AGROW>
end
roi = strjoin(morceaux, ';');
end
