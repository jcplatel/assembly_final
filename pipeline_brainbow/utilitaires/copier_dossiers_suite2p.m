function T = copier_dossiers_suite2p(racine, dest, entrees, journal)
%COPIER_DOSSIERS_SUITE2P  (2 déc. 2026, demandé par l'utilisateur)
%   Copie les dossiers suite2p* trouvés par trouver_dossiers_suite2p de
%   racine vers dest en gardant la structure (dest\<chemin relatif>), sans
%   les images (.tif, .tiff, .bin). robocopy : les fichiers déjà copiés et
%   identiques sont sautés ; rien n'est supprimé à la destination ; la source
%   n'est que lue.
%   Exemple :
%     copier_dossiers_suite2p('\\Crepel-7960\d\Imaging\FCD', ...
%         'E:\Data\project dysplasia\data\FCD', sessions_fcd_suite2p(), ...
%         'D:\claude\brainbow project\logs\copie_suite2p_fcd.log');
T = trouver_dossiers_suite2p(racine, entrees);
T = T(strcmp(T.statut, 'ok'), :);
T.code = nan(height(T), 1);
for k = 1:height(T)
    cible = fullfile(dest, T.relatif{k});
    cmd = sprintf(['robocopy "%s" "%s" *.* /S /XF *.tif *.tiff *.bin /COPY:DAT /DCOPY:DA ' ...
        '/R:2 /W:5 /NP /NFL /NDL /LOG+:"%s"'], T.suite2p{k}, cible, journal);
    T.code(k) = system(cmd);
    fprintf('%3d/%d  code %d  %s\n', k, height(T), T.code(k), T.relatif{k});
end
% robocopy : code < 8 = réussi (0 rien à copier, 1 copié, 2-7 extras/différences)
fprintf('Échecs (code >= 8) : %d\n', sum(T.code >= 8));
end
