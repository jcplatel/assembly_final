function lancer_443669_220614_bande()
%LANCER_443669_220614_BANDE  Voie 2 (3 déc. 2026, demandé par l'utilisateur) :
%   443669 220614 p0 et p1, mêmes réglages que resultats_v4_calibre, mais les
%   cellules dont le masque tombe dans la bande sombre de bord du film recalé
%   (≥ 1 % des images hors bad frames ; bandes_noires_nwb, cellules_dans_bande)
%   sont exclues : raster à zéro, activité en NaN, couleur noire.
%   Sortie : nocues\resultats_v4_bande_443669.
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici)));
sessions = {'443669_220614_plane0_sans_indice', '443669_220614_plane1_sans_indice'};
bandes = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\diagnostic_badframes_suite2p\bandes_noires';
sortie = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_v4_bande_443669';
roi = preparer_voie_bande(sessions, bandes, fullfile(sortie, 'couleurs'));
v.dossier = 'resultats_v4_bande_443669';
v.roi_exclues = roi;
v.roi_nan = true;
v.table = struct('session', sessions, 'colonne', 'fichier_colorcell', ...
    'valeur', cellfun(@(s) fullfile(sortie, 'couleurs', ['colorcell_bande_' erase(s, '_sans_indice') '.mat']), sessions, 'uni', 0));
lancer_A108_v4_calibre(sessions, [], 2, v);
end
