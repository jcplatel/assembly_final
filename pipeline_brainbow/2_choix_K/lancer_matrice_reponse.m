function lancer_matrice_reponse(racine, analyse)
%LANCER_MATRICE_REPONSE  Calcule la matrice de réponse croisée (seule, sans
%   refaire l'étape 2) pour toutes les sessions d'une analyse existante.
%   Défaut : A108 (resultats_cascade75_mpd6, consensus_K8-14). 28 nov. 2026.
if nargin < 1, racine = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6'; end
if nargin < 2, analyse = 'consensus_K8-14'; end
addpath(genpath(fileparts(fileparts(mfilename('fullpath')))));
da = fullfile(racine, 'analyses', analyse);
L = dir(fullfile(da, '*', 'choix_K.mat'));
ok = 0;
for i = 1:numel(L)
    [~, nom] = fileparts(L(i).folder);
    try
        R = matrice_reponse_croisee(L(i).folder, fullfile(racine, nom), nom, fullfile(da, 'matrice_reponse'));
        if ~isempty(R), ok = ok + 1; end
    catch e
        fprintf('%s : %s\n', nom, e.message);
    end
end
fprintf('%d / %d sessions -> %s\n', ok, numel(L), fullfile(da, 'matrice_reponse'));
end
