function lancer_443669_220614_s2p20261203()
%LANCER_443669_220614_S2P20261203  Voie 1 (3 déc. 2026, demandé par
%   l'utilisateur) : 443669 220614 p0 et p1 avec le suite2p refait AVEC
%   recalage sur le film Bruker d'origine (suite2p_recalage_bruker.py ;
%   <session>\suite2p_20261203\plane0, couleurs MaxwellAuto sur images
%   Brainbow recalées, data_recording = F des nouvelles cellules).
%   Mêmes réglages que resultats_v4_calibre. Sortie :
%   nocues\resultats_v4_s2p20261203_443669.
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici)));
sessions = {'443669_220614_plane0_sans_indice', '443669_220614_plane1_sans_indice'};
t = struct('session', {}, 'colonne', {}, 'valeur', {});
for k = 1:2
    d = fullfile(sprintf('E:\\Data\\Aurelie\\data\\nocues\\443669\\220614_plane%d', k - 1), 'suite2p_20261203', 'plane0');
    t(end+1) = struct('session', sessions{k}, 'colonne', 'dossier_suite2p', 'valeur', [d filesep]); %#ok<AGROW>
    t(end+1) = struct('session', sessions{k}, 'colonne', 'fichier_data', 'valeur', fullfile(d, 'data_recording.mat')); %#ok<AGROW>
    t(end+1) = struct('session', sessions{k}, 'colonne', 'fichier_colorcell', 'valeur', fullfile(d, 'colorcell_MaxwellAuto.mat')); %#ok<AGROW>
end
v.dossier = 'resultats_v4_s2p20261203_443669';
v.table = t;
lancer_A108_v4_calibre(sessions, [], 2, v);
end
