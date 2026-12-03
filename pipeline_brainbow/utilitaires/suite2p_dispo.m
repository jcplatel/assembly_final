function ok = suite2p_dispo(path)
%SUITE2P_DISPO  true si lire_suite2p(path, ...) peut lire quelque chose :
%   Fall.mat dans path, ou .npy suite2p (dans path ou via source_suite2p.txt).
%   26 nov. 2026.
ok = isfile(fullfile(path, 'Fall.mat')) || ~isempty(dossier_npy_suite2p(path));
end
