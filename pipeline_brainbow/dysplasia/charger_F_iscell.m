function [F, iscell] = charger_F_iscell(dossier)
%CHARGER_F_ISCELL  (2 déc. 2026) F brut (ROI x temps, single) et iscell du
%   dossier suite2p : Fall.mat s'il contient F, sinon F.npy + iscell.npy
%   (Fall.mat incomplet, p. ex. mtor31 1992 10-11, 14-11, 26-11-2025).
f = fullfile(dossier, 'Fall.mat');
a_F = false;
if isfile(f), w = whos('-file', f); a_F = any(strcmp({w.name}, 'F')); end
if a_F
    S = load(f, 'F', 'iscell'); F = S.F; iscell = S.iscell;
else
    F = lire_npy(fullfile(dossier, 'F.npy'));
    iscell = double(lire_npy(fullfile(dossier, 'iscell.npy')));
end
if size(iscell, 1) ~= size(F, 1), error('charger_F_iscell : %d ROI dans F, %d dans iscell', size(F, 1), size(iscell, 1)); end
end
