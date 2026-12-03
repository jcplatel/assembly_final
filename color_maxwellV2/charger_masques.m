function [stat, est_cellule, corriges] = charger_masques(dossier)
%% =========================================================================
%  CHARGER_MASQUES (18 nov.)
%  Masques des ROI pour les couleurs : masques_corriges.mat s'il existe dans
%  le dossier (corriger_masques, animaux 446178 et 446198), sinon Fall.mat.
%  est_cellule = iscell de Fall.mat (inchangé). corriges = true si les
%  masques corrigés sont utilisés.
%  =========================================================================
d = regexprep(char(dossier), '[\\/]+$', '');
% 30 nov. : lire_suite2p (Fall.mat s'il existe, sinon .npy suite2p)
fc = fullfile(d, 'masques_corriges.mat');
corriges = isfile(fc);
if corriges
    F = lire_suite2p(d, {'iscell'});
    M = load(fc, 'stat'); stat = M.stat;
else
    F = lire_suite2p(d, {'stat', 'iscell'}); stat = F.stat;
end
est_cellule = F.iscell;
end
