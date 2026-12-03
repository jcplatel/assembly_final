function [score, info] = score_fiabilite_couleur(details)
%% =========================================================================
%  SCORE_FIABILITE_COULEUR (2 déc. 2026, demandée par l'utilisateur)
%  Score de fiabilité de la couleur MaxwellAuto de chaque cellule :
%  P(couleur = GT) estimée par une logistique sur log(marge + 0,02) et log(somme nette
%  R+V+B), ajustée sur les 4 sessions GT (444119 220919, 220923 ;
%  444175 221125 ; 411582 230331). Voir fiabilite_couleurs_GT.m,
%  fiabilite_couleurs_paires.m et ANALYSIS_LOG (2 déc.).
%  AUC en laissant une session de côté : 0,80 / 0,82 / 0,84 / 0,72.
%  Les noires de marge (< 0,05) ne doivent PAS être recolorées sur la foi du
%  score : même à score >= 0,5, accord GT 42 % et accord entre deux jours 48 %.
%  ATTENTION : bon pour CLASSER les cellules d'une session ; le niveau
%  absolu dépend de la session (411582 230331 surestimée de 0,2-0,3).
%
%  details : structure de couleurs_details_Auto.mat (champs marge,
%            classe_triangle, colorcell, info_maxwell.somme) ou chemin du
%            fichier.
%  score   : NaN pour les cellules que le triangle ne colore pas (rejets
%            d'intensité, masques trop gros) ; calculé aussi pour les
%            cellules passées en noir par la marge (< marge_min).
%  =========================================================================
if ischar(details) || isstring(details)
    f = char(details);
    v = intersect({'marge', 'classe_triangle', 'colorcell', 'info_maxwell', 'marge_min', 'masques_trop_gros'}, who('-file', f));
    details = load(f, v{:});
end
% 3 déc. : log(marge + 0,02) au lieu de la marge. La marge linéaire surestimait les cellules
% proches d'une frontière (marge < 0,05 : score moyen 0,49 pour 36 % d'accord ; maintenant 0,36).
% AUC LOSO 0,80 / 0,82 / 0,84 / 0,72 (avant 0,77 / 0,81 / 0,82 / 0,71).
mu = [-1.733370, -1.003557]; sd = [0.807325, 0.695146];   % log_marge, log_somme (cellules GT)
beta = [0.806775; 0.903224; 1.068314];                     % constante, log_marge, log_somme
marge_min = 0.05;
if isfield(details, 'marge_min'), marge_min = details.marge_min; end

marge = details.marge(:);
somme = details.info_maxwell.somme(:);
classe = details.classe_triangle(:);
Z = ([log(marge + 0.02), log(somme + 1e-3)] - mu) ./ sd;
score = 1 ./ (1 + exp(-(beta(1) + Z * beta(2:3))));
pop = classe >= 1 & classe <= 6;
% 3 déc. : masques trop gros lus dans details.masques_trop_gros (ne dépend pas des corrections
% à la main, que l'interface écrit dans details.colorcell) ; sinon, ancienne règle sur colorcell
if isfield(details, 'masques_trop_gros') && isfield(details.masques_trop_gros, 'id')
    pop(details.masques_trop_gros.id(details.masques_trop_gros.id <= numel(pop))) = false;
elseif isfield(details, 'colorcell')
    cc = details.colorcell(:);
    pop = pop & ~(cc == 8 & ~(isnan(marge) | marge < marge_min));   % noires pour une autre raison
end
score(~pop) = NaN;
info = struct('mu', mu, 'sd', sd, 'beta', beta, 'marge_min', marge_min, ...
    'modele', 'logistique marge + log(somme + 1e-3), 4 sessions GT, 2 déc. 2026');
end
