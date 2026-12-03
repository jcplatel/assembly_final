function B = bandes_noires_nwb(fichier_nwb, fall, sortie_mat, marge_lue)
%BANDES_NOIRES_NWB  Retrouve, image par image, le décalage appliqué par la
%   correction de mouvement d'origine (film motion_corrected_ci_movie du NWB)
%   en comptant les lignes / colonnes vides (bande noire de remplissage) le
%   long des 4 bords. Lecture seule, par blocs de 500 images, seulement une
%   bande de marge_lue px (défaut 60) le long de chaque bord.
%   3 déc. 2026, demandé par l'utilisateur (443669 220614).
%   L'orientation du film NWB est ramenée à celle de suite2p (ops.meanImg de
%   fall) en testant transposition / retournements sur 300 images.
%   Sortie (sortie_mat) : B.haut, B.bas, B.gauche, B.droite (1 x images, en px,
%   repère suite2p : haut = petits y), B.transfo, B.r_orientation, B.vide.
if nargin < 4 || isempty(marge_lue), marge_lue = 60; end
ds = '/acquisition/motion_corrected_ci_movie/data';
I = h5info(fichier_nwb, ds); sz = I.Dataspace.Size; nz = sz(3);
O = load(fall, 'ops'); M = double(O.ops.meanImg);

% orientation : moyenne de 300 images du milieu contre meanImg suite2p
k0 = round(nz / 2);
A = double(h5read(fichier_nwb, ds, [1 1 k0], [sz(1) sz(2) 300]));
mA = mean(A, 3);
transfos = {@(x) x, @(x) x.', @(x) flipud(x), @(x) fliplr(x), @(x) flipud(x.'), @(x) fliplr(x.'), @(x) rot90(x, 2), @(x) rot90(x.', 2)};
r = zeros(1, numel(transfos));
for i = 1:numel(transfos)
    t = transfos{i}(mA);
    if isequal(size(t), size(M)), r(i) = corr(t(:), M(:)); else, r(i) = -Inf; end
end
[r_best, ib] = max(r);
fprintf('orientation : transformation %d, r = %.3f (autres : %s)\n', ib, r_best, mat2str(r, 2));
% valeur de remplissage : minimum du film sur ces images
vide = min(A(:));
fprintf('valeur minimale (remplissage supposé) : %g ; part de pixels à cette valeur : %.4f\n', vide, mean(A(:) == vide));
clear A

% 3 déc. : le remplissage n'est pas à 0 (bande sombre ≈ 1600 sur 443669
% 220614 p1). Profil moyen de chaque ligne / colonne de bord, image par
% image ; une ligne est « vide » si son intensité tombe sous seuil_rel
% (0,6) fois sa médiane dans le temps ; bande = lignes vides consécutives
% depuis le bord. Dans le repère NWB (dim1 = lignes de la matrice lue).
seuil_rel = 0.6;
P1 = zeros(marge_lue, nz); P1f = P1; P2 = P1; P2f = P1;
bloc = 500;
for d = 1:bloc:nz
    nb = min(bloc, nz - d + 1);
    s1 = double(h5read(fichier_nwb, ds, [1 1 d], [marge_lue sz(2) nb]));                 % début dim1
    e1 = double(h5read(fichier_nwb, ds, [sz(1) - marge_lue + 1 1 d], [marge_lue sz(2) nb]));
    s2 = double(h5read(fichier_nwb, ds, [1 1 d], [sz(1) marge_lue nb]));                 % début dim2
    e2 = double(h5read(fichier_nwb, ds, [1 sz(2) - marge_lue + 1 d], [sz(1) marge_lue nb]));
    P1(:, d:d + nb - 1)  = squeeze(mean(s1, 2));
    P1f(:, d:d + nb - 1) = flipud(squeeze(mean(e1, 2)));          % ligne 1 = bord
    P2(:, d:d + nb - 1)  = squeeze(mean(s2, 1));
    P2f(:, d:d + nb - 1) = flipud(squeeze(mean(e2, 1)));
end
n1 = bande(P1, seuil_rel); n1f = bande(P1f, seuil_rel); n2 = bande(P2, seuil_rel); n2f = bande(P2f, seuil_rel);
% passage au repère suite2p : on applique la même transformation à une
% image test dont chaque bord porte une étiquette
etiq = zeros(sz(1), sz(2)); etiq(1, :) = 1; etiq(end, :) = 2; etiq(:, 1) = 3; etiq(:, end) = 4;
etiq(1, 1) = 0; etiq(1, end) = 0; etiq(end, 1) = 0; etiq(end, end) = 0;
T = transfos{ib}(etiq);
bords = {n1, n1f, n2, n2f};
lab = @(v) mode(v(v > 0));
B.haut = bords{lab(T(1, :))}; B.bas = bords{lab(T(end, :))};
B.gauche = bords{lab(T(:, 1))}; B.droite = bords{lab(T(:, end))};
B.transfo = ib; B.r_orientation = r_best; B.vide = vide; B.marge_lue = marge_lue;
save(sortie_mat, '-struct', 'B');
fprintf('bande max (px) : haut %d, bas %d, gauche %d, droite %d ; images avec une bande : %.1f %%\n', ...
    max(B.haut), max(B.bas), max(B.gauche), max(B.droite), ...
    100 * mean(B.haut > 0 | B.bas > 0 | B.gauche > 0 | B.droite > 0));
end

function n = bande(P, seuil_rel)
% P : lignes (1 = bord) x images ; nombre de lignes sombres consécutives depuis le bord
R = P ./ median(P, 2);
vide = R < seuil_rel;
nz = size(P, 2); n = zeros(1, nz);
for j = 1:nz
    k = find(~vide(:, j), 1);
    if isempty(k), n(j) = size(P, 1); else, n(j) = k - 1; end
end
end
