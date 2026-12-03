function info = transferer_couleurs(source_cible, reference, sortie, refaire)
%TRANSFERER_COULEURS  Couleurs Brainbow d'une session sans image Brainbow, à
%   partir des images Brainbow d'une session colorée du même champ.
%   source_cible : dossier suite2p de la session à colorer (.npy ou Fall.mat,
%                  lecture seule) ; reference : dossier d'une session colorée
%                  (red/green/blue/red890.tif + calcium.tif, lecture seule) ;
%   sortie : dossier créé, avec
%     red/green/blue/red890.tif  copiés de la référence
%     calcium.tif                ops.meanImg de la cible, remis à l'échelle
%                                (percentiles 1-99,9) du calcium.tif de référence
%     source_suite2p.txt         -> source_cible (masques lus par lire_suite2p)
%   puis colorcell_maxwellauto(sortie, true) (recalage Brainbow -> meanImg
%   de la cible, comme recaler_brainbow_sur_meanImg). refaire = false (défaut) :
%   si colorcell_MaxwellAuto.mat existe déjà, il est relu.
%   info : corr_champ (meanImg cible / calcium.tif référence, filtrés passe-
%   haut, pic de normxcorr2), decal_champ_px, corr_calcium_apres, n_cellules,
%   pct_colorees, colorcell. 30 nov. 2026.
if nargin < 4, refaire = false; end
reference = regexprep(char(reference), '[\\/]+$', '');
sortie = regexprep(char(sortie), '[\\/]+$', '');
if ~isfolder(sortie), mkdir(sortie); end
fc = fullfile(sortie, 'colorcell_MaxwellAuto.mat');
if refaire && isfile(fc)
    delete(fc); delete(fullfile(sortie, 'couleurs_details_Auto.mat'));
end
fid = fopen(fullfile(sortie, 'source_suite2p.txt'), 'w'); fprintf(fid, '%s', char(source_cible)); fclose(fid);
for c = {'red.tif', 'green.tif', 'blue.tif', 'red890.tif'}
    copyfile(fullfile(reference, c{1}), fullfile(sortie, c{1}));
end
O = lire_suite2p(sortie, {'ops'});
mi = double(O.ops.meanImg);
ca0 = double(imread(fullfile(reference, 'calcium.tif'))); if ndims(ca0) == 3, ca0 = sum(ca0, 3); end
p0 = prctile(ca0(:), [1 99.9]); p1 = prctile(mi(:), [1 99.9]);
ca = (mi - p1(1)) / (p1(2) - p1(1)) * (p0(2) - p0(1)) + p0(1);
imwrite(uint16(max(0, min(65535, ca))), fullfile(sortie, 'calcium.tif'));
[info.corr_champ, info.decal_champ_px] = correlation_champ(mi, ca0);
fid = fopen(fullfile(sortie, 'LISEZMOI.txt'), 'w');
fprintf(fid, ['%s : couleurs transférées. Brainbow (red/green/blue/red890.tif) de %s ; calcium.tif = ops.meanImg de %s ' ...
    '(échelle du calcium.tif de la référence). corr_champ = %.3f, décalage [%d %d] px.\n'], ...
    datestr(now), reference, char(source_cible), info.corr_champ, info.decal_champ_px); %#ok<TNOW1,DATST>
fclose(fid);
if isfile(fc)
    S = load(fc, 'colorcell'); cc = S.colorcell;
    D = load(fullfile(sortie, 'couleurs_details_Auto.mat'), 'info_alignement');
else
    [cc, D] = colorcell_maxwellauto(sortie, true);
end
info.corr_calcium_apres = NaN;
if isfield(D.info_alignement, 'corr_calcium_apres'), info.corr_calcium_apres = D.info_alignement.corr_calcium_apres; end
cc = cc(:);
info.n_cellules = numel(cc);
info.pct_colorees = 100 * mean(cc <= 6);
info.colorcell = cc;
end


function [r, dec] = correlation_champ(a, b)
% même champ ? images passe-haut, centre de a (60 %) cherché dans b
a = passe_haut(a); b = passe_haut(b);
if ~isequal(size(a), size(b)), b = imresize(b, size(a)); end
[ny, nx] = size(a);
y = round(0.2 * ny) + (1:round(0.6 * ny)); x = round(0.2 * nx) + (1:round(0.6 * nx));
c = normxcorr2(a(y, x), b);
[r, k] = max(c(:));
[iy, ix] = ind2sub(size(c), k);
dec = [iy - (y(end)), ix - (x(end))];
end

function im = passe_haut(im)
im = double(im);
im = im - imgaussfilt(im, 15);
im = im / std(im(:));
end
