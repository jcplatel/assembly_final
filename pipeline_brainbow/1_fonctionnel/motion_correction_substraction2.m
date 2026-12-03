function [Tr1b, bad_frames] = motion_correction_substraction2(Tr1b, path, speed, regle_ancienne, k, fusion_trames) %#ok<INUSL>
% Version 2 de motion_correction_substraction.
% Les trames où le recalage suite2p est mauvais (chute de ops.corrXY par
% rapport à sa tendance locale) sont repérées puis remplacées par
% interpolation linéaire.
% Changements :
%  - seuil à -3 écarts-types VRAIS. Avant, std() était calculé sur les seules
%    déviations négatives : pour un bruit gaussien, cela vaut 0,6 sigma, donc
%    le seuil était à -1,8 sigma (~3,6 % des trames, ~10 % après
%    élargissement à +/- 1 trame, interpolées et retirées du repos).
%    Ici sigma = racine de la moyenne des carrés des déviations négatives,
%    ce qui vaut bien sigma pour une demi-gaussienne.
%  - vérifie que corrXY a autant de trames que Tr1b (sinon : pas de correction)
%  - les lignes « bad frames sans mouvement » sont retirées : elles ne
%    servaient pas, et speed' pouvait créer une matrice Nz x Nz
% speed n'est plus utilisée (gardée pour ne pas changer l'appel).
% regle_ancienne = true (facultatif) : ancien seuil (std des seules déviations
% négatives, soit ~ -1,8 vrais sigma ; sert à retrouver_ancien).
% 3 déc. 2026 (demandé par l'utilisateur) : regle_ancienne peut aussi être
% un nom de règle :
%   'rms' (= false)  sigma = RMS des écarts négatifs, seuil -3 sigma
%   'mad'            sigma = 1,4826 MAD de l'écart (robuste : n'est pas
%                    gonflé par les artefacts), seuil -k sigma (k : 5e
%                    argument, défaut 4). Voir ANALYSIS_LOG du 3 déc. 2026 :
%                    la règle 'rms' allait de -3 à -19,5 sigma robustes selon
%                    les sessions, laxiste là où il y a le plus d'artefacts.
% fusion_trames (6e argument, facultatif, défaut 0) : les trous de moins de
% fusion_trames trames entre deux plages de bad frames sont marqués aussi
% (corrXY oscille autour du seuil au bord des épisodes de mouvement).

if nargin < 4 || isempty(regle_ancienne), regle_ancienne = false; end
if nargin < 5 || isempty(k), k = []; end
if nargin < 6 || isempty(fusion_trames), fusion_trames = 0; end
regle = 'rms';
if ischar(regle_ancienne) || isstring(regle_ancienne)
    regle = char(regle_ancienne); regle_ancienne = false;
end

bad_frames = [];
Nz = size(Tr1b, 2);

if ~suite2p_dispo(path)        % ni Fall.mat ni .npy suite2p
    return
end
S = lire_suite2p(path, {'ops'});   % Fall.mat, sinon ops.npy (26 nov.)
if ~isfield(S, 'ops') || ~isfield(S.ops, 'corrXY')
    return
end
corrXY = double(S.ops.corrXY(:)');
if numel(corrXY) ~= Nz
    warning('corrXY (%d trames) et F (%d trames) n''ont pas la même longueur : pas de correction de mouvement.', ...
        numel(corrXY), Nz);
    return
end

% Approche robuste : déviation par rapport à la tendance locale
rolling_median = movmedian(corrXY, 300);
deviation = corrXY - rolling_median;

% Bad frames = celles qui dévient fortement vers le bas
if regle_ancienne
    sigma_dev = std(deviation(deviation < 0)); k_reel = 3;
elseif strcmp(regle, 'mad')
    sigma_dev = 1.4826 * mad(deviation, 1);
    if isempty(k), k_reel = 4; else, k_reel = k; end
elseif strcmp(regle, 'rms')
    sigma_dev = sqrt(mean(deviation(deviation < 0).^2));
    if isempty(k), k_reel = 3; else, k_reel = k; end
else
    error('motion_correction_substraction2 : règle ''%s'' inconnue (''rms'' ou ''mad'').', regle);
end
seuil_bad = -k_reel * sigma_dev;
bad_frames = deviation < seuil_bad;
bad_frames = conv(double(bad_frames), [1 1 1], 'same') > 0;   % trames voisines aussi
if fusion_trames >= 1                                           % trous courts comblés
    d = diff([0 bad_frames 0]); a = find(d == 1); e = find(d == -1) - 1;
    for j = 1:numel(a) - 1
        if a(j + 1) - e(j) - 1 < fusion_trames, bad_frames(e(j) + 1:a(j + 1) - 1) = true; end
    end
end

% Interpolation linéaire à la place des bad frames
Tr1b_clean = Tr1b;
Tr1b_clean(:, bad_frames) = NaN;
Tr1b = fillmissing(Tr1b_clean, 'linear', 2, 'EndValues', 'nearest');
end
