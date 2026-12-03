function R = recaler_brainbow_sur_meanImg(session, nom_dossier)
%RECALER_BRAINBOW_SUR_MEANIMG  Couleurs refaites avec l'image moyenne suite2p
%   comme référence GCaMP, au lieu de calcium.tif (26 nov. 2026, demandé par
%   l'utilisateur pour 446178 18062025 plane0, où calcium.tif ne correspond
%   pas à l'image suite2p).
%   Crée <session>\<nom_dossier> (défaut 'brainbow_sur_meanImg') : copies de
%   Fall.mat, masques_corriges.mat, blue/red/red890/green.tif ; calcium.tif =
%   ops.meanImg (uint16, mêmes percentiles 1-99,9 que l'ancien calcium.tif).
%   Puis colorcell_maxwellauto(nouveau dossier, true). Rien d'existant n'est
%   modifié. R : comparaison ancien / nouveau (recalage, ajustement des
%   masques, proportions, accord des couleurs).
if nargin < 2, nom_dossier = 'brainbow_sur_meanImg'; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici))); addpath(fullfile(fileparts(fileparts(ici)), 'color_maxwellV2'));
s = [regexprep(char(session), '[\\/]+$', '') filesep];
nd = [s nom_dossier filesep];
deja = isfile([nd 'colorcell_MaxwellAuto.mat']);   % reprise : couleurs déjà faites
if isfolder(nd) && ~deja, error('%s existe déjà sans couleurs (rien n''est écrasé).', nd); end
if ~deja
mkdir(nd);
for c = {'Fall.mat', 'masques_corriges.mat', 'blue.tif', 'red.tif', 'red890.tif', 'green.tif'}
    if isfile([s c{1}]), copyfile([s c{1}], [nd c{1}]); end
end
A = load([s 'Fall.mat'], 'ops'); mi = double(A.ops.meanImg);
ca0 = double(imread([s 'calcium.tif'])); if ndims(ca0) == 3, ca0 = sum(ca0, 3); end
p0 = prctile(ca0(:), [1 99.9]); p1 = prctile(mi(:), [1 99.9]);
ca = (mi - p1(1)) / (p1(2) - p1(1)) * (p0(2) - p0(1)) + p0(1);
imwrite(uint16(max(0, min(65535, ca))), [nd 'calcium.tif']);
fid = fopen([nd 'LISEZMOI.txt'], 'w');
fprintf(fid, ['%s : calcium.tif = ops.meanImg de %sFall.mat (remis à l''échelle de l''ancien calcium.tif), ' ...
    'pour recaler le Brainbow directement sur l''image suite2p. Autres fichiers copiés de la session.\n'], datestr(now), s); %#ok<TNOW1,DATST>
fclose(fid);
end

% couleurs (nouveau) et mêmes étapes en mémoire pour l'ajustement (ancien / nouveau)
if deja, S = load([nd 'colorcell_MaxwellAuto.mat'], 'colorcell'); cc1 = S.colorcell; else, cc1 = colorcell_maxwellauto(nd, true); end
S = load([s 'colorcell_MaxwellAuto.mat'], 'colorcell'); cc0 = S.colorcell(:); cc1 = cc1(:);
R = table();
for v = 1:2
    if v == 1, d = s; nv = 'calcium.tif'; else, d = nd; nv = 'meanImg'; end
    [r, r8, g, b, c] = brainbow_image_read(d);
    In = brainbow_image_processing(d, r, r8, g, b, c);
    [ar, ag, ab, ~, ~, inf_] = image_alignment_multimodal(In);
    [ar, ag, ab] = ajuster_canaux_masques(ar, ag, ab, d);
    a = cq_ajustement_brainbow(d, {ar, ag, ab});
    if v == 1, cc = cc0; else, cc = cc1; end
    n = arrayfun(@(k) sum(cc == k), 1:8); col = sum(n(1:6));
    R = [R; table(string(nv), round(inf_.corr_calcium_apres, 3), round(inf_.corr_rouges_apres, 3), ...
        string(mat2str(round(inf_.decalage_1040_px, 1))), string(mat2str(round(inf_.decalage_890_px, 1))), ...
        round(a.contraste_med, 3), round(a.decal_med_px, 2), round(a.recouvr_med, 2), round(a.pct_colle, 1), ...
        round(100 * col / numel(cc)), string(mat2str(round(100 * n(1:6) / max(col, 1)))), ...
        'VariableNames', {'reference', 'corr_calcium', 'corr_rouges', 'dec_1040', 'dec_890', 'contraste', ...
        'decal_px', 'recouvr', 'pct_colle', 'pct_colorees', 'pct_R_V_B_RV_RB_VB'})]; %#ok<AGROW>
end
fprintf('cellules : ancien %d, nouveau %d ; même couleur (colorées des deux côtés) : %.0f %%\n', numel(cc0), numel(cc1), ...
    100 * mean(cc0(cc0 <= 6 & cc1 <= 6) == cc1(cc0 <= 6 & cc1 <= 6)));
disp(R)
end
