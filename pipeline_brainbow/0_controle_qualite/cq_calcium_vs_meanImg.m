function T = cq_calcium_vs_meanImg(fichier_sortie)
%CQ_CALCIUM_VS_MEANIMG  Pour chaque session de la table : calcium.tif (image
%   GCaMP des acquisitions Brainbow, référence du recalage des couleurs)
%   est-il la même image que ops.meanImg de suite2p ? (26 nov. 2026 ; cas de
%   446178 18062025 p0 où ce n'était pas le cas). LECTURE SEULE.
%   corr : corrélation simple ; ncc : max de normxcorr2 sur les images
%   passe-haut (structure des cellules), centre de meanImg recherché dans
%   calcium.tif ; dx, dy : décalage au maximum.
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici))); addpath(fullfile(fileparts(fileparts(ici)), 'color_maxwellV2'));
o = cq_options();
q = detectImportOptions(o.fichier_sessions);
q = setvartype(q, {'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', 'dossier_suite2p', ...
    'fichier_colorcell'}, 'char');
S = readtable(o.fichier_sessions, q);
S.nom = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
n = height(S); corr_ = nan(n, 1); ncc = corr_; dx = corr_; dy = corr_; err = repmat({''}, n, 1);
hp = @(x) imgaussfilt(x, 1) - imgaussfilt(x, 10);
for k = 1:n
    try
        d = S.dossier_suite2p{k}; if ~any(d(end) == '\/'), d = [d filesep]; end
        A = load([d 'Fall.mat'], 'ops'); mi = double(A.ops.meanImg);
        ca = double(imread([d 'calcium.tif'])); if ndims(ca) == 3, ca = sum(ca, 3); end
        if ~isequal(size(ca), size(mi)), err{k} = sprintf('tailles %dx%d / %dx%d', size(ca), size(mi)); continue, end
        corr_(k) = corr2(ca, mi);
        b = round(size(mi) / 8); m = mi(b(1)+1:end-b(1), b(2)+1:end-b(2));
        C = normxcorr2(hp(m), hp(ca)); [ncc(k), i] = max(C(:)); [yy, xx] = ind2sub(size(C), i);
        dx(k) = xx - size(m, 2) - b(2); dy(k) = yy - size(m, 1) - b(1);
    catch e
        err{k} = e.message;
    end
end
T = table(S.nom, S.inclure, round(corr_, 3), round(ncc, 3), dx, dy, err, ...
    'VariableNames', {'nom', 'inclure', 'corr', 'ncc', 'dx', 'dy', 'erreur'});
writetable(T, fichier_sortie);
end
