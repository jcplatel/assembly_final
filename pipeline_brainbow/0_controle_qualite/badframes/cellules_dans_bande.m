function T = cellules_dans_bande(fichier_bandes, dossier_suite2p, fichier_pretraitement, seuil_part)
%CELLULES_DANS_BANDE  Cellules (iscell, ordre du pipeline) dont un pixel du
%   masque tombe dans la bande sombre de bord (bandes_noires_nwb) sur au
%   moins seuil_part (défaut 0,01) des images hors bad frames.
%   3 déc. 2026, demandé par l'utilisateur (règle « ≥ 1 % du temps »).
if nargin < 4 || isempty(seuil_part), seuil_part = 0.01; end
B = load(fichier_bandes);
X = lire_suite2p(dossier_suite2p, {'stat', 'iscell', 'ops'});
P = load(fichier_pretraitement, 'bad_frames');
ok = ~logical(P.bad_frames(:)');
ic = find(X.iscell(:, 1) == 1);
Ly = double(X.ops.Ly); Lx = double(X.ops.Lx);
n = numel(ic); part = zeros(n, 1); ymin = part; ymax = part; xmin = part; xmax = part;
for k = 1:n
    st = X.stat{ic(k)};
    yp = double(st.ypix(:)); xp = double(st.xpix(:));     % 0-based
    ymin(k) = min(yp); ymax(k) = max(yp); xmin(k) = min(xp); xmax(k) = max(xp);
    dedans = B.haut > ymin(k) | B.bas > (Ly - 1 - ymax(k)) | B.gauche > xmin(k) | B.droite > (Lx - 1 - xmax(k));
    part(k) = mean(dedans(ok));
end
exclue = part >= seuil_part;
T = table((1:n)', ic - 1, ymin, ymax, xmin, xmax, part, exclue, ...
    'VariableNames', {'cellule', 'roi_suite2p', 'ymin', 'ymax', 'xmin', 'xmax', 'part_images_dans_bande', 'exclue'});
h = B.haut(ok);
fprintf('bande haut (hors bad frames) : 0 px %.1f %%, 1-2 px %.1f %%, 3-9 px %.1f %%, >= 10 px %.1f %% ; percentile 99,5 = %d px\n', ...
    100 * mean(h == 0), 100 * mean(h >= 1 & h <= 2), 100 * mean(h >= 3 & h <= 9), 100 * mean(h >= 10), round(prctile(h, 99.5)));
fprintf('%d cellules exclues sur %d : %s\n', sum(exclue), n, mat2str(find(exclue)'));
end
