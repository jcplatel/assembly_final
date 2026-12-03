function [Raster, Acttmp2, th_detection, PromALL, WidthALL, info] = ...
    transient_detection_cascade_calibre(DFF0, WinRest, path, sampling_rate, opts)
%TRANSIENT_DETECTION_CASCADE_CALIBRE  (1er déc. 2026, demandée par l'utilisateur)
%   « Inférence V2 » : PA discrets de CASCADE gardés seulement dans les
%   événements dont la masse dépasse un seuil calibré sur la trace inversée
%   (cascade_discrets_calibres, mode 'taux'). Utilisée si
%   opts.detection = 'cascade_calibre'.
%   Raster(i, t) = 1 si au moins 1 PA gardé à l'image t, au repos seulement
%   (comme transient_detection_cascade_discrets).
%   opts : cascade_modele (défaut GC8_EXC_10Hz_smoothing75ms_high_noise),
%          cascade_processus (24), cascade_graine (1),
%          cascade_calibre_lambda (0,05 faux événement / min de repos),
%          cascade_calibre_voisins (30), cascade_calibre_blocs_s (150),
%          cascade_calibre_groupes (4) (validation croisée en blocs alternés),
%          cascade_calibre_masque_eleve_sigma, _masque_creux_sigma,
%          _marge_course_s [avant après], _seuil_min (vides = inactifs ; voir
%          cascade_discrets_calibres). cascade_calibre_voisins = 1 : seuil
%          propre à chaque cellule (aucune autre cellule n'intervient).
%   Pas de rééchantillonnage. Caches : <path>\calibre\reel et \inverse.
%   info : seuils, faux estimés, validation croisée (sortie de
%   cascade_discrets_calibres), PA bruts et gardés.
[NCell, Nz] = size(DFF0);
repos = false(1, Nz); repos(WinRest) = true;
o = struct('modele', lire(opts, 'cascade_modele', 'GC8_EXC_10Hz_smoothing75ms_high_noise'), ...
    'hz', [], 'dossier', fullfile(path, 'calibre'), 'repos', repos, ...
    'mode', lire(opts, 'cascade_calibre_mode', 'taux'), ...
    'masse_min', lire(opts, 'cascade_calibre_masse_min', 0.7), 'pic_min', lire(opts, 'cascade_calibre_pic_min', 0), ...
    'lambda', lire(opts, 'cascade_calibre_lambda', 0.05), ...
    'n_voisins', lire(opts, 'cascade_calibre_voisins', 30), ...
    'vc_blocs_s', lire(opts, 'cascade_calibre_blocs_s', 150), ...
    'vc_groupes', lire(opts, 'cascade_calibre_groupes', 4), ...
    'graine', lire(opts, 'cascade_graine', 1), 'processus', lire(opts, 'cascade_processus', 24), ...
    'masque_eleve_sigma', lire(opts, 'cascade_calibre_masque_eleve_sigma', []), ...
    'masque_creux_sigma', lire(opts, 'cascade_calibre_masque_creux_sigma', []), ...
    'marge_course_s', lire(opts, 'cascade_calibre_marge_course_s', []), ...
    'seuil_min', lire(opts, 'cascade_calibre_seuil_min', []));
[n_pa, info] = cascade_discrets_calibres(double(DFF0), sampling_rate, o);
Raster = double(n_pa > 0) .* repos;
Acttmp2 = cell(1, NCell); PromALL = cell(1, NCell); WidthALL = cell(1, NCell);
for i = 1:NCell
    l = find(Raster(i, :));
    Acttmp2{i} = l; PromALL{i} = n_pa(i, l); WidthALL{i} = ones(size(l));
end
th_detection = info.seuil_masse(:)';
min_repos = sum(repos) / sampling_rate / 60;
info.images_PA_par_min_repos = sum(Raster, 2) / max(eps, min_repos);
fprintf(['CASCADE calibré : seuil de masse médian %.2f ; validation croisée %.3f faux/min ' ...
    '(groupes %s) ; images avec PA / min de repos (médiane) %.1f\n'], median(info.seuil_masse(isfinite(info.seuil_masse))), ...
    sum(info.vc_comptes(:, 1)) / sum(info.vc_comptes(:, 3)), mat2str(info.vc_faux_par_min', 3), ...
    median(info.images_PA_par_min_repos));
end

function v = lire(s, champ, defaut)
if isfield(s, champ) && ~isempty(s.(champ)), v = s.(champ); else, v = defaut; end
end
