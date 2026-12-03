function o = cq_options()
%CQ_OPTIONS  Réglages et seuils du contrôle qualité (25 nov. 2026).
%   Les seuils sont des PROPOSITIONS à valider par l'utilisateur. Aucun ne
%   dépend d'un résultat clonal (assemblées biaisées, p, ...).
racine = 'E:\Data\Aurelie\analysis\Final\';
o.fichier_sessions = [racine 'assembly\nocues\sessions_brainbow.xlsx'];
o.sortie           = [racine 'controle_qualite'];
% résultats CASCADE déjà calculés (étape 1) : lus, jamais recalculés
o.dossiers_cascade = {[racine 'assembly\nocues\resultats_cascade75_mpd6'], ...
                      [racine 'assembly\cues\resultats_cascade75_mpd6_K8_14']};
o.version    = '2026.11.25b';      % changer pour recalculer toutes les sessions
o.um_defaut  = 705 / 512;
o.n_workers  = 4;
o.rayon_px   = 4;                  % appariement des cellules entre sessions (px, ~5,5 µm)
o.n_tirages  = 2000;               % tirages du test des proportions de couleurs

% Activité et SCE : même détection pour TOUTES les sessions (findpeaks, car
% CASCADE n'existe pas pour les sessions exclues), règle SCE de référence
o.pre = struct('MinPeakDistancesce', 6, 'MinPeakDistance', 2, 'threshold_peak', 3.09, ...
    'synchronous_frames', 1, 'sce_n_cells_threshold', 14, 'sce_minimum', 5, 'sce_regle', 'fdr', ...
    'sce_percentile', 95, 'sce_fdr', 0.2, 'sce_decalage_fdr_s', Inf, 'SG_window', 7);

% Drapeaux : {mesure, famille, sens ('<' ou '>'), seuil orange, seuil rouge}
o.seuils = {
 % masques suite2p
 'n_cellules',         'masques',  '<', 100,  50
 'diam_um',            'masques',  '<', 10,   8
 'diam_um',            'masques',  '>', 17,   20
 'pct_gros',           'masques',  '>', 4,    8
 'pct_allonges',       'masques',  '>', 10,   20
 'pct_doublons',       'masques',  '>', 3,    15     % 26 nov. : rouge 8 -> 15 (doublons retirés par le pipeline, r >= 0,7)
 'contraste_masque',   'masques',  '<', 1.07, 1.04
 'corr_F_fall',        'masques',  '<', 0.95, 0.80
 % activité
 'pct_cell_grands',    'activite', '<', 50,   25
 'bruit_nu',           'activite', '>', 4,    6
 'pct_bad',            'activite', '>', 5,    15
 'saut_F_pct',         'activite', '>', 15,   30
 'derive_F_pct',       'activite', '>', 25,   50
 'repos_min',          'activite', '<', 8,    4
 % SCE
 'n_SCE',              'SCE',      '<', 30,   10
 'SCE_min',            'SCE',      '<', 2,    0.7
 'part_SCE_hasard',    'SCE',      '>', 0.25, 0.4
 % images Brainbow
 'decal_gcamp_px',     'images',   '>', 1,    3
 'decal_canal_px',     'images',   '>', 1.9,  Inf     % jamais rouge : gains de contraste de 3-6 % seulement
 'snr_R',              'images',   '<', 4,    3
 'snr_V',              'images',   '<', 4,    3
 'snr_B',              'images',   '<', 4,    3
 'satur_max_pct',      'images',   '>', 0.5,  2
 % couleurs
 'pct_colorees',       'couleurs', '<', 45,   30
 'n_colorees',         'couleurs', '<', 80,   40
 'min_couleur_pct',    'couleurs', '<', 1.5,  0.5
 'max_couleur_pct',    'couleurs', '>', 50,   60
 'exces_plan',         'couleurs', '>', 8,    15
 'exces_animal',       'couleurs', '>', 12,   20
 'exces_global',       'couleurs', '>', 25,   35
 'accord_couleur_pct', 'couleurs', '<', 70,   50
 % course
 'pct_course',         'course',   '<', 10,   2
 'n_courses',          'course',   '<', 10,   5
 };
end
