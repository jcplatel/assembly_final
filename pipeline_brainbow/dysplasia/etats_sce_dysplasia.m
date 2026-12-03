function R = etats_sce_dysplasia(sortie, opt)
%ETATS_SCE_DYSPLASIA  (3 déc. 2026, demandé par l'utilisateur)
%   Hypothèse : chez les FCD, des enregistrements « de base » et d'autres
%   avec crises / beaucoup d'interictaux, même chez un animal. La fréquence
%   moyenne mélange ces états. Ici, par session (PA CASCADE de
%   lancer_cascade_dysplasia, cellules iscell) :
%   1) SCE : même règle que SCE_detection5 (règle 'fdr' 0,2, décalage
%      circulaire, 20 surrogates, minimum 5 cellules), MAIS sans le plafond
%      de 150 cellules (qui mettrait à zéro les grands événements
%      interictaux) et avec des fenêtres en secondes, car fs varie
%      (7,3 / 9,3-10,9 / 29,7 Hz) : co-activité sur opt.sync_s (0,2 s),
%      distance minimale entre SCE opt.mpd_s (0,6 s). Raster = débuts
%      d'événements CASCADE (comme ev_min).
%   2) Fenêtres de opt.fenetre_s (10 s) : taux de population
%      (ev/min/cellule), nombre de SCE, plus grand SCE (% cellules).
%   Sorties par session : etats_sce.mat ; mesures pour les figures
%   (variable v) : sce_min.mat (scalaire), sce_taille.mat (% cellules par
%   SCE), fen_taux.mat (taux de chaque fenêtre). Résumé : resume_sce.csv.
%   Une session déjà faite est sautée.
if nargin < 1 || isempty(sortie), sortie = 'E:\Data\project dysplasia\analysis\cascade'; end
d = struct('sync_s', 0.2, 'mpd_s', 0.6, 'fenetre_s', 10, 'fdr', 0.2, 'minimum', 5, 'n_null', 20);
if nargin < 2, opt = struct(); end
for f = fieldnames(d)', if ~isfield(opt, f{1}), opt.(f{1}) = d.(f{1}); end, end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '1_fonctionnel'), fullfile(ici, '..', 'utilitaires'));
T = readtable(fullfile(sortie, 'resume_sessions.csv'), 'Delimiter', ';', 'TextType', 'string');
T.animal = string(T.animal); n = height(T);
c = {'seuil_sce', 'pct_hasard', 'sce_min', 'sce_taille_med', 'sce_taille_p90', 'sce_grands_min', ...
     'fen_taux_med', 'fen_taux_p95', 'fen_cv', 'pct_fen_sce'};
for k = 1:numel(c), T.(c{k}) = nan(n, 1); end
for s = 1:n
    ds = fullfile(sortie, sprintf('%s_%s_%s_%s_%s', T.groupe(s), T.lignee(s), T.animal(s), T.date(s), T.tseries(s)));
    fe = fullfile(ds, 'etats_sce.mat');
    try
        if ~isfile(fe)
            t = tic;
            L = load(fullfile(ds, 'resultats.mat'), 'n_pa', 'info');
            fs = L.info.fs; a = full(L.n_pa) > 0; [nc, nt] = size(a);
            Ra = double(diff([false(nc, 1), a], 1, 2) == 1);           % débuts d'événements
            sf = max(1, round(opt.sync_s * fs) - 1); mpd = max(2, round(opt.mpd_s * fs));
            o = struct('synchronous_frames', sf, 'MinPeakDistancesce', mpd, ...
                'sce_n_cells_threshold', opt.minimum, 'max_cells_SCE', nc + 1);
            [seuils, N_obs, N_hasard] = courbe_SCE_hasard(Ra, true(1, nt), o, Inf, opt.n_null, 1);
            dernier = find(N_hasard > opt.fdr * N_obs, 1, 'last');
            if isempty(dernier), seuil = seuils(1); else, seuil = seuils(dernier) + 1; end
            i = find(seuils == seuil, 1); if isempty(i), n_hasard = 0; else, n_hasard = N_hasard(i); end
            MAct = activite_cosynchrone(Ra, sf);
            if numel(MAct) > mpd + 1 && max(MAct) > seuil
                [pks, TRace] = findpeaks(MAct, 'MinPeakHeight', seuil, 'MinPeakDistance', mpd);
            else
                pks = zeros(1, 0); TRace = zeros(1, 0);
            end
            taille = 100 * pks(:) / nc;                                   % % cellules recrutées
            % fenêtres
            lf = round(opt.fenetre_s * fs); nw = floor(nt / lf);
            debut_s = ((0:nw - 1)' * lf) / fs;
            taux = sum(reshape(sum(Ra(:, 1:nw * lf), 1), lf, nw), 1)' / nc / (lf / fs / 60);
            w = min(nw, floor((TRace(:) - 1) / lf) + 1); w = w(w >= 1);
            n_sce = accumarray(w, 1, [nw 1]);
            taille_max = accumarray(w, taille(1:numel(w)), [nw 1], @max, 0);
            fen = table(debut_s, taux, n_sce, taille_max);
            mins = nt / fs / 60;
            courbe = struct('seuils', seuils, 'N_obs', N_obs, 'N_hasard', N_hasard);
            save(fe, 'TRace', 'pks', 'taille', 'seuil', 'n_hasard', 'courbe', 'sf', 'mpd', 'fen', 'nc', 'mins', 'opt');
            v = numel(TRace) / mins; save(fullfile(ds, 'sce_min.mat'), 'v'); %#ok<NASGU>
            v = taille; save(fullfile(ds, 'sce_taille.mat'), 'v');
            v = taux; save(fullfile(ds, 'fen_taux.mat'), 'v');
            fprintf('%s : %d cellules, seuil %d, %d SCE (%.1f hasard), %.1f s\n', ds, nc, seuil, numel(TRace), n_hasard, toc(t));
        end
        E = load(fe);
        T.seuil_sce(s) = E.seuil; T.pct_hasard(s) = 100 * E.n_hasard / max(numel(E.TRace), 1);
        T.sce_min(s) = numel(E.TRace) / E.mins;
        if ~isempty(E.taille)
            T.sce_taille_med(s) = median(E.taille); T.sce_taille_p90(s) = prctile(E.taille, 90);
        end
        T.sce_grands_min(s) = sum(E.taille >= 20) / E.mins;
        x = E.fen.taux; T.fen_taux_med(s) = median(x); T.fen_taux_p95(s) = prctile(x, 95);
        T.fen_cv(s) = std(x) / max(mean(x), eps); T.pct_fen_sce(s) = 100 * mean(E.fen.n_sce > 0);
    catch e
        fprintf('%s : ERREUR %s\n', ds, e.message);
    end
end
R = T(:, [{'groupe', 'lignee', 'animal', 'date', 'tseries', 'fs', 'n_iscell'}, c]);
writetable(R, fullfile(sortie, 'resume_sce.csv'), 'Delimiter', ';');
fprintf('%d sessions dans %s\n', sum(isfinite(R.sce_min)), fullfile(sortie, 'resume_sce.csv'));
end
