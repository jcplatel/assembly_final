function calibrer_sessions_v4(sessions, blocs_s, groupes, lambda)
%CALIBRER_SESSIONS_V4  Discrétisation CASCADE calibrée (« inférence V2 »,
%   cascade_discrets_calibres, mode 'taux') sur des sessions d'A108 avec la
%   F0 v4, et validation croisée en blocs alternés (1er déc. 2026, demandé
%   par l'utilisateur). Pipeline inchangé.
%
%   ΔF/F v4 = (F - F0v4) / F0v4, F = Fzero·(1 + DFF0) d'A108 (repris de
%   comparaison_detection_f0 s'il existe : mêmes caches CASCADE réels).
%   Modèle GC8_EXC_10Hz_smoothing75ms_high_noise, sans rééchantillonnage ;
%   repos = WinRest d'A108 ; lambda = 0,05 faux événement / min (défaut).
%   Validation croisée : blocs de blocs_s (défaut 150 s) en groupes (défaut 4).
%   Les ROI vidées par A108 (doublons, tailles) et 444119 220923 p0 c277
%   (décision de l'utilisateur) sont retirées des résumés.
%   Sorties : nocues\calibrage_v4\<session>\ (caches reel et inverse,
%   calibrage.mat), resume_sessions.csv, resume_groupes.csv.
if nargin < 2 || isempty(blocs_s), blocs_s = 150; end
if nargin < 3 || isempty(groupes), groupes = 4; end
if nargin < 4 || isempty(lambda), lambda = 0.05; end
racine_A108 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
comp = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\comparaison_detection_f0';
sortie = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\calibrage_v4';
modele = 'GC8_EXC_10Hz_smoothing75ms_high_noise';
ici = fileparts(mfilename('fullpath'));
addpath(ici, fullfile(ici, '..', '..', '1_fonctionnel'));
exclues_utilisateur = {'444119_220923_plane0_sans_indice', 277};

RS = table(); RG = table();
for s = 1:numel(sessions)
    ses = sessions{s};
    dos = fullfile(sortie, ses);
    fc = fullfile(dos, 'calibrage.mat');
    P = load(fullfile(racine_A108, ses, 'pretraitement.mat'), 'DFF0', 'Fzero', 'Raster', 'WinRest', 'sampling_rate');
    fs = P.sampling_rate; [nc, nz] = size(P.DFF0);
    repos = false(1, nz); repos(P.WinRest) = true;
    if isfile(fc)
        load(fc, 'info', 'n_pa', 'exclues');
        fprintf('%s : déjà calibrée\n', ses);
    else
        t0 = tic;
        fd = fullfile(comp, ses, 'f0_v4', 'detections.mat');
        if isfile(fd)
            D = load(fd, 'DFF', 'videes'); DFF = D.DFF; videes = D.videes;
            for f = {['cascade_' modele '.mat'], ['cascade_discrets_' modele '.mat']}
                src = fullfile(comp, ses, 'f0_v4', f{1}); dst = fullfile(dos, 'reel', f{1});
                if ~isfolder(fileparts(dst)), mkdir(fileparts(dst)); end
                if isfile(src) && ~isfile(dst), copyfile(src, dst); end
            end
        else
            F = double(P.Fzero) .* (1 + double(P.DFF0));
            F0 = baseline_repos_iteratif(F, repos, fs);
            DFF = single((F - F0) ./ F0);
            videes = [];          % calculées plus bas, après CASCADE
        end
        o = struct('modele', modele, 'hz', [], 'dossier', dos, 'repos', repos, 'mode', 'taux', ...
            'lambda', lambda, 'vc_blocs_s', blocs_s, 'vc_groupes', groupes);
        [n_pa, info] = cascade_discrets_calibres(DFF, fs, o);
        if isempty(videes)
            C = load(fullfile(dos, 'reel', ['cascade_discrets_' modele '.mat']), 'n_pa');
            videes = find(~any(P.Raster > 0, 2) & any(double(C.n_pa(:, repos)) > 0, 2));
        end
        exclues = videes(:)';
        k = strcmp(exclues_utilisateur(:, 1), ses);
        if any(k), exclues = union(exclues, [exclues_utilisateur{k, 2}]); end
        n_pa = single(n_pa); %#ok<NASGU>
        save(fc, 'info', 'n_pa', 'exclues', '-v7.3');
        fprintf('%s : %.0f s\n', ses, toc(t0));
    end
    garde = setdiff(1:nc, exclues);
    min_repos = sum(repos) / fs / 60;
    brut = sum(P.Raster(garde, :) > 0, 2) / min_repos;           % PA discrets A108 (F0 A108)
    nouv = sum(double(n_pa(garde, :) > 0) .* repos, 2) / min_repos;
    vf = info.vc_faux_par_min(:); vr = info.vc_faux_sur_vrais(:);
    RS = [RS; table({erase(ses, '_sans_indice')}, numel(garde), median(info.bruit(garde)), ...
        median(info.seuil_masse(garde(isfinite(info.seuil_masse(garde))))), sum(~isfinite(info.seuil_masse(garde))), ...
        median(brut), median(nouv), mean(vf), std(vf), min(vf), max(vf), mean(vr), ...
        'VariableNames', {'session', 'cellules', 'bruit_med', 'seuil_masse_med', 'cellules_sans_seuil', ...
        'images_PA_min_A108', 'images_PA_min_V2', 'vc_faux_min_moy', 'vc_faux_min_sd', 'vc_faux_min_min', ...
        'vc_faux_min_max', 'vc_faux_sur_vrais_moy'})]; %#ok<AGROW>
    RG = [RG; table(repmat({erase(ses, '_sans_indice')}, numel(vf), 1), (1:numel(vf))', vf, vr, info.vc_comptes(:, 3), ...
        'VariableNames', {'session', 'groupe', 'faux_par_min', 'faux_sur_vrais', 'minutes_repos'})]; %#ok<AGROW>
end
writetable(RS, fullfile(sortie, 'resume_sessions.csv'));
writetable(RG, fullfile(sortie, 'resume_groupes.csv'));
disp(RS);
fprintf('toutes sessions et groupes : faux/min moyenne %.3f, sd %.3f, min %.3f, max %.3f (objectif %.2f) ; faux/vrais %.1f %%\n', ...
    mean(RG.faux_par_min), std(RG.faux_par_min), min(RG.faux_par_min), max(RG.faux_par_min), lambda, 100 * mean(RG.faux_sur_vrais));
end
