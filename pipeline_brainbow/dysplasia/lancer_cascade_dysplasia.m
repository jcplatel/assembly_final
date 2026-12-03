function R = lancer_cascade_dysplasia(inventaire, sortie, ppt)
%LANCER_CASCADE_DYSPLASIA  (2 déc. 2026, demandé par l'utilisateur)
%   CASCADE « validé » (PA discrets bruts, transient_detection_cascade_discrets)
%   sur toutes les sessions gcamp du projet dysplasia, F0 v4
%   (baseline_repos_iteratif, tout le film = repos), cellules iscell, F brut.
%   Modèle GC8 le plus proche de la fréquence (choix de l'utilisateur), sans
%   rééchantillonnage : 7,5 Hz -> GC8_EXC_7.5Hz_smoothing200ms_high_noise ;
%   10 Hz -> GC8_EXC_10Hz_smoothing75ms_high_noise ; 30 Hz ->
%   GC8_EXC_30Hz_smoothing25ms_high_noise.
%   inventaire : csv de l'inventaire suite2p (fall_dossier, fs, ...).
%   sortie : un dossier par session (cache CASCADE, resultats.mat,
%   cellules.csv) + resume_sessions.csv. Une session déjà faite est sautée.
%   ppt : après chaque session, une diapo est ajoutée (diapo_session_cascade) ;
%   '' = pas de diapo.
if nargin < 1 || isempty(inventaire), inventaire = 'D:\claude\brainbow project\reports\inventaire_suite2p_dysplasia.csv'; end
if nargin < 2 || isempty(sortie), sortie = 'E:\Data\project dysplasia\analysis\cascade'; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '1_fonctionnel'), fullfile(ici, '..', '0_controle_qualite', 'baseline'));
if nargin < 3, ppt = 'E:\Data\project dysplasia\analysis\summary.pptx'; end
if ~isfolder(sortie), mkdir(sortie); end
I = readtable(inventaire, 'Delimiter', ';', 'TextType', 'string');
modeles = {7.5, 'GC8_EXC_7.5Hz_smoothing200ms_high_noise'; 10, 'GC8_EXC_10Hz_smoothing75ms_high_noise'; ...
           30, 'GC8_EXC_30Hz_smoothing25ms_high_noise'};
lignes = {};
for k = 1:height(I)
    id = sprintf('%s_%s_%s_%s_%s', I.groupe(k), I.lignee(k), string(I.animal(k)), I.date(k), I.tseries(k));
    if ismissing(I.fall_dossier(k)) || strlength(I.fall_dossier(k)) == 0 || isnan(I.fs(k))
        fprintf('%s : pas de Fall.mat lisible, sautée\n', id); continue
    end
    fs = I.fs(k);
    [~, im] = min(abs(log(fs ./ [modeles{:, 1}])));
    modele = modeles{im, 2};
    ds = fullfile(sortie, id); fr = fullfile(ds, 'resultats.mat');
    try
        if ~isfile(fr)
            t = tic;
            if ~isfolder(fullfile(ds, 'cache')), mkdir(fullfile(ds, 'cache')); end
            [F, ic] = charger_F_iscell(char(I.fall_dossier(k)));   % Fall.mat, sinon F.npy + iscell.npy
            garde = find(ic(:, 1) == 1); roi = garde - 1;
            F = double(F(garde, :));
            T = size(F, 2);
            F0 = baseline_repos_iteratif(F, true(1, T), fs);
            D = (F - F0) ./ F0;
            transient_detection_cascade_discrets(D, 1:T, [fullfile(ds, 'cache') filesep], fs, ...
                struct('cascade_modele', modele, 'cascade_graine', 1, 'cascade_processus', 24));
            C = load(fullfile(ds, 'cache', ['cascade_discrets_' modele '.mat']), 'n_pa');
            n_pa = double(C.n_pa);
            mins = T / fs / 60;
            bruit = 100 * median(abs(diff(D, 1, 2)), 2, 'omitnan') / sqrt(fs);
            a = n_pa > 0;
            ev_min = sum(diff([false(size(a, 1), 1), a], 1, 2) == 1, 2) / mins;
            pa_min = sum(n_pa, 2) / mins;
            n_pa = sparse(n_pa);
            info = struct('fall', char(I.fall_dossier(k)), 'fs', fs, 'modele', modele, 'n_images', T, ...
                'F0', 'baseline_repos_iteratif (tout = repos)', 'date_calcul', char(datetime('now')));
            save(fr, 'roi', 'bruit', 'ev_min', 'pa_min', 'n_pa', 'info', '-v7.3');
            writetable(table(roi, bruit, ev_min, pa_min), fullfile(ds, 'cellules.csv'));
            fprintf('%s : %d cellules, %s, %.1f min\n', id, numel(roi), modele, toc(t) / 60);
        end
        if ~isempty(ppt)
            diapo_session_cascade(ds, sprintf('%s %s %s  %s  %s', I.groupe(k), I.lignee(k), ...
                string(I.animal(k)), I.date(k), I.tseries(k)), ppt);
        end
        L = load(fr, 'roi', 'bruit', 'ev_min', 'pa_min', 'info');
        lignes(end + 1, :) = {char(I.groupe(k)), char(I.lignee(k)), char(string(I.animal(k))), char(I.date(k)), ...
            char(I.tseries(k)), L.info.fs, L.info.modele, L.info.n_images, numel(L.roi), median(L.bruit), ...
            median(L.ev_min), median(L.pa_min), mean(L.ev_min == 0) * 100}; %#ok<AGROW>
    catch e
        fprintf('%s : ERREUR %s\n', id, e.message);
    end
end
R = cell2table(lignes, 'VariableNames', {'groupe', 'lignee', 'animal', 'date', 'tseries', 'fs', 'modele', ...
    'n_images', 'n_iscell', 'bruit_median', 'ev_min_median', 'PA_min_median', 'pct_sans_PA'});
writetable(R, fullfile(sortie, 'resume_sessions.csv'), 'Delimiter', ';');
fprintf('%d sessions dans %s\n', height(R), fullfile(sortie, 'resume_sessions.csv'));
end
