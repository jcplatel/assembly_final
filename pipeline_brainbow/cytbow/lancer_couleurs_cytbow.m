function R = lancer_couleurs_cytbow(seuil_champ, K_fixe, n_coeurs, exclus)
%LANCER_COULEURS_CYTBOW  Couleurs transférées + étapes 2-3 (clonal, réglages
%   A108) pour les sessions cytbow avec assemblées et sans image Brainbow.
%   1) sessions : reports\cytbow_assemblees_par_session.csv, >= 100 iscell,
%      au moins une assemblée (K5 ou K10), animaux exclus retirés
%      (défaut : 444112 et 444118, hétérozygotes)
%   2) référence : parmi les sessions colorées du même animal et du même
%      plan (E:\Data\Aurelie\data, lecture seule), celle dont le calcium.tif
%      ressemble le plus à la meanImg de la session (corr_champ) ; session
%      écartée si corr_champ < seuil_champ
%   3) transferer_couleurs -> ...\cytbow\donnees\<session>\couleurs\
%   4) étapes 2 (K fixe, défaut 10) et 3 (clonal, réglages A108) dans
%      ...\resultats_A108_K5_10\analyses\K<K>_couleurs_transferees
%   R -> reports\cytbow_couleurs_transferees.csv. 30 nov. 2026.
if nargin < 1 || isempty(seuil_champ), seuil_champ = 0.5; end
if nargin < 2 || isempty(K_fixe), K_fixe = 10; end
if nargin < 3 || isempty(n_coeurs), n_coeurs = 10; end
if nargin < 4, exclus = {'444112', '444118'}; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici)));
addpath(fullfile(fileparts(fileparts(ici)), 'color_maxwellV2'));
racine = 'E:\Data\Aurelie\analysis\Final\assembly\cytbow';
rapport = 'D:\claude\brainbow project\reports';
PathSave = fullfile(racine, 'resultats_A108_K5_10');

%% 1. sessions
A = readtable(fullfile(rapport, 'cytbow_assemblees_par_session.csv'), 'TextType', 'char', ...
    'Delimiter', ',', 'VariableNamingRule', 'preserve');
A.id_animal = cellstr(string(A.id_animal)); A.id_session = cellstr(string(A.id_session));
A = A(A.n_iscell >= 100 & (A.asm_K5 > 0 | A.asm_K10 > 0) & ~ismember(A.id_animal, exclus), :);
n = height(A);
nom = strcat(A.id_animal, '_', A.id_session, '_', A.id_champ);
dossier = fullfile(racine, 'donnees', nom);
fprintf('%d sessions à colorer\n', n);

%% 2-3. référence et transfert (en parallèle)
p = gcp('nocreate');
if ~isempty(p) && p.NumWorkers ~= n_coeurs, delete(p); p = []; end
if isempty(p), parpool('Processes', n_coeurs); end
ref = repmat({''}, n, 1); corr_champ = nan(n, 1); corr_ca = nan(n, 1); pct_col = nan(n, 1);
n_cand = zeros(n, 1); statut = repmat({''}, n, 1);
an = A.id_animal; ch = A.id_champ;
parfor i = 1:n
    try
        C = candidats(an{i}, ch{i});
        n_cand(i) = numel(C);
        if isempty(C), statut{i} = 'pas de session colorée du même plan'; continue, end
        O = lire_suite2p(dossier{i}, {'ops'}); mi = double(O.ops.meanImg);
        r = nan(numel(C), 1);
        for c = 1:numel(C)
            ca0 = double(imread(fullfile(C{c}, 'calcium.tif'))); if ndims(ca0) == 3, ca0 = sum(ca0, 3); end
            r(c) = corr_champ_images(mi, ca0);
        end
        [corr_champ(i), m] = max(r);
        ref{i} = C{m};
        if corr_champ(i) < seuil_champ
            statut{i} = sprintf('champ différent (corr %.2f < %.2f)', corr_champ(i), seuil_champ); continue
        end
        src = strtrim(fileread(fullfile(dossier{i}, 'source_suite2p.txt')));
        I = transferer_couleurs(src, ref{i}, fullfile(dossier{i}, 'couleurs'));
        corr_ca(i) = I.corr_calcium_apres; pct_col(i) = I.pct_colorees;
        statut{i} = 'ok';
    catch e
        statut{i} = ['ERREUR ' e.message];
    end
    fprintf('%s : %s\n', nom{i}, statut{i});
end
R = table(A.id_animal, A.id_session, A.id_champ, A.id_condition, A.asm_K5, A.asm_K10, n_cand, ref, ...
    round(corr_champ, 3), round(corr_ca, 3), round(pct_col), statut, 'VariableNames', ...
    {'id_animal', 'id_session', 'id_champ', 'id_condition', 'asm_K5', 'asm_K10', 'n_references', ...
    'reference', 'corr_champ', 'corr_calcium_apres', 'pct_colorees', 'statut'});
writetable(R, fullfile(rapport, 'cytbow_couleurs_transferees.csv'));
ok = strcmp(statut, 'ok');
fprintf('couleurs : %d/%d sessions\n', sum(ok), n);
if ~any(ok), return, end

%% 4. étapes 2 et 3 (réglages A108, K fixe)
S = table(double(ok), A.id_animal, A.id_champ, A.id_session, A.id_condition, ...
    fullfile(dossier, 'data_recording.mat'), strcat(dossier, filesep), ...
    fullfile(dossier, 'couleurs', 'colorcell_MaxwellAuto.mat'), nan(n, 1), ...
    'VariableNames', {'inclure', 'id_animal', 'id_champ', 'id_session', 'id_condition', ...
    'fichier_data', 'dossier_suite2p', 'fichier_colorcell', 'um_par_px'});
cfg = config_brainbow();
cfg.PathSave = PathSave;
cfg.fichier_sessions = fullfile(PathSave, 'sessions_cytbow_couleurs.xlsx');
writetable(S, cfg.fichier_sessions);
cfg.conditions = {};
cfg.analyse = sprintf('K%d_couleurs_transferees', K_fixe);
cfg.version_assemblees = 'v1';
ref108 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
d = dir(fullfile(ref108, '*', 'pretraitement.mat'));
o = load(fullfile(d(1).folder, d(1).name), 'opts_utilisees');
cfg.pre = o.opts_utilisees;
cfg.asm.seuil_clusters = 'rang'; cfg.asm.percentile_seuil = 90;
cfg.liste_K = [5 10];
cfg.choixK.K_fixe = K_fixe;
cfg.faire_etape1 = false; cfg.faire_etape2 = true; cfg.faire_etape3 = true;
cfg.faire_etape3b = false; cfg.faire_etape4 = false; cfg.faire_etape5 = false;
cfg.faire_figures = false; cfg.executer_scripts_anciens = false;
main_brainbow(cfg);
end


function C = candidats(animal, champ)
% sessions colorées (Brainbow + colorcell_MaxwellAuto) du même animal et du même plan
l = dir(fullfile('E:\Data\Aurelie\data', '*', animal, ['*_' champ]));
l = l([l.isdir] & ~cellfun(@isempty, regexp({l.name}, '^\d{6}_plane\d$', 'once')));
C = {};
for k = 1:numel(l)
    d = fullfile(l(k).folder, l(k).name);
    if all(cellfun(@(f) isfile(fullfile(d, f)), {'colorcell_MaxwellAuto.mat', 'red.tif', 'green.tif', ...
            'blue.tif', 'red890.tif', 'calcium.tif'}))
        C{end+1} = d; %#ok<AGROW>
    end
end
end

function r = corr_champ_images(a, b)
% même calcul que transferer_couleurs (passe-haut, centre 60 %, normxcorr2)
a = a - imgaussfilt(a, 15); a = a / std(a(:));
b = b - imgaussfilt(b, 15); b = b / std(b(:));
if ~isequal(size(a), size(b)), b = imresize(b, size(a)); end
[ny, nx] = size(a);
y = round(0.2 * ny) + (1:round(0.6 * ny)); x = round(0.2 * nx) + (1:round(0.6 * nx));
c = normxcorr2(a(y, x), b);
r = max(c(:));
end
