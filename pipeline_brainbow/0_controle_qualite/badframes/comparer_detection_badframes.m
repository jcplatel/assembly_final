function [T, D] = comparer_detection_badframes(k, sessions)
%COMPARER_DETECTION_BADFRAMES  Détection des bad frames sur ops.corrXY :
%   règle actuelle contre des variantes à bruit robuste (MAD).
%     A  actuel   : écart à movmedian(300) ; sigma = RMS des écarts négatifs
%     B  global   : pas de tendance ; sigma = 1,4826 MAD(corrXY) ; corrXY
%                   < médiane - k sigma (proposition de l'utilisateur)
%     C  MAD      : écart à movmedian(300) ; sigma = 1,4826 MAD(écart)
%     D  MAD diff : écart à movmedian(300) ; sigma = 1,4826 MAD(diff)/sqrt2
%   Toutes : seuil -k sigma, puis trames voisines (+/- 1) ajoutées.
%   Validation : score d'artefact par trame = médiane sur les cellules de
%   |F - movmedian(F, 5)| / sigma_cellule (un vrai artefact de mouvement fait
%   sauter beaucoup de cellules en même temps). F brut de data_recording.
%   sessions : noms 'animal_session_champ_condition' (défaut : les 32 d'A108).
%   Ne lit les données brutes qu'en lecture (ops, F). 3 déc. 2026.
if nargin < 1 || isempty(k), k = 3; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(fileparts(ici))));
racine = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6\';
if nargin < 2 || isempty(sessions)
    d = dir([racine 'analyses\consensus_K8-14\*_sans_indice']); sessions = {d.name};
end
cfg = config_brainbow();
q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p'}, q.VariableNames), 'char');
S = readtable(cfg.fichier_sessions, q);
cle = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
noms_m = {'A_actuel', 'B_global', 'C_MAD', 'D_MADdiff'};
L = {}; D = struct();
for s = 1:numel(sessions)
    i = find(strcmp(cle, sessions{s}), 1);
    if isempty(i), warning('%s absent de la table', sessions{s}); continue, end
    chemin = [regexprep(S.dossier_suite2p{i}, '[\\/]+$', '') filesep];
    O = lire_suite2p(chemin, {'ops'});
    if ~isfield(O, 'ops') || ~isfield(O.ops, 'corrXY')
        warning('%s : pas de corrXY (pas de bad frames dans le pipeline)', sessions{s}); continue
    end
    c = double(O.ops.corrXY(:)');
    R = load(S.fichier_data{i}, 'data_recording'); F = double(R.data_recording.F);
    if numel(c) ~= size(F, 2), warning('%s : longueurs différentes', sessions{s}); continue, end
    % score d'artefact
    sig = 1.4826 * mad(diff(F, 1, 2), 1, 2) / sqrt(2);
    z = median(abs(F - movmedian(F, 5, 2)) ./ sig, 1);
    % variantes
    dev = c - movmedian(c, 300);
    sA = sqrt(mean(dev(dev < 0).^2));
    sB = 1.4826 * mad(c, 1);
    sC = 1.4826 * mad(dev, 1);
    sD = 1.4826 * mad(diff(dev), 1) / sqrt(2);
    b = [dev < -k * sA; c < median(c) - k * sB; dev < -k * sC; dev < -k * sD];
    b = conv2(double(b), [1 1 1], 'same') > 0;
    zref = median(z(~any(b, 1)));
    for m = 1:4
        bm = b(m, :);
        dd = diff([0 bm 0]); Lr = find(dd == -1) - find(dd == 1);
        seul = bm & ~b(1, :);                 % trames en plus de la règle actuelle
        if m == 1, seul = b(1, :) & ~any(b(2:4, :), 1); end   % que l'actuelle
        L(end+1, :) = {sessions{s}, noms_m{m}, 100 * mean(bm), numel(Lr), max([Lr 0]), ...
            median(z(bm)) / zref, sum(seul), median(z(seul)) / zref, ...
            sum(bm & b(1, :)) / max(1, sum(bm | b(1, :)))}; %#ok<AGROW>
    end
    D.(matlab.lang.makeValidName(['s' sessions{s}])) = struct('c', c, 'dev', dev, 'b', b, 'z', z, ...
        'sig', [sA sB sC sD]);
    fprintf('%s fait\n', sessions{s});
end
T = cell2table(L, 'VariableNames', {'session', 'methode', 'pct_trames', 'n_plages', 'plage_max', ...
    'score_artefact', 'n_trames_propres', 'score_propres', 'jaccard_actuel'});
end
