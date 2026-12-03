function T = tester_fusion_badframes(gaps_s, seuil_saut, sessions)
%TESTER_FUSION_BADFRAMES  Règle 'mad' k = 4, puis fusion des plages de bad
%   frames séparées de moins de gap secondes (le trou est marqué aussi).
%   Repère indépendant : trame « artefact F » = au moins seuil_saut (défaut
%   2 %) des cellules dont F saute de plus de 4 sigma (|F - movmedian(F,5)|).
%   Pour chaque gap : % de trames marquées, % des trames artefact F
%   marquées (sensibilité), trames artefact F restantes par minute.
%   Comparé aussi à la règle 'rms' (avant). Lecture seule. 3 déc. 2026.
if nargin < 1 || isempty(gaps_s), gaps_s = [0 1 2 3 5]; end
if nargin < 2 || isempty(seuil_saut), seuil_saut = 0.02; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(fileparts(ici))));
racine = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6\';
if nargin < 3 || isempty(sessions)
    d = dir([racine 'analyses\consensus_K8-14\*_sans_indice']); sessions = {d.name};
end
cfg = config_brainbow();
q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p'}, q.VariableNames), 'char');
S = readtable(cfg.fichier_sessions, q);
cle = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
L = {};
for s = 1:numel(sessions)
    i = find(strcmp(cle, sessions{s}), 1);
    chemin = [regexprep(S.dossier_suite2p{i}, '[\\/]+$', '') filesep];
    O = lire_suite2p(chemin, {'ops'});
    if ~isfield(O, 'ops') || ~isfield(O.ops, 'corrXY'), continue, end
    c = double(O.ops.corrXY(:)');
    R = load(S.fichier_data{i}, 'data_recording'); F = double(R.data_recording.F);
    fs = R.data_recording.sampling_rate;
    if numel(c) ~= size(F, 2), continue, end
    sc = 1.4826 * mad(diff(F, 1, 2), 1, 2) / sqrt(2);
    art = mean(abs(F - movmedian(F, 5, 2)) ./ sc > 4, 1) >= seuil_saut;
    dev = c - movmedian(c, 300);
    sA = sqrt(mean(dev(dev < 0).^2)); sM = 1.4826 * mad(dev, 1);
    bA = conv(double(dev < -3 * sA), [1 1 1], 'same') > 0;
    b0 = conv(double(dev < -4 * sM), [1 1 1], 'same') > 0;
    regles = [{'avant_rms'}, arrayfun(@(g) sprintf('mad_k4_fusion_%gs', g), gaps_s, 'UniformOutput', false)];
    masques = [{bA}, arrayfun(@(g) fusionner(b0, round(g * fs)), gaps_s, 'UniformOutput', false)];
    duree = numel(c) / fs / 60;
    for r = 1:numel(regles)
        b = masques{r};
        L(end+1, :) = {sessions{s}, regles{r}, 100 * mean(b), 100 * sum(b & art) / max(1, sum(art)), ...
            sum(art & ~b) / duree, sum(art) / duree}; %#ok<AGROW>
    end
    fprintf('%s fait\n', sessions{s});
end
T = cell2table(L, 'VariableNames', {'session', 'regle', 'pct_trames', 'sensibilite_pct', ...
    'artefacts_restants_min', 'artefacts_total_min'});
end

function b = fusionner(b, g)
% marque les trous de moins de g trames entre deux plages
if g < 1, return, end
d = diff([0 b 0]); a = find(d == 1); e = find(d == -1) - 1;
for k = 1:numel(a) - 1
    if a(k + 1) - e(k) - 1 < g, b(e(k) + 1:a(k + 1) - 1) = true; end
end
end
