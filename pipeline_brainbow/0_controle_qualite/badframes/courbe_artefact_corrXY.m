function [C, bords] = courbe_artefact_corrXY(sessions, fichier_png)
%COURBE_ARTEFACT_CORRXY  Effet sur la fluorescence en fonction de la chute
%   de corrXY, pour choisir le seuil des bad frames sur des bases mesurées.
%   x = (corrXY - movmedian(corrXY, 300)) / sigma, sigma = 1,4826 MAD(écart)
%   y = part des cellules dont F saute de plus de 4 sigma_cellule à cette
%       trame (|F - movmedian(F, 5)|, sigma_cellule = MAD des différences)
%   Médiane par classe de x dans chaque session, puis médiane des sessions.
%   Lecture seule des données brutes (ops, F). 3 déc. 2026.
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(fileparts(ici))));
racine = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6\';
if nargin < 1 || isempty(sessions)
    d = dir([racine 'analyses\consensus_K8-14\*_sans_indice']); sessions = {d.name};
end
cfg = config_brainbow();
q = detectImportOptions(cfg.fichier_sessions);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p'}, q.VariableNames), 'char');
S = readtable(cfg.fichier_sessions, q);
cle = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
bords = [-Inf -12 -8 -6 -5 -4 -3 -2 -1 0 1 2 Inf];
nb = numel(bords) - 1;
C = nan(numel(sessions), nb); N = zeros(numel(sessions), nb); sA = nan(numel(sessions), 1);
for s = 1:numel(sessions)
    i = find(strcmp(cle, sessions{s}), 1);
    chemin = [regexprep(S.dossier_suite2p{i}, '[\\/]+$', '') filesep];
    O = lire_suite2p(chemin, {'ops'});
    if ~isfield(O, 'ops') || ~isfield(O.ops, 'corrXY'), continue, end
    c = double(O.ops.corrXY(:)');
    R = load(S.fichier_data{i}, 'data_recording'); F = double(R.data_recording.F);
    if numel(c) ~= size(F, 2), continue, end
    dev = c - movmedian(c, 300);
    sig = 1.4826 * mad(dev, 1);
    x = dev / sig;
    sA(s) = sqrt(mean(dev(dev < 0).^2)) / sig;   % sigma actuel en unités MAD
    sc = 1.4826 * mad(diff(F, 1, 2), 1, 2) / sqrt(2);
    y = mean(abs(F - movmedian(F, 5, 2)) ./ sc > 4, 1);
    cl = discretize(x, bords);
    for b = 1:nb
        N(s, b) = sum(cl == b);
        if N(s, b) >= 3, C(s, b) = median(y(cl == b)); end
    end
    fprintf('%s fait\n', sessions{s});
end
centres = {'<-12', '-12/-8', '-8/-6', '-6/-5', '-5/-4', '-4/-3', '-3/-2', '-2/-1', '-1/0', '0/1', '1/2', '>2'};
fprintf('\nseuil actuel (-3 sigma RMS négatif) en sigma MAD : médiane %.1f [%.1f %.1f]\n', ...
    -3 * median(sA, 'omitnan'), -3 * max(sA), -3 * min(sA));
fprintf('%-8s %8s %8s %12s\n', 'classe', 'sessions', 'trames', '%cell >4sig');
for b = 1:nb
    fprintf('%-8s %8d %8d %12.2f\n', centres{b}, sum(~isnan(C(:, b))), sum(N(:, b)), 100 * median(C(:, b), 'omitnan'));
end
if nargin >= 2 && ~isempty(fichier_png)
    fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100 100 900 500]); hold on
    plot(1:nb, 100 * C', '-', 'Color', [0.8 0.8 0.8]);
    plot(1:nb, 100 * median(C, 'omitnan'), 'k-o', 'LineWidth', 2);
    xline(find(bords == -3) - 0.5, 'r--', 'k = 3 (MAD)');
    xline(find(bords == -5) - 0.5, 'b--', 'k = 5');
    set(gca, 'XTick', 1:nb, 'XTickLabel', centres, 'YScale', 'log'); box off
    xlabel('écart de corrXY à sa médiane glissante (en sigma robuste)');
    ylabel('% de cellules dont F saute de > 4 \sigma');
    title('A108 : effet réel sur F selon la chute de corrXY (gris : sessions ; noir : médiane)');
    exportgraphics(fig, fichier_png, 'Resolution', 130); close(fig);
end
end
