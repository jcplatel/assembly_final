function R = matrice_reponse_croisee(dossier_analyse_session, dossier_etape1, nom, dossier_figures)
%MATRICE_REPONSE_CROISEE  Réponse croisée des assemblées (28 nov. 2026,
%   demandé par l'utilisateur), pour le K retenu (choix_K.mat).
%   Lignes : SCE de chaque assemblée (PCl_final > 0). Colonnes : membres de
%   chaque assemblée, puis cellules hors assemblée (ROI retirées : doublons,
%   tailles, exclues). Par SCE : moyenne du DFF0 du groupe moins sa ligne de
%   base (-2 à -0,5 s) ; puis moyenne des SCE. Deux mesures :
%     moyenne : moyenne de +0,05 à +0,35 s (DeltaF/F0)
%     integrale : intégrale de 0 à +1,5 s (DeltaF/F0 . s)
%   Écrit <dossier_analyse_session>\matrice_reponse.mat et .csv, et la figure
%   <dossier_figures>\<nom>.png (liste « cross-response matrices » de l'interface).
c = load(fullfile(dossier_analyse_session, 'choix_K.mat'), 'best_K');
K = c.best_K;
if isnan(K), R = []; return, end
if K == 0, fa = fullfile(dossier_analyse_session, 'consensus', 'assemblees.mat');
else, fa = fichier_assemblees(dossier_analyse_session, dossier_etape1, K); end
A = load(fa, 'assemblyortho', 'PCl_final');
pre = load(fullfile(dossier_etape1, 'pretraitement.mat'), 'DFF0', 'TRace', 'sampling_rate', 'diagnostic');
ret = zeros(0, 1);
for ch = {'doublons', 'tailles_roi'}
    if isfield(pre.diagnostic, ch{1}) && isfield(pre.diagnostic.(ch{1}), 'retirees')
        ret = [ret; pre.diagnostic.(ch{1}).retirees(:)]; %#ok<AGROW>
    end
end
[N, T] = size(pre.DFF0); fs = pre.sampling_rate;
nA = numel(A.assemblyortho);
G = cellfun(@(x) setdiff(double(x(:)), ret), A.assemblyortho(:)', 'uni', 0);
G{end + 1} = setdiff((1:N)', [vertcat(G{:}); ret]);
lags = -round(3 * fs):round(3 * fs); t = lags / fs;
base = t >= -2 & t <= -0.5; fen = t >= 0.05 & t <= 0.35; itg = t >= 0 & t <= 1.5;
moyenne = nan(nA, nA + 1); integrale = moyenne; n_SCE = zeros(nA, 1);
for a = 1:nA
    sce = find(A.PCl_final(a, :) > 0); n_SCE(a) = numel(sce);
    if isempty(sce), continue, end
    for g = 1:nA + 1
        if isempty(G{g}), continue, end
        M = nan(numel(lags), numel(sce));
        for s = 1:numel(sce)
            idx = pre.TRace(sce(s)) + lags; ok = idx >= 1 & idx <= T;
            M(ok, s) = mean(double(pre.DFF0(G{g}, idx(ok))), 1)';
        end
        M = M - mean(M(base, :), 1, 'omitnan');
        mc = mean(M, 2, 'omitnan');
        moyenne(a, g) = mean(mc(fen));
        integrale(a, g) = trapz(t(itg), mc(itg));
    end
end
n_cellules = cellfun(@numel, G);
R = struct('moyenne', moyenne, 'integrale', integrale, 'n_SCE', n_SCE, 'n_cellules', n_cellules, ...
    'K', K, 'fenetre_moyenne_s', [0.05 0.35], 'fenetre_integrale_s', [0 1.5], 'base_s', [-2 -0.5]);
save(fullfile(dossier_analyse_session, 'matrice_reponse.mat'), '-struct', 'R');
col = [arrayfun(@(a) sprintf('asm%d', a), 1:nA, 'uni', 0), {'hors'}];
lig = arrayfun(@(a) sprintf('SCE_asm%d', a), (1:nA)', 'uni', 0);
writetable([table(lig, n_SCE, 'VariableNames', {'SCE_de', 'n_SCE'}), ...
    array2table(moyenne, 'VariableNames', strcat('moy_', col)), ...
    array2table(integrale, 'VariableNames', strcat('int_', col))], ...
    fullfile(dossier_analyse_session, 'matrice_reponse.csv'));

%% Figure : les deux matrices côte à côte
if nargin < 4 || isempty(dossier_figures), return, end
if ~isfolder(dossier_figures), mkdir(dossier_figures); end
lx = [arrayfun(@(a) sprintf('asm %d (%d)', a, n_cellules(a)), 1:nA, 'uni', 0), {sprintf('none (%d)', n_cellules(end))}];
ly = arrayfun(@(a) sprintf('asm %d (%d SCEs)', a, n_SCE(a)), 1:nA, 'uni', 0);
n = 128; cm = [[linspace(0.1, 1, n)' linspace(0.3, 1, n)' ones(n, 1)]; [ones(n, 1) linspace(1, 0.3, n)' linspace(1, 0.1, n)']];
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 30 4 + 1.1 * nA]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');
Ms = {moyenne, integrale};
titres = {'mean +0.05 to +0.35 s (\DeltaF/F_0)', 'integral 0 to +1.5 s (\DeltaF/F_0 \cdot s)'};
for k = 1:2
    ax = nexttile(tl); X = Ms{k}; v = max(abs(X(:)), [], 'omitnan'); if ~(v > 0), v = 1; end
    imagesc(ax, X, [-v v]); colormap(ax, cm); colorbar(ax);
    for i = 1:nA, for j = 1:nA + 1
        text(ax, j, i, sprintf('%.3f', X(i, j)), 'HorizontalAlignment', 'center', 'FontSize', max(5, 9 - nA / 3));
    end, end
    set(ax, 'XTick', 1:nA + 1, 'XTickLabel', lx, 'YTick', 1:nA, 'YTickLabel', ly, 'TickLength', [0 0], 'FontSize', 7);
    xlabel(ax, 'cells: members of'); ylabel(ax, 'SCEs of'); axis(ax, 'image'); title(ax, titres{k}, 'FontSize', 8);
end
if K == 0, tk = 'consensus'; else, tk = sprintf('K = %d', K); end
title(tl, sprintf('%s (%s): cross-response matrix, mean over the SCEs of each assembly, baseline -2 to -0.5 s removed', ...
    strrep(nom, '_', ' '), tk), 'FontSize', 9);
exportgraphics(fig, fullfile(dossier_figures, [nom '.png']), 'Resolution', 150);
close(fig);
end
