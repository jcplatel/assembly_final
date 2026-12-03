function ligne = comparer_v4_calibre_A108(session)
% 2 déc. : renvoie aussi une ligne de table résumée (resumer_v4_calibre_A108)
%COMPARER_V4_CALIBRE_A108  Compare une session de la nouvelle analyse
%   (resultats_v4_calibre : F0 v4 + CASCADE calibré) à A108
%   (resultats_cascade75_mpd6), même analyse consensus_K8-14.
%   1er déc. 2026, demandé par l'utilisateur. Lecture seule des deux.
%   Écrit, dans resultats_v4_calibre\comparaison_A108\ : <session>.txt et
%   <session>.png (taux de PA par cellule, appariement des assemblées).
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
dossiers = {fullfile(r, 'resultats_cascade75_mpd6'), fullfile(r, 'resultats_v4_calibre')};
noms = {'A108', 'v4 calibré'};
sortie = fullfile(dossiers{2}, 'comparaison_A108');
if ~isfolder(sortie), mkdir(sortie); end
R = struct();
for k = 1:2
    P = load(fullfile(dossiers{k}, session, 'pretraitement.mat'), 'Raster', 'WinRest', 'sampling_rate', 'diagnostic', 'TRace');
    A = load(fullfile(dossiers{k}, 'analyses', 'consensus_K8-14', session, 'consensus', 'assemblees.mat'), 'assemblyortho');
    C = load(fullfile(dossiers{k}, 'analyses', 'consensus_K8-14', session, 'clonal', 'stats_clonales.mat'), 'res_variantes');
    min_repos = numel(P.WinRest) / P.sampling_rate / 60;
    R(k).taux = sum(P.Raster > 0, 2) / min_repos;
    R(k).nSCE = numel(P.TRace); R(k).seuil = P.diagnostic.seuil_SCE; R(k).hasard = P.diagnostic.n_SCE_hasard;
    R(k).TRace = P.TRace(:)';
    R(k).asm = A.assemblyortho;
    R(k).clonal = C.res_variantes{1};
    R(k).diag = P.diagnostic;
end
nc = numel(R(1).taux);
J = zeros(numel(R(1).asm), numel(R(2).asm));
for a = 1:numel(R(1).asm)
    for b = 1:numel(R(2).asm)
        J(a, b) = numel(intersect(R(1).asm{a}, R(2).asm{b})) / numel(union(R(1).asm{a}, R(2).asm{b}));
    end
end
sce_communs = sum(min(abs(R(1).TRace(:) - R(2).TRace(:)'), [], 2) <= 2);

L = {};
L{end+1} = sprintf('Session %s (%d ROI)', strrep(erase(session, '_sans_indice'), '_', ' '), nc);
for k = 1:2
    vivantes = R(k).taux > 0;
    L{end+1} = sprintf(['%-11s : images avec PA / min de repos médiane %.1f (cellules actives %d) ; SCE %d ' ...
        '(seuil %d cellules, %.1f attendus par hasard) ; assemblées %d (tailles %s)'], noms{k}, ...
        median(R(k).taux(vivantes)), sum(vivantes), R(k).nSCE, R(k).seuil, R(k).hasard, numel(R(k).asm), ...
        mat2str(cellfun(@numel, R(k).asm)));
end
if isfield(R(2).diag, 'bouffees') && isfield(R(2).diag.bouffees, 'vc_faux_par_min')
    v = R(2).diag.bouffees;
    L{end+1} = sprintf('calibrage : validation croisée %s faux/min par groupe (objectif 0,05) ; faux / vrais %s', ...
        mat2str(v.vc_faux_par_min', 3), mat2str(v.vc_faux_sur_vrais', 2));
end
if isfield(R(2).diag, 'roi_exclues_manuelles') && ~isempty(R(2).diag.roi_exclues_manuelles)
    L{end+1} = sprintf('ROI retirées à la main : %s', mat2str(R(2).diag.roi_exclues_manuelles));
end
L{end+1} = sprintf('SCE communs (à ±2 images) : %d sur %d (A108) et %d (v4)', sce_communs, R(1).nSCE, R(2).nSCE);
L{end+1} = 'Appariement des assemblées (Jaccard, meilleure correspondance de chaque assemblée d''A108) :';
for a = 1:numel(R(1).asm)
    [j, b] = max(J(a, :));
    if isempty(j), j = 0; b = NaN; end
    L{end+1} = sprintf('   A108 a%d (%d cellules) -> v4 a%d : Jaccard %.2f', a, numel(R(1).asm{a}), b, j); %#ok<AGROW>
end
for k = 1:2
    T = R(k).clonal;
    L{end+1} = sprintf('Biais clonal %s (champ_globale) :', noms{k}); %#ok<AGROW>
    for a = 1:height(T)
        coul = T.couleur_dominante(a); if iscell(coul), coul = coul{1}; end
        L{end+1} = sprintf('   a%d : %d cellules, %d colorées, testable %d, p_minp %.4f, couleur dominante %s (%.0f %%)', ...
            T.assemblee(a), T.n_total(a), T.n_colorees(a), T.testable(a), T.p_minp(a), ...
            string(coul), 100 * T.part_couleur_dominante(a)); %#ok<AGROW>
    end
end
txt = strjoin(L, newline);
fprintf('%s\n', txt);
fid = fopen(fullfile(sortie, [erase(session, '_sans_indice') '.txt']), 'w', 'n', 'UTF-8'); fprintf(fid, '%s\n', txt); fclose(fid);

fig = figure('Visible', 'off', 'Position', [50 50 1500 520]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s : A108 contre v4 calibré', strrep(erase(session, '_sans_indice'), '_', ' ')));
ax = nexttile(tl);
m = max([R(1).taux; R(2).taux; 1]);
loglog(ax, R(1).taux + 0.1, R(2).taux + 0.1, '.', 'Color', [0.3 0.3 0.3]); hold(ax, 'on');
plot(ax, [0.1 m], [0.1 m], 'r:'); axis(ax, 'square');
xlabel(ax, 'A108 : images avec PA / min (+0,1)'); ylabel(ax, 'v4 calibré (+0,1)'); title(ax, 'taux par cellule');
ax = nexttile(tl);
imagesc(ax, J, [0 1]); colorbar(ax); axis(ax, 'image');
xlabel(ax, 'assemblées v4 calibré'); ylabel(ax, 'assemblées A108'); title(ax, 'Jaccard');
ax = nexttile(tl); hold(ax, 'on');
for k = 1:2
    t = R(k).TRace / 10.3;
    plot(ax, [t; t], [k - 0.35; k + 0.35] .* ones(1, numel(t)), 'Color', [0.2 0.2 0.8]);
end
yticks(ax, 1:2); yticklabels(ax, noms); ylim(ax, [0.4 2.6]); xlabel(ax, 'temps (s, ≈)'); title(ax, 'SCE');
exportgraphics(fig, fullfile(sortie, [erase(session, '_sans_indice') '.png']), 'Resolution', 110); close(fig);

% ligne résumée
nb = @(T) sum(T.testable == 1 & T.p_minp < 0.05);
if isempty(J), jmax = []; else, jmax = max(J, [], 2); end
faux = NaN;
if isfield(R(2).diag, 'bouffees') && isfield(R(2).diag.bouffees, 'vc_faux_par_min')
    faux = median(R(2).diag.bouffees.vc_faux_par_min);
end
ligne = table(string(erase(session, '_sans_indice')), median(R(1).taux(R(1).taux > 0)), median(R(2).taux(R(2).taux > 0)), ...
    faux, R(1).nSCE, R(2).nSCE, sce_communs, numel(R(1).asm), numel(R(2).asm), sum(jmax >= 0.5), ...
    nb(R(1).clonal), nb(R(2).clonal), ...
    'VariableNames', {'session', 'img_min_A108', 'img_min_v4', 'faux_min_v4', 'SCE_A108', 'SCE_v4', 'SCE_communs', ...
    'asm_A108', 'asm_v4', 'asm_A108_retrouvees_J05', 'biaisees_A108', 'biaisees_v4'});
end
