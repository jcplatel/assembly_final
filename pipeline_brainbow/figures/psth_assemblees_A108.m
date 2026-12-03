function psth_assemblees_A108()
%PSTH_ASSEMBLEES_A108  PSTH aux SCE de chaque assemblée, signal A108 tel quel
%   (DFF0 de pretraitement.mat, resultats_cascade75_mpd6, consensus_K8-14).
%   Assemblées biaisées (p_minp < 0,05, testables) et témoins des mêmes
%   animaux (testables, p_minp >= 0,05, les plus actives).
%   Pour chaque assemblée : moyenne des paires cellule x SCE (ses SCE),
%   ligne de base -2 à -0,5 s retirée, 4 groupes de cellules.
%   Sortie : E:\Data\Aurelie\analysis\Final\figure\psth_assemblees_A108

dossier_analyse = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
dossier_sortie  = 'E:\Data\Aurelie\analysis\Final\figure\psth_assemblees_A108';
if ~isfolder(dossier_sortie), mkdir(dossier_sortie); end
liste = {   % session, assemblée, biaisée (1) ou témoin (0)
    '443669_220614_plane0', 1, 1
    '443669_220614_plane1', 2, 1
    '443669_220616_plane0', 1, 1
    '444119_220922_plane0', 1, 1
    '444119_220923_plane0', 1, 1
    '444175_221125_plane1', 2, 1
    '446178_11062025_plane1', 1, 1
    '446178_14062025_plane1', 2, 1
    '443669_220614_plane0', 2, 0
    '443669_220614_plane1', 1, 0
    '444119_220919_plane1', 1, 0
    '444119_221003_plane1', 1, 0
    '444175_221125_plane1', 1, 0
    '446178_14062025_plane1', 3, 0
    '446178_11062025_plane1', 2, 0};
base_s = [-2 -0.5]; pic_s = [0.05 0.35]; fen_s = 3;
cats = {'members of the assembly', 'members of other assemblies', 'not in any assembly'};   % toutes les cellules, sans tri
nC = numel(cats);
nL = size(liste, 1);
R = struct('t', {}, 'courbes', {}, 'sem', {}, 'n', {}, 'hausse', {}, 'n_SCE', {}, 'nom', {});
cache = struct('session', '', 'pre', [], 'A', []);
for i = 1:nL
    sess = liste{i, 1}; a = liste{i, 2};
    if ~strcmp(cache.session, sess)
        d = fullfile(dossier_analyse, [sess '_sans_indice']);
        pre = load(fullfile(d, 'pretraitement.mat'), 'DFF0', 'Race', 'TRace', 'sampling_rate', 'diagnostic');
        % 28 nov. : assemblées de l'analyse consensus_K8-14 (A108), pas celles
        % du dossier de session (autre consensus, différent pour 25/34 sessions)
        da = fullfile(dossier_analyse, 'analyses', 'consensus_K8-14', [sess '_sans_indice']);
        choix = load(fullfile(da, 'choix_K.mat'), 'best_K');
        if choix.best_K == 0, fa = fullfile(da, 'consensus', 'assemblees.mat');
        else, fa = fullfile(d, sprintf('k%d', choix.best_K), 'assemblees.mat'); end
        A = load(fa, 'assemblyortho', 'PCl_final');
        A.assemblyortho = cellfun(@(x) double(x(:)), A.assemblyortho, 'uni', 0);
        cache = struct('session', sess, 'pre', pre, 'A', A);
    end
    pre = cache.pre; A = cache.A;
    [NCell, T] = size(pre.DFF0);
    retirees = zeros(0, 1);
    for champ = {'doublons', 'tailles_roi'}
        if isfield(pre.diagnostic, champ{1}) && isfield(pre.diagnostic.(champ{1}), 'retirees')
            retirees = [retirees; pre.diagnostic.(champ{1}).retirees(:)]; %#ok<AGROW>
        end
    end
    garde = setdiff((1:NCell)', retirees);
    nA = numel(A.assemblyortho);
    memb = intersect(A.assemblyortho{a}, garde);
    autres = setdiff(intersect(vertcat(A.assemblyortho{setdiff(1:nA, a)}), garde), memb);
    hors = setdiff(garde, vertcat(A.assemblyortho{:}));
    G = {memb, autres, hors};
    sce = find(A.PCl_final(a, :) > 0);
    fs = pre.sampling_rate;
    h = round(fen_s * fs); lags = -h:h; t = lags / fs;
    base = t >= base_s(1) & t <= base_s(2); pic = t >= pic_s(1) & t <= pic_s(2);
    W = nan(NCell, numel(lags), numel(sce), 'single');
    for s = 1:numel(sce)
        idx = pre.TRace(sce(s)) + lags; ok = idx >= 1 & idx <= T;
        W(:, ok, s) = pre.DFF0(:, idx(ok));
    end
    R(i).t = t; R(i).n_SCE = numel(sce);
    R(i).nom = sprintf('%s asm %d', strrep(sess, '_', ' '), a);
    for c = 1:nC
        if isempty(G{c}), R(i).courbes{c} = []; R(i).sem{c} = []; R(i).n(c) = 0; R(i).hausse(c) = NaN; continue; end
        % moyenne des cellules du groupe dans chaque SCE, puis moyenne des SCE
        M = squeeze(mean(double(W(G{c}, :, :)), 1, 'omitnan'));   % temps x SCE
        if isvector(M), M = M(:); end
        M = M - mean(M(base, :), 1, 'omitnan');   % ligne de base retirée SCE par SCE
        M = M(:, ~all(isnan(M), 1));
        R(i).n(c) = numel(G{c});                 % nombre de cellules du groupe
        if isempty(M), R(i).courbes{c} = []; R(i).sem{c} = []; R(i).hausse(c) = NaN; continue; end
        R(i).courbes{c} = mean(M, 2, 'omitnan');
        R(i).sem{c} = std(M, 0, 2, 'omitnan') / sqrt(size(M, 2));
        R(i).hausse(c) = mean(mean(M(pic, :), 1, 'omitnan'), 'omitnan');
    end
end

%% Tableau
lignes = {};
for i = 1:nL
    lignes(end + 1, :) = [{liste{i, 1}, liste{i, 2}, liste{i, 3}, R(i).n_SCE}, num2cell(R(i).hausse), num2cell(R(i).n)]; %#ok<AGROW>
end
Tab = cell2table(lignes, 'VariableNames', {'session', 'assemblee', 'biaisee', 'n_SCE', 'h_membres', 'h_autres', 'h_hors', ...
    'n_membres', 'n_autres', 'n_hors'});
writetable(Tab, fullfile(dossier_sortie, 'hausses_psth.csv'));

%% Figures : biaisées puis témoins, mêmes échelles (par colonne) dans les deux
% une seule échelle pour tous les panneaux (comparaison à l'œil entre colonnes)
v = [];
for c = 1:nC
    v = [v; cell2mat(cellfun(@(x) x(:), arrayfun(@(r) r.courbes{c}, R, 'uni', 0), 'uni', 0)')]; %#ok<AGROW>
end
yl = repmat([min(v), max(v)] + [-0.05 0.05] * range(v), nC, 1);
groupes = {find([liste{:, 3}] == 1), find([liste{:, 3}] == 0)};
noms_fig = {'biaisees', 'temoins'};
titres = {'Biased assemblies (A108, p_{minp} < 0.05)', 'Control assemblies, same animals (A108, p_{minp} \geq 0.05)'};
for g = 1:2
    lig = groupes{g}; n = numel(lig);
    fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 19 3.6 * n + 2.5]);
    tl = tiledlayout(fig, n, nC, 'TileSpacing', 'compact', 'Padding', 'compact');
    for j = 1:n
        i = lig(j);
        for c = 1:nC
            ax = nexttile(tl); hold(ax, 'on');
            yline(ax, 0, '-', 'Color', [0.85 0.85 0.85]); xline(ax, 0, ':k');
            if ~isempty(R(i).courbes{c})
                m = R(i).courbes{c}'; e = R(i).sem{c}';
                fill(ax, [R(i).t, fliplr(R(i).t)], [m + e, fliplr(m - e)], [0.75 0.75 0.75], 'EdgeColor', 'none');
                plot(ax, R(i).t, m, 'k', 'LineWidth', 1.1);
            end
            xlim(ax, [-3 3]); ylim(ax, yl(c, :)); set(ax, 'TickDir', 'out', 'FontSize', 6);
            text(ax, 0.98, 0.93, sprintf('%d cells', R(i).n(c)), 'Units', 'normalized', ...
                'HorizontalAlignment', 'right', 'FontSize', 6);
            if j == 1, title(ax, cats{c}, 'FontSize', 7); end
            if c == 1, ylabel(ax, sprintf('%s\n(%d SCEs)', R(i).nom, R(i).n_SCE), 'FontSize', 6); end
            if j == n, xlabel(ax, 'time from SCE (s)'); end
        end
    end
    title(tl, [titres{g} ': mean over the SCEs of the assembly (per SCE: mean \DeltaF/F_0 of all cells of the group, baseline -2 to -0.5 s removed); shading = SEM across SCEs'], ...
        'FontSize', 8);
    exportgraphics(fig, fullfile(dossier_sortie, ['psth_' noms_fig{g} '.png']), 'Resolution', 200);
    exportgraphics(fig, fullfile(dossier_sortie, ['psth_' noms_fig{g} '.pdf']), 'ContentType', 'vector');
    close(fig);
end

%% Résumé : hausse par groupe, biaisées contre témoins
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 7]);
tl = tiledlayout(fig, 1, nC, 'TileSpacing', 'compact', 'Padding', 'compact');
H = vertcat(R.hausse); b = [liste{:, 3}]' == 1;
ylh = [min(H(:)), max(H(:))] + [-0.05 0.05] * range(H(:));
for c = 1:nC
    ax = nexttile(tl); hold(ax, 'on'); ylim(ax, ylh);
    for g = [1 0]
        s = b == g; x = (2 - g) + 0.12 * randn(sum(s), 1) * 0.5;
        if g, col = [0.85 0.1 0.1]; else, col = [0.4 0.4 0.4]; end
        scatter(ax, x, H(s, c), 22, col, 'filled', 'MarkerFaceAlpha', 0.8);
        plot(ax, (2 - g) + [-0.25 0.25], median(H(s, c), 'omitnan') * [1 1], '-', 'Color', col, 'LineWidth', 1.5);
    end
    yline(ax, 0, '-', 'Color', [0.8 0.8 0.8]);
    set(ax, 'XTick', [1 2], 'XTickLabel', {'biased', 'control'}, 'TickDir', 'out', 'FontSize', 7); xlim(ax, [0.4 2.6]);
    title(ax, cats{c}, 'FontSize', 7);
    if c == 1, ylabel(ax, 'rise +0.05 to +0.35 s (\DeltaF/F_0)'); end
end
exportgraphics(fig, fullfile(dossier_sortie, 'resume_hausses.png'), 'Resolution', 200);
exportgraphics(fig, fullfile(dossier_sortie, 'resume_hausses.pdf'), 'ContentType', 'vector');
close(fig);
disp(Tab(:, {'session', 'assemblee', 'biaisee', 'n_SCE', 'h_membres', 'h_autres', 'h_hors'}));
fprintf('Fichiers dans %s\n', dossier_sortie);
end
