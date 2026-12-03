function comparer_methodes_f0(etape, deux_seulement)
% deux_seulement (1er déc.) : true = ne tracer que l'actuelle et la v4
% (sorties dans comparaison_f0\actuelle_v4\, sliding.mat non lu).
%COMPARER_METHODES_F0  Compare 4 lignes de base sur les 16 cellules exemples
%   (exemples_60s\cellules_choisies.csv). 1er déc. 2026, demandé par
%   l'utilisateur. Outil de diagnostic, pas utilisé par le pipeline.
%     bleu   F0 actuelle (percentile 10 glissant, 120 s, Fzero d'A108)
%     rouge  v4 (baseline_repos_iteratif, 60 s)
%     vert   'sliding' de normalize_traces_261126.py (fenêtres adaptatives
%            2,5-160 s ; images hors repos en bad_frames ; ligne = F0 + mu)
%     violet rlowess (smoothdata, 60 s) sur la trace de repos, interpolée
%            linéairement hors repos
%   Le repos est le même pour les 3 nouvelles : WinRest moins 2 s de marge.
%
%   etape 'extraire' : écrit comparaison_f0\entree.mat (v7, lisible par scipy)
%         (puis python calcul_sliding_f0.py entree.mat sliding.mat)
%   etape 'tracer'   : lit sliding.mat et écrit 4 figures + resume.csv
dossier = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\diagnostic_baseline';
racine_A108 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
sortie = fullfile(dossier, 'comparaison_f0');
if ~isfolder(sortie), mkdir(sortie); end
addpath(fileparts(mfilename('fullpath')));
Ch = readtable(fullfile(dossier, 'exemples_60s', 'cellules_choisies.csv'), 'TextType', 'char');

switch etape
    case 'extraire'
        n = height(Ch);
        F = cell(n, 1); repos = F; fs = zeros(n, 1);
        for j = 1:n
            P = load(fullfile(racine_A108, Ch.session{j}, 'pretraitement.mat'), 'DFF0', 'Fzero', 'WinRest', 'sampling_rate');
            c = Ch.cellule(j);
            F{j} = double(P.Fzero(c, :)) .* (1 + double(P.DFF0(c, :)));
            r = false(1, numel(F{j})); r(P.WinRest) = true;
            repos{j} = repos_marge(r, P.sampling_rate);
            fs(j) = P.sampling_rate;
        end
        save(fullfile(sortie, 'entree.mat'), 'F', 'repos', 'fs', '-v7');
        fprintf('%s\n', fullfile(sortie, 'entree.mat'));

    case 'tracer'
        if nargin < 2, deux_seulement = false; end
        if deux_seulement
            sortie_fig = fullfile(sortie, 'actuelle_v4');
            if ~isfolder(sortie_fig), mkdir(sortie_fig); end
            legende = 'gris = F ; bleu = F0 actuelle (percentile 10, 120 s) ; rouge = F0 v4 (repos, 60 s)';
        else
            sortie_fig = sortie;
            S = load(fullfile(sortie, 'sliding.mat'));     % F0s : cell n x 1
            legende = ['gris = F ; bleu = actuelle (p10, 120 s) ; rouge = v4 (60 s) ; ' ...
                'vert = sliding (normalize\_traces, F0 + mu) ; violet = rlowess 60 s (repos interpolé)'];
        end
        figs = unique(Ch.figure, 'stable');
        res = table();
        for g = 1:numel(figs)
            lignes = find(strcmp(Ch.figure, figs{g}));
            fig = figure('Visible', 'off', 'Position', [30 30 1700 1150]);
            tl = tiledlayout(fig, numel(lignes), 3, 'TileSpacing', 'compact', 'Padding', 'compact');
            title(tl, {strrep(figs{g}, '_', ' '), legende, ...
                'orange = course ; points rouges = images avec PA'});
            for jj = 1:numel(lignes)
                j = lignes(jj); s = Ch.session{j}; c = Ch.cellule(j);
                P = load(fullfile(racine_A108, s, 'pretraitement.mat'), 'DFF0', 'Fzero', 'WinRest', 'WinActive', 'Raster', 'sampling_rate');
                fs = P.sampling_rate;
                F = double(P.Fzero(c, :)) .* (1 + double(P.DFF0(c, :)));
                nz = numel(F);
                r0 = false(1, nz); r0(P.WinRest) = true;
                course = false(1, nz); course(P.WinActive) = true;
                r = repos_marge(r0, fs);
                B = struct();
                B.actuelle = double(P.Fzero(c, :));
                [B.v4, sig] = baseline_repos_iteratif(F, r0, fs);
                if ~deux_seulement
                    B.sliding = double(S.F0s{j}(:)');
                    Fi = interp1(find(r), F(r), 1:nz, 'linear', 'extrap');
                    Fi(1:find(r, 1) - 1) = F(find(r, 1)); Fi(find(r, 1, 'last') + 1:end) = F(find(r, 1, 'last'));
                    B.rlowess = smoothdata(Fi, 2, 'rlowess', round(60 * fs));
                end
                pa = P.Raster(c, :) > 0;
                t = (0:nz - 1) / fs;
                s1 = sig(1);
                % décalage au repos (médiane des images de repos SANS PA ± 1 s) en σ
                calme = r & ~logical(movmax(double(pa), round(fs) * [1 1]));
                noms = fieldnames(B);
                dec = cellfun(@(k) median(F(calme) - B.(k)(calme)) / s1, noms);
                res = [res; [table({figs{g}}, {s}, c, 'VariableNames', {'figure', 'session', 'cellule'}), ...
                    array2table(dec', 'VariableNames', strcat('decal_', noms'))]]; %#ok<AGROW>
                etq = sprintf('%s c%d | décal. repos calme (σ) :%s', strrep(erase(s, '_sans_indice'), '_', ' '), c, ...
                    strjoin(cellfun(@(k, v) sprintf(' %s %.2f', k, v), noms', num2cell(dec'), 'UniformOutput', false), ','));
                etq(end + 1) = ' ';
                etq = etq(1:end - 1);
                ax = nexttile(tl, [1 2]);
                tracer(ax, t, F, B, course, pa, 1:nz);
                title(ax, etq, 'FontSize', 9, 'FontWeight', 'normal'); ylabel(ax, 'F');
                if jj == numel(lignes), xlabel(ax, 'temps (s)'); end
                e = smoothdata(F - B.v4, 'movmean', round(fs)); e(~r0) = -Inf;
                [~, k] = max(e);
                w = max(1, k - round(60 * fs)):min(nz, k + round(60 * fs));
                ax = nexttile(tl);
                tracer(ax, t, F, B, course, pa, w);
                title(ax, sprintf('zoom ; σ = %.0f', s1), 'FontSize', 9, 'FontWeight', 'normal');
                if jj == numel(lignes), xlabel(ax, 'temps (s)'); end
            end
            f = fullfile(sortie_fig, [figs{g} '.png']);
            exportgraphics(fig, f, 'Resolution', 110); close(fig);
            fprintf('%s\n', f);
        end
        writetable(res, fullfile(sortie_fig, 'resume.csv'));
        disp(res(:, 3:end));
end
end

function r = repos_marge(r, fs)
m = round(2 * fs);
r = r & ~logical(movmax(double(~r), [m m]));
end

function tracer(ax, t, F, B, course, pa, w)
hold(ax, 'on');
yl = [prctile(F(w), 0.5), max(F(w))];
yl = yl + [-0.05 0.08] * diff(yl);
cc = bwconncomp(course(w));
for i = 1:cc.NumObjects
    s = w(cc.PixelIdxList{i});
    patch(ax, t(s([1 end end 1])), yl([1 1 2 2]), [1 0.85 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
end
plot(ax, t(w), F(w), 'Color', [0.55 0.55 0.55], 'LineWidth', 0.5);
plot(ax, t(w), B.actuelle(w), 'b', 'LineWidth', 1.2);
plot(ax, t(w), B.v4(w), 'r', 'LineWidth', 1.2);
if isfield(B, 'sliding'), plot(ax, t(w), B.sliding(w), 'Color', [0 0.65 0], 'LineWidth', 1.2); end
if isfield(B, 'rlowess'), plot(ax, t(w), B.rlowess(w), 'Color', [0.6 0 0.8], 'LineWidth', 1.2); end
k = w(pa(w));
plot(ax, t(k), repmat(yl(2) - 0.03 * diff(yl), size(k)), 'r.', 'MarkerSize', 6);
xlim(ax, t(w([1 end]))); ylim(ax, yl); box(ax, 'on');
end
