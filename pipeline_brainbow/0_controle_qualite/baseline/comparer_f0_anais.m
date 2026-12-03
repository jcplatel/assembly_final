function comparer_f0_anais(etape, animal, n_cellules, graine, selection)
% selection (1er déc.) : 'hasard' (défaut) ou 'creux' = les n_cellules
% cellules de chaque session dont F baisse le plus en course
% (montee_course_sigma le plus négatif, cellules.csv), sessions ayant au
% moins une cellule sous -2 σ ; sorties dans comparaison_anais\<animal>_creux\.
%COMPARER_F0_ANAIS  Compare 3 lignes de base sur des cellules tirées au hasard
%   (1er déc. 2026, demandé par l'utilisateur). Outil de diagnostic.
%     bleu   F0 actuelle d'A108 (percentile 10 glissant, 120 s, Fzero)
%     rouge  v4 (baseline_repos_iteratif, 60 s)
%     vert   normalize_traces_261126.py d'Anaïs SANS 'sliding' :
%            detrend='maximin' (suite2p, 60 s) + normalization='constant'.
%            Trait plein = F0 + mu (sa vraie ligne de base, centre du bruit) ;
%            tirets = maximin seul (plancher).
%            bad_frames = bad_frames d'A108 ; exclude_frames = hors repos (course).
%   Une figure par session de l'animal, n_cellules cellules (défaut 4) avec au
%   moins 2 images avec PA par minute de repos, tirées au hasard (graine, défaut 1).
%
%   etape 'extraire' : comparaison_anais\<animal>\entree.mat
%         puis python calcul_maximin_f0.py entree.mat maximin.mat
%   etape 'tracer'   : une figure par session + resume.csv
if nargin < 2 || isempty(animal), animal = '443669'; end
if nargin < 3 || isempty(n_cellules), n_cellules = 4; end
if nargin < 4 || isempty(graine), graine = 1; end
if nargin < 5 || isempty(selection), selection = 'hasard'; end
dossier = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\diagnostic_baseline';
racine_A108 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
racine_v4 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_v4_calibre';
% 2 déc. (demandé par l'utilisateur) : selection 'bruit' = les plus bruitées
% (bruit_cascade_actuel, cellules.csv) ; 'artefacts' = le plus de creux brefs
% au repos (images sous médiane glissante 2 s − 5σ, σ = 1,4826·MAD(diff)/√2,
% comptés en événements par minute de repos, ΔF/F d'A108)
nom_sortie = animal;
if ~strcmp(selection, 'hasard'), nom_sortie = [animal '_' selection]; end
sortie = fullfile(dossier, 'comparaison_anais', nom_sortie);
if ~isfolder(sortie), mkdir(sortie); end
addpath(fileparts(mfilename('fullpath')));

C = readtable(fullfile(dossier, 'cellules.csv'), 'TextType', 'char');
sessions = unique(C.session(startsWith(C.session, animal)));
if strcmp(selection, 'creux')
    garder = cellfun(@(s) any(strcmp(C.session, s) & C.montee_course_sigma < -2), sessions);
    sessions = sessions(garder);
end
rng(graine);
choix = table();
for s = 1:numel(sessions)
    if strcmp(selection, 'creux')
        ok = find(strcmp(C.session, sessions{s}));
        [~, o] = sort(C.montee_course_sigma(ok));
        ok = sort(ok(o(1:min(n_cellules, numel(o)))));
    elseif strcmp(selection, 'bruit')
        ok = find(strcmp(C.session, sessions{s}));
        [~, o] = sort(C.bruit_cascade_actuel(ok), 'descend');
        ok = sort(ok(o(1:min(n_cellules, numel(o)))));
    elseif strcmp(selection, 'artefacts')
        ok = find(strcmp(C.session, sessions{s}));
        nb = creux_brefs(fullfile(racine_A108, sessions{s}), C.cellule(ok));
        [~, o] = sort(nb, 'descend');
        ok = sort(ok(o(1:min(n_cellules, numel(o)))));
        fprintf('%s : creux brefs / min de repos des cellules choisies %s\n', sessions{s}, mat2str(nb(o(1:min(n_cellules, numel(o))))', 2));
    else
        ok = find(strcmp(C.session, sessions{s}) & C.taux_PA_repos_min >= 2);
        ok = sort(ok(randperm(numel(ok), min(n_cellules, numel(ok)))));
    end
    choix = [choix; C(ok, {'session', 'cellule'})]; %#ok<AGROW>
end

switch etape
    case 'extraire'
        n = height(choix);
        F = cell(n, 1); bad = F; excl = F; fs = zeros(n, 1);
        for s = 1:numel(sessions)
            P = load(fullfile(racine_A108, sessions{s}, 'pretraitement.mat'), 'DFF0', 'Fzero', 'WinRest', 'bad_frames', 'sampling_rate');
            nz = size(P.DFF0, 2);
            b = false(1, nz); b(P.bad_frames) = true;
            r = false(1, nz); r(P.WinRest) = true;
            for j = find(strcmp(choix.session, sessions{s}))'
                c = choix.cellule(j);
                F{j} = double(P.Fzero(c, :)) .* (1 + double(P.DFF0(c, :)));
                bad{j} = b; excl{j} = ~r & ~b; fs(j) = P.sampling_rate;
            end
        end
        save(fullfile(sortie, 'entree.mat'), 'F', 'bad', 'excl', 'fs', '-v7');
        fprintf('%s\n', fullfile(sortie, 'entree.mat'));

    case 'tracer'
        M = load(fullfile(sortie, 'maximin.mat'));        % F0m, mu, sigma
        res = table();
        for s = 1:numel(sessions)
            lignes = find(strcmp(choix.session, sessions{s}))';
            P = load(fullfile(racine_A108, sessions{s}, 'pretraitement.mat'), 'DFF0', 'Fzero', 'WinRest', 'WinActive', 'Raster', 'sampling_rate', 'bad_frames');
            fs = P.sampling_rate; nz = size(P.DFF0, 2);
            r = false(1, nz); r(P.WinRest) = true;
            course = false(1, nz); course(P.WinActive) = true;
            bad = false(1, nz); bad(P.bad_frames) = true;   % 2 déc. : bad frames marquées (traits gris en bas)
            t = (0:nz - 1) / fs;
            % 2 déc. (demandé par l'utilisateur) : sous chaque cellule, la trace
            % corrigée ΔF/F (v4 de la nouvelle analyse en noir, A108 en bleu,
            % Anaïs en vert) avec les PA détectés (bleu A108, rouge v4 fixe
            % 0,7/0,25), même échelle ΔF/F pour toutes les cellules de la figure
            V = load(fullfile(racine_v4, sessions{s}, 'pretraitement.mat'), 'DFF0', 'Raster');
            yd = [0 0];
            for jj = 1:numel(lignes)
                x = double(V.DFF0(choix.cellule(lignes(jj)), :));
                yd = [min(yd(1), prctile(x, 0.5)), max(yd(2), max(x))];
            end
            yd = yd + [-0.05 0.12] * diff(yd);
            fig = figure('Visible', 'off', 'Position', [30 30 1700 1900]);
            tl = tiledlayout(fig, 2 * numel(lignes), 3, 'TileSpacing', 'compact', 'Padding', 'compact');
            title(tl, {strrep(erase(sessions{s}, '_sans_indice'), '_', ' '), ...
                ['gris = F ; bleu = F0 A108 (percentile 10, 120 s) ; rouge = F0 v4 (repos, 60 s) ; ' ...
                'vert = Anaïs maximin 60 s + mu constant (tirets : maximin seul)'], ...
                'orange = course ; points rouges = images avec PA ; traits gris foncé en bas = bad frames'});
            for jj = 1:numel(lignes)
                j = lignes(jj); c = choix.cellule(j);
                F = double(P.Fzero(c, :)) .* (1 + double(P.DFF0(c, :)));
                B.a108 = double(P.Fzero(c, :));
                [B.v4, sig] = baseline_repos_iteratif(F, r, fs);
                fm = double(M.F0m{j}(:)');
                B.anais = fm + M.mu(j);
                s1 = sig(1);
                pa = P.Raster(c, :) > 0;
                calme = repos_marge(r, fs) & ~logical(movmax(double(pa), round(fs) * [1 1]));
                dec = [median(F(calme) - B.a108(calme)), median(F(calme) - B.v4(calme)), median(F(calme) - B.anais(calme))] / s1;
                res = [res; table(sessions(s), c, dec(1), dec(2), dec(3), M.mu(j) / s1, ...
                    'VariableNames', {'session', 'cellule', 'decal_A108', 'decal_v4', 'decal_anais', 'mu_anais_sigma'})]; %#ok<AGROW>
                etq = sprintf('c%d | décal. repos calme (σ) : A108 %.2f, v4 %.2f, Anaïs %.2f (mu = %.2f σ)', c, dec, M.mu(j) / s1);
                ax = nexttile(tl, [1 2]);
                tracer(ax, t, F, B, fm, course, pa, 1:nz, bad);
                title(ax, etq, 'FontSize', 9, 'FontWeight', 'normal'); ylabel(ax, 'F');
                if jj == numel(lignes), xlabel(ax, 'temps (s)'); end
                e = smoothdata(F - B.v4, 'movmean', round(fs));
                if strcmp(selection, 'creux')     % zoom sur le creux de course le plus profond
                    e(~course) = Inf; [~, k] = min(e);
                elseif strcmp(selection, 'artefacts')   % zoom sur le creux bref le plus profond au repos
                    e2 = F - movmedian(F, round(2 * fs)); e2(~r) = Inf; [~, k] = min(e2);
                else                              % zoom sur le plus grand événement au repos
                    e(~r) = -Inf; [~, k] = max(e);
                end
                w = max(1, k - round(60 * fs)):min(nz, k + round(60 * fs));
                ax = nexttile(tl);
                tracer(ax, t, F, B, fm, course, pa, w, bad);
                title(ax, sprintf('zoom ; σ = %.0f', s1), 'FontSize', 9, 'FontWeight', 'normal');
                % trace corrigée ΔF/F + PA
                D.a108 = double(P.DFF0(c, :)); D.v4 = double(V.DFF0(c, :));
                D.anais = F ./ B.anais - 1;
                pv4 = V.Raster(c, :) > 0;
                ax = nexttile(tl, [1 2]);
                tracer_dff(ax, t, D, course, pa, pv4, 1:nz, yd, true, bad);
                title(ax, sprintf('c%d ΔF/F : noir v4 (nouvelle analyse), bleu A108, vert Anaïs ; images avec PA : bleu A108 %d, rouge v4 %d', ...
                    c, sum(pa), sum(pv4)), 'FontSize', 9, 'FontWeight', 'normal');
                ylabel(ax, 'ΔF/F');
                ax = nexttile(tl);
                tracer_dff(ax, t, D, course, pa, pv4, w, yd, false, bad);
                title(ax, 'zoom ΔF/F', 'FontSize', 9, 'FontWeight', 'normal');
                if jj == numel(lignes), xlabel(ax, 'temps (s)'); end
            end
            f = fullfile(sortie, [erase(sessions{s}, '_sans_indice') '.png']);
            exportgraphics(fig, f, 'Resolution', 110); close(fig);
            fprintf('%s\n', f);
        end
        writetable(res, fullfile(sortie, 'resume.csv'));
        disp(res(:, 2:end));
        fprintf('médianes : A108 %.2f, v4 %.2f, Anaïs %.2f (mu %.2f)\n', median(res.decal_A108), ...
            median(res.decal_v4), median(res.decal_anais), median(res.mu_anais_sigma));
end
end

function nb = creux_brefs(dossier_session, cellules)
% creux brefs vers le bas au repos, en événements par minute de repos
P = load(fullfile(dossier_session, 'pretraitement.mat'), 'DFF0', 'WinRest', 'sampling_rate');
fs = P.sampling_rate; nz = size(P.DFF0, 2);
r = false(1, nz); r(P.WinRest) = true;
nb = zeros(numel(cellules), 1);
for i = 1:numel(cellules)
    x = double(P.DFF0(cellules(i), :));
    d = diff(x); s = 1.4826 * median(abs(d - median(d, 'omitnan')), 'omitnan') / sqrt(2);
    b = x - movmedian(x, round(2 * fs), 'omitnan') < -5 * s & r;
    nb(i) = bwconncomp(b).NumObjects / (sum(r) / fs / 60);
end
end

function r = repos_marge(r, fs)
m = round(2 * fs);
r = r & ~logical(movmax(double(~r), [m m]));
end

function tracer_dff(ax, t, D, course, pa, pv4, w, yl, barre, bad)
hold(ax, 'on');
cc = bwconncomp(course(w));
for i = 1:cc.NumObjects
    s = w(cc.PixelIdxList{i});
    patch(ax, t(s([1 end end 1])), yl([1 1 2 2]), [1 0.85 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
end
plot(ax, t(w), D.a108(w), 'Color', [0 0 1 0.45], 'LineWidth', 0.5);
plot(ax, t(w), D.anais(w), 'Color', [0 0.65 0 0.45], 'LineWidth', 0.5);
plot(ax, t(w), D.v4(w), 'k', 'LineWidth', 0.6);
plot(ax, t(w([1 end])), [0 0], ':', 'Color', [0.4 0.4 0.4]);
h = diff(yl);
k = w(pa(w));  plot(ax, [t(k); t(k)], repmat(yl(2) - h * [0.01; 0.045], 1, numel(k)), 'b-', 'LineWidth', 0.6);
k = w(pv4(w)); plot(ax, [t(k); t(k)], repmat(yl(2) - h * [0.055; 0.09], 1, numel(k)), 'r-', 'LineWidth', 0.6);
k = w(bad(w)); plot(ax, [t(k); t(k)], repmat(yl(1) + diff(yl) * [0.005; 0.05], 1, numel(k)), '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 0.6);
xlim(ax, t(w([1 end]))); ylim(ax, yl); box(ax, 'on');
if barre   % barre d'échelle ΔF/F (même échelle pour toutes les cellules)
    e = 10 ^ floor(log10(h / 3)); if h / e > 15, e = 5 * e; elseif h / e > 6, e = 2 * e; end
    x0 = t(w(1)) + 0.01 * (t(w(end)) - t(w(1)));
    plot(ax, [x0 x0], yl(1) + h * 0.08 + [0 e], 'k-', 'LineWidth', 2);
    text(ax, x0, yl(1) + h * 0.08 + e / 2, sprintf('  %g ΔF/F', e), 'FontSize', 8);
end
end

function tracer(ax, t, F, B, fm, course, pa, w, bad)
hold(ax, 'on');
yl = [prctile(F(w), 0.5), max(F(w))];
yl = yl + [-0.05 0.08] * diff(yl);
cc = bwconncomp(course(w));
for i = 1:cc.NumObjects
    s = w(cc.PixelIdxList{i});
    patch(ax, t(s([1 end end 1])), yl([1 1 2 2]), [1 0.85 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
end
plot(ax, t(w), F(w), 'Color', [0.55 0.55 0.55], 'LineWidth', 0.5);
plot(ax, t(w), B.a108(w), 'b', 'LineWidth', 1.2);
plot(ax, t(w), B.v4(w), 'r', 'LineWidth', 1.2);
plot(ax, t(w), fm(w), '--', 'Color', [0 0.65 0], 'LineWidth', 0.9);
plot(ax, t(w), B.anais(w), 'Color', [0 0.65 0], 'LineWidth', 1.2);
k = w(pa(w));
plot(ax, t(k), repmat(yl(2) - 0.03 * diff(yl), size(k)), 'r.', 'MarkerSize', 6);
k = w(bad(w)); plot(ax, [t(k); t(k)], repmat(yl(1) + diff(yl) * [0.005; 0.05], 1, numel(k)), '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 0.6);
xlim(ax, t(w([1 end]))); ylim(ax, yl); box(ax, 'on');
end
