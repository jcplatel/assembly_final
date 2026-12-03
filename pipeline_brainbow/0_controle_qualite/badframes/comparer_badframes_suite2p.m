function T = comparer_badframes_suite2p(fichier_csv, dossier_figures)
%COMPARER_BADFRAMES_SUITE2P  Compare les bad frames de suite2p
%   (ops.badframes : décalage du recalage aberrant par rapport à corrXY,
%   seuil ops.th_badframes, plus un éventuel badframes.npy) à celles du
%   pipeline (motion_correction_substraction2 : chute de corrXY sous sa
%   médiane glissante 300 images − 3σ, élargie à ±1 image), sur toutes les
%   sessions d'A108. 2 déc. 2026, demandé par l'utilisateur. Lecture seule.
%   Une figure par session (corrXY, xoff/yoff, les deux jeux de bad frames)
%   dans dossier_figures.
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
f_table = fullfile(r, 'resultats_v4_calibre', 'sessions_v4_calibre.xlsx');
q = detectImportOptions(f_table);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p', 'fichier_colorcell'}, q.VariableNames), 'char');
S = readtable(f_table, q);
S = S(S.inclure == 1, :);
if ~isfolder(dossier_figures), mkdir(dossier_figures); end
T = table();
for i = 1:height(S)
    nom = [S.id_animal{i} '_' S.id_session{i} '_' S.id_champ{i} '_' S.id_condition{i}];
    if ~isfile(fullfile(r, 'resultats_cascade75_mpd6', nom, 'pretraitement.mat')), continue; end
    d = S.dossier_suite2p{i}; if ~any(d(end) == '\/'), d = [d filesep]; end
    O = lire_suite2p(d, {'ops'}); o = O.ops;
    P = load(fullfile(r, 'resultats_cascade75_mpd6', nom, 'pretraitement.mat'), 'bad_frames', 'WinRest', 'WinActive', 'sampling_rate');
    nz = numel(P.bad_frames);
    moi = logical(P.bad_frames(:)');
    if isfield(o, 'badframes'), s2p = logical(o.badframes(:)'); else, s2p = false(1, nz); end
    if numel(s2p) ~= nz
        warning('%s : ops.badframes %d images, F %d', nom, numel(s2p), nz);
        s2p = [s2p false(1, nz)]; s2p = s2p(1:nz);
    end
    repos = false(1, nz); repos(P.WinRest) = true;
    course = false(1, nz); course(P.WinActive) = true;
    proche = logical(movmax(double(moi), [1 1]));
    th = NaN; if isfield(o, 'th_badframes'), th = double(o.th_badframes); end
    xo = zeros(1, nz); yo = xo;
    if isfield(o, 'xoff'), xo = double(o.xoff(:)'); yo = double(o.yoff(:)'); end
    T = [T; table(string(erase(nom, '_sans_indice')), nz, th, sum(s2p), sum(moi), sum(s2p & moi), ...
        sum(s2p & moi) / max(1, sum(s2p | moi)), sum(s2p & ~proche), sum(s2p & repos), sum(s2p & course), ...
        max(abs([xo yo])), ...
        'VariableNames', {'session', 'images', 'th_badframes', 'bad_s2p', 'bad_pipeline', 'communes', ...
        'jaccard', 's2p_hors_pipeline_pm1', 's2p_dans_repos', 's2p_en_course', 'decalage_max_px'})]; %#ok<AGROW>

    % figure
    t = (0:nz - 1) / P.sampling_rate;
    fig = figure('Visible', 'off', 'Position', [40 40 1600 700]);
    tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('%s : bad frames suite2p (%d, violet) contre pipeline (%d, gris) ; communes %d', ...
        strrep(erase(nom, '_sans_indice'), '_', ' '), sum(s2p), sum(moi), sum(s2p & moi)));
    ax = nexttile(tl); hold(ax, 'on');
    c = double(o.corrXY(:)'); c = [c nan(1, nz)]; c = c(1:nz);
    ombrer(ax, t, course, [min(c) max(c)]);
    plot(ax, t, c, 'k'); plot(ax, t, movmedian(c, 300), 'c');
    ylabel(ax, 'corrXY'); xlim(ax, t([1 end]));
    ax = nexttile(tl); hold(ax, 'on');
    ombrer(ax, t, course, [min([xo yo -1]) max([xo yo 1])]);
    plot(ax, t, xo, 'b'); plot(ax, t, yo, 'r'); ylabel(ax, 'xoff (bleu), yoff (rouge), px'); xlim(ax, t([1 end]));
    ax = nexttile(tl); hold(ax, 'on');
    ombrer(ax, t, course, [0 3]);
    k = find(moi); plot(ax, [t(k); t(k)], repmat([0.2; 1.2], 1, numel(k)), '-', 'Color', [0.3 0.3 0.3]);
    k = find(s2p); plot(ax, [t(k); t(k)], repmat([1.6; 2.6], 1, numel(k)), '-', 'Color', [0.6 0 0.8]);
    yticks(ax, [0.7 2.1]); yticklabels(ax, {'pipeline', 'suite2p'}); ylim(ax, [0 3]); xlim(ax, t([1 end]));
    xlabel(ax, 'temps (s) ; orange = course');
    exportgraphics(fig, fullfile(dossier_figures, [char(erase(nom, '_sans_indice')) '.png']), 'Resolution', 100); close(fig);
end
writetable(T, fichier_csv);
fprintf('%d sessions ; bad frames suite2p médiane %g (0 dans %d sessions), pipeline médiane %g ; Jaccard médian %.2f\n', ...
    height(T), median(T.bad_s2p), sum(T.bad_s2p == 0), median(T.bad_pipeline), median(T.jaccard));
end

function ombrer(ax, t, course, yl)
cc = bwconncomp(course);
for i = 1:cc.NumObjects
    s = cc.PixelIdxList{i};
    patch(ax, t(s([1 end end 1])), yl([1 1 2 2]), [1 0.85 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
end
end
