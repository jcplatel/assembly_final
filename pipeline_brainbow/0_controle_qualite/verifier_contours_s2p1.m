function T = verifier_contours_s2p1(dossiers)
%VERIFIER_CONTOURS_S2P1  Contrôle des masques suite2p 1.x (sans xext) : pour
%   chaque cellule (iscell), nombre de morceaux (connexité 8), part des
%   pixels hors du plus gros morceau, prolongements fins (pixels enlevés par
%   une ouverture disque 1) et part des pixels hors du contour calculé
%   (contour_masque de charger_geometrie). 26 nov. 2026.
T = table();
for k = 1:numel(dossiers)
    S = load(fullfile(dossiers{k}, 'Fall.mat'), 'stat', 'iscell');
    c = find(S.iscell(:, 1) == 1);
    nm = zeros(numel(c), 1); hors = nm; fin = nm; hors_contour = nm; npx = nm;
    for m = 1:numel(c)
        st = S.stat{c(m)};
        xp = double(st.xpix(:)) + 1; yp = double(st.ypix(:)) + 1;
        x0 = min(xp) - 2; y0 = min(yp) - 2;
        bw = false(max(yp) - y0 + 2, max(xp) - x0 + 2);
        bw(sub2ind(size(bw), yp - y0, xp - x0)) = true;
        cc = bwconncomp(bw, 8); t = cellfun(@numel, cc.PixelIdxList);
        nm(m) = cc.NumObjects; npx(m) = nnz(bw); hors(m) = 100 * (1 - max(t) / npx(m));
        fin(m) = 100 * nnz(bw & ~imopen(bw, strel('disk', 1))) / npx(m);
        b = bwboundaries(bw, 'noholes'); [~, g] = max(cellfun(@(q) size(q, 1), b));
        dedans = inpolygon(xp - x0, yp - y0, b{g}(:, 2), b{g}(:, 1));
        hors_contour(m) = 100 * mean(~dedans);
    end
    [~, nom] = fileparts(fileparts(fileparts(dossiers{k})));
    L = table(string(nom), numel(c), median(npx), sum(nm > 1), max(hors), sum(fin > 20), ...
        sum(hors_contour > 0), max(hors_contour), 'VariableNames', {'session', 'n_cell', 'npx_med', ...
        'n_plusieurs_morceaux', 'max_pct_hors_gros_morceau', 'n_prolong_fin_20pct', ...
        'n_px_hors_contour', 'max_pct_hors_contour'});
    T = [T; L]; %#ok<AGROW>
end
disp(T)
end
