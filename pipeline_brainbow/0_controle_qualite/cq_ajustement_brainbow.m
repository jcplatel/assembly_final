function m = cq_ajustement_brainbow(d, di)
%CQ_AJUSTEMENT_BRAINBOW  Les masques suite2p collent-ils aux cellules Brainbow ?
%   di (facultatif) : dossier des images Brainbow recalées, si autre que d
%   d : dossier suite2p (Fall.mat ou masques_corriges.mat, compositecalcium_V2.tif
%   ou compositecalcium.tif : images R, V, B recalées sur suite2p, plans 1-3).
%   LECTURE SEULE. 26 nov. 2026.
%   Pour chaque cellule (iscell), sur l'image Brainbow J = max des 3 canaux
%   (chacun normalisé entre ses percentiles 5 et 99,7) :
%     contraste   médiane de J dans le masque / médiane de J dans un anneau
%                 de 2 à 6 px hors de toute ROI (meilleur des 3 canaux aussi)
%     decal_px    distance entre le centre du masque et le centre de la tache
%                 Brainbow (barycentre de J au-dessus du fond, dans le masque
%                 dilaté de 4 px) : masque à côté de la cellule colorée
%     recouvr     part de la tache Brainbow (pixels > fond + 50 % de
%                 (pic - fond), dans le masque dilaté de 4 px, composante qui
%                 touche le masque) qui est DANS le masque
%     precision   part du masque qui est dans cette tache
%     homog       part des pixels du masque dont le canal dominant est celui
%                 de la cellule (masque qui mélange deux clones : bas)
%   Sorties de session : médianes, et pct_colle = % de cellules avec
%   contraste >= 1,15, decal_px <= 2 et recouvr >= 0,5.
d = [regexprep(d, '[\\/]+$', '') filesep];
% di peut aussi être {R, V, B} : images déjà recalées, en mémoire
enmem = nargin >= 2 && iscell(di);
if nargin < 2 || isempty(di), di = d; elseif ~enmem, di = [regexprep(di, '[\\/]+$', '') filesep]; end
m = struct('n_cell', NaN, 'contraste_med', NaN, 'decal_med_px', NaN, 'recouvr_med', NaN, ...
    'precision_med', NaN, 'homog_med', NaN, 'pct_contraste_ok', NaN, 'pct_colle', NaN, 'image', '', 'erreur', '');
% images recalées sur suite2p : aligned_*_V2, sinon aligned_*, sinon composite
noms = {'red', 'green', 'blue'}; src = {};
if enmem, src = di; m.image = 'memoire'; end
for suf = {'_V2', ''}
    if enmem, break, end
    f = strcat(di, 'aligned_', noms, suf{1}, '.tif');
    if all(cellfun(@isfile, f)), src = f; m.image = ['aligned' suf{1}]; break, end
end
if isempty(src)
    fc = [di 'compositecalcium_V2.tif']; if ~isfile(fc), fc = [di 'compositecalcium.tif']; end
    if ~isfile(fc), m.erreur = 'pas d''image Brainbow recalée'; return, end
    src = {fc, fc, fc}; [~, m.image] = fileparts(fc);
end
[stat, est] = charger_masques(d);
ic = find(est(:, 1) == 1); n = numel(ic); m.n_cell = n;
A_ = load([d 'Fall.mat'], 'ops'); szs = double([A_.ops.Ly A_.ops.Lx]);
I = cell(1, 3);
for c = 1:3
    if enmem, x = double(src{c}); elseif numel(unique(src)) == 1, x = double(imread(src{c}, c)); else, x = double(imread(src{c})); end
    if ndims(x) == 3, x = sum(x, 3); end
    if ~isequal(size(x), szs), m.erreur = sprintf('taille image %dx%d ~= suite2p %dx%d', size(x), szs); return, end
    lo = prctile(x(:), 5); hi = prctile(x(:), 99.7);
    I{c} = min(1, max(0, (x - lo) / max(hi - lo, eps)));
end
sz = size(I{1}); J = max(cat(3, I{:}), [], 3);
X = cell(n, 1); Y = X; toutes = false(sz);
for j = 1:n
    if iscell(stat), st = stat{ic(j)}; else, st = stat(ic(j)); end
    x = double(st.xpix(:)) + 1; y = double(st.ypix(:)) + 1;
    ok = x >= 1 & x <= sz(2) & y >= 1 & y <= sz(1); X{j} = x(ok); Y{j} = y(ok);
    toutes(sub2ind(sz, Y{j}, X{j})) = true;
end
if ~isempty(stat)   % toutes les ROI (pas seulement iscell) pour l'anneau
    for k = 1:numel(stat)
        if iscell(stat), st = stat{k}; else, st = stat(k); end
        x = double(st.xpix(:)) + 1; y = double(st.ypix(:)) + 1;
        ok = x >= 1 & x <= sz(2) & y >= 1 & y <= sz(1); toutes(sub2ind(sz, y(ok), x(ok))) = true;
    end
end
ct = nan(n, 1); dec = ct; rec = ct; pre = ct; hom = ct;
for j = 1:n
    if isempty(X{j}), continue, end
    y0 = max(1, min(Y{j}) - 8); y1 = min(sz(1), max(Y{j}) + 8);
    x0 = max(1, min(X{j}) - 8); x1 = min(sz(2), max(X{j}) + 8);
    bw = false(y1 - y0 + 1, x1 - x0 + 1); bw(sub2ind(size(bw), Y{j} - y0 + 1, X{j} - x0 + 1)) = true;
    an = imdilate(bw, strel('disk', 6, 0)) & ~imdilate(bw, strel('disk', 2, 0)) & ~toutes(y0:y1, x0:x1);
    if nnz(an) < 10, continue, end
    Jw = J(y0:y1, x0:x1);
    fond = median(Jw(an)); ct(j) = median(Jw(bw)) / max(fond, eps);
    % canal dominant de la cellule et homogénéité
    Iw = cat(3, I{1}(y0:y1, x0:x1), I{2}(y0:y1, x0:x1), I{3}(y0:y1, x0:x1));
    v = reshape(Iw, [], 3); vm = v(bw(:), :);
    [~, cd] = max(median(vm, 1)); [~, cp] = max(vm, [], 2); hom(j) = mean(cp == cd);
    % tache Brainbow autour du masque
    zone = imdilate(bw, strel('disk', 4, 0));
    pic = prctile(Jw(zone), 95);
    if pic <= fond, continue, end
    tache = zone & Jw > fond + 0.5 * (pic - fond);
    L = bwlabel(tache, 8); lab = unique(L(bw & tache)); lab(lab == 0) = [];
    if isempty(lab), rec(j) = 0; pre(j) = 0; dec(j) = NaN; continue, end
    tache = ismember(L, lab);
    rec(j) = nnz(tache & bw) / nnz(tache); pre(j) = nnz(tache & bw) / nnz(bw);
    w = max(Jw - fond, 0) .* zone; [yy, xx] = ndgrid(1:size(bw, 1), 1:size(bw, 2));
    [by, bx] = find(bw);
    dec(j) = hypot(sum(w(:) .* xx(:)) / sum(w(:)) - mean(bx), sum(w(:) .* yy(:)) / sum(w(:)) - mean(by));
end
m.contraste_med = median(ct, 'omitnan'); m.decal_med_px = median(dec, 'omitnan');
m.recouvr_med = median(rec, 'omitnan'); m.precision_med = median(pre, 'omitnan');
m.homog_med = median(hom, 'omitnan');
m.pct_contraste_ok = 100 * mean(ct >= 1.15);
m.pct_colle = 100 * mean(ct >= 1.15 & dec <= 2 & rec >= 0.5);
end
