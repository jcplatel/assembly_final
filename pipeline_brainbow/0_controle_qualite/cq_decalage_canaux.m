function R = cq_decalage_canaux(d, dmax)
%CQ_DECALAGE_CANAUX  Pour chaque canal Brainbow recalé (aligned_*_V2, sinon
%   aligned_*), décalage entier (±dmax px, défaut 10) qui maximise le
%   contraste « moyenne dans les masques iscell / hors masques », comme
%   ajuster_canaux_masques mais sur une plage plus large. LECTURE SEULE.
%   R : canal, contraste à 0, meilleur décalage [dx dy], meilleur contraste,
%   gain en %. 26 nov. 2026.
if nargin < 2, dmax = 10; end
d = [regexprep(d, '[\\/]+$', '') filesep];
noms = {'red', 'green', 'blue'}; f = strcat(d, 'aligned_', noms, '_V2.tif');
if ~all(cellfun(@isfile, f)), f = strcat(d, 'aligned_', noms, '.tif'); end
[stat, est] = charger_masques(d);
I1 = double(imread(f{1})); sz = size(I1); M = false(sz);
for m = find(est(:, 1) == 1)'
    if iscell(stat), st = stat{m}; else, st = stat(m); end
    x = double(st.xpix(:)) + 1; y = double(st.ypix(:)) + 1;
    ok = x >= 1 & x <= sz(2) & y >= 1 & y <= sz(1); M(sub2ind(sz, y(ok), x(ok))) = true;
end
b = dmax + 1; Mi = M(b:end - b, b:end - b);   % bord exclu
canal = {'R'; 'V'; 'B'}; c0 = zeros(3, 1); cb = c0; dx = c0; dy = c0;
for c = 1:3
    I = double(imread(f{c})); if ndims(I) == 3, I = sum(I, 3); end
    best = -Inf;
    for sx = -dmax:dmax
        for sy = -dmax:dmax
            J = I(b + sy:end - b + sy, b + sx:end - b + sx);
            k = mean(J(Mi)) / mean(J(~Mi));
            if sx == 0 && sy == 0, c0(c) = k; end
            if k > best, best = k; dx(c) = sx; dy(c) = sy; end
        end
    end
    cb(c) = best;
end
R = table(canal, round(c0, 3), dx, dy, round(cb, 3), round(100 * (cb ./ c0 - 1), 1), ...
    'VariableNames', {'canal', 'contraste_0', 'dx', 'dy', 'contraste_max', 'gain_pct'});
end
