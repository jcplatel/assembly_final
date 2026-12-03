function T = evaluer_recalages_ants(d, dr, variantes)
%EVALUER_RECALAGES_ANTS  Compare les recalages écrits par recalage_ants.py
%   (dossier dr, images .f32) : T = translation actuelle, A, S, G (ANTs).
%   Mesures : cq_ajustement_brainbow (images en mémoire) et contraste
%   « dans les masques iscell / hors masques » de chaque canal.
if nargin < 3, variantes = {'T', 'A', 'S', 'G'}; end
sz = readmatrix(fullfile(dr, 'taille.txt'));
lire = @(n) double(reshape(fread(fopen(fullfile(dr, [n '.f32'])), Inf, 'float32=>single'), sz(2), sz(1))');
fclose('all');
d = [regexprep(d, '[\\/]+$', '') filesep];
[stat, est] = charger_masques(d); M = false(sz);
for m = find(est(:, 1) == 1)'
    if iscell(stat), st = stat{m}; else, st = stat(m); end
    x = double(st.xpix(:)) + 1; y = double(st.ypix(:)) + 1;
    ok = x >= 1 & x <= sz(2) & y >= 1 & y <= sz(1); M(sub2ind(sz, y(ok), x(ok))) = true;
end
T = table();
for k = 1:numel(variantes)
    v = variantes{k};
    if ~isfile(fullfile(dr, [v '_red.f32'])), continue, end
    J = {lire([v '_red']), lire([v '_green']), lire([v '_blue'])}; fclose('all');
    a = cq_ajustement_brainbow(d, J);
    c = cellfun(@(x) mean(x(M)) / mean(x(~M)), J);
    T = [T; table(string(v), round(c(1), 3), round(c(2), 3), round(c(3), 3), round(a.pct_colle, 1), ...
        round(a.decal_med_px, 2), round(a.recouvr_med, 2), round(a.homog_med, 2), ...
        'VariableNames', {'recalage', 'contraste_R', 'contraste_V', 'contraste_B', 'pct_colle', 'decal_px', 'recouvr', 'homog'})]; %#ok<AGROW>
end
disp(T)
end
