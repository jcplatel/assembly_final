function [T, P] = cq_coherence_couleurs(T, C, o)
%CQ_COHERENCE_COULEURS  Les couleurs sont-elles cohérentes ?
%  Proportions (6 couleurs) de chaque session contre :
%    plan   : autres sessions du même animal ET du même plan
%    animal : autres sessions du même animal
%    global : moyenne des AUTRES animaux (chaque animal compte pour un)
%  ecart_x = demi-somme des différences absolues (points de %) ; exces_x =
%  ecart_x moins l'écart dû au seul nombre de cellules (95e percentile de
%  tirages multinomiaux ; 0 au minimum). Les cellules d'un même plan sont en
%  partie les mêmes d'un jour à l'autre : pour plan et animal, exces est donc
%  plutôt trop indulgent.
%  Cellule par cellule (P : une ligne par paire de sessions du même plan) :
%  meanImg recalées (translation), centres appariés (plus proches voisins
%  mutuels, rayon_px), accord de couleur parmi les cellules colorées dans
%  les deux sessions, contre l'accord attendu au hasard. images_identiques :
%  même image rouge dans les deux sessions (la cohérence est alors acquise
%  d'avance et ne prouve rien).
n = height(T);
K = zeros(n, 6);
for s = 1:n, for k = 1:6, K(s, k) = sum(C{s}.coul == k); end, end
[an, ~, ia] = unique(T.id_animal); nA = numel(an);
Pa = nan(nA, 6);
for a = 1:nA
    x = K(ia == a, :); x = x(sum(x, 2) > 0, :); Pa(a, :) = mean(x ./ sum(x, 2), 1);
end
for x = {'plan', 'animal', 'global'}
    T.(['ecart_' x{1}]) = nan(n, 1); T.(['exces_' x{1}]) = nan(n, 1);
end
rng(1);
for s = 1:n
    if sum(K(s, :)) < 10, continue; end
    autres = (1:n)' ~= s & ia == ia(s);
    mp = autres & strcmp(T.id_champ, T.id_champ{s});
    if any(mp), [T.ecart_plan(s), T.exces_plan(s)] = ecart(K(s, :), sum(K(mp, :), 1), o.n_tirages); end
    if any(autres), [T.ecart_animal(s), T.exces_animal(s)] = ecart(K(s, :), sum(K(autres, :), 1), o.n_tirages); end
    g = mean(Pa(setdiff(1:nA, ia(s)), :), 1, 'omitnan');
    [T.ecart_global(s), T.exces_global(s)] = ecart(K(s, :), g, o.n_tirages);
end

%% Cellule par cellule
noms = {'animal', 'champ', 'session_1', 'session_2', 'dx', 'dy', 'pic', 'n_appariees', ...
    'pct_appariees', 'n_colorees_2', 'accord_pct', 'accord_hasard_pct', 'images_identiques'};
L = cell(0, numel(noms));
for s = 1:n
    for t = s+1:n
        if ia(s) ~= ia(t) || ~strcmp(T.id_champ{s}, T.id_champ{t}) || ~isequal(size(C{s}.meanImg), size(C{t}.meanImg)) ...
                || abs(T.um_par_px(s) - T.um_par_px(t)) > 0.01, continue; end
        [dec, force] = cq_decalage(double(C{t}.meanImg), double(C{s}.meanImg));
        D = hypot(C{s}.cx - (C{t}.cx - dec(1))', C{s}.cy - (C{t}.cy - dec(2))');
        [d1, j] = min(D, [], 2); [~, i2] = min(D, [], 1);
        ap = find(d1 <= o.rayon_px & i2(j)' == (1:numel(j))');
        c1 = C{s}.coul; c2 = C{t}.coul; nap = numel(ap); ac = NaN; ha = NaN; nc = 0;
        if numel(c1) == numel(C{s}.cx) && numel(c2) == numel(C{t}.cx)
            u = c1(ap); w = c2(j(ap)); ok = u >= 1 & u <= 6 & w >= 1 & w <= 6; u = u(ok); w = w(ok); nc = numel(u);
            if nc > 0
                ac = 100 * mean(u == w);
                ha = 100 * sum(arrayfun(@(k) mean(u == k) * mean(w == k), 1:6));
            end
        end
        im = ~isempty(C{s}.rouge) && isequal(C{s}.rouge, C{t}.rouge);
        L(end+1, :) = {T.id_animal{s}, T.id_champ{s}, T.nom{s}, T.nom{t}, dec(1), dec(2), force, nap, ...
            100 * nap / min(numel(C{s}.cx), numel(C{t}.cx)), nc, ac, ha, double(im)}; %#ok<AGROW>
    end
end
P = cell2table(L, 'VariableNames', noms);
% par session : médiane des paires du même champ (>= 40 % appariées, >= 20 colorées)
T.accord_couleur_pct = nan(n, 1); T.accord_hasard_pct = nan(n, 1); T.n_sessions_meme_champ = zeros(n, 1);
T.n_images_identiques = zeros(n, 1);
if isempty(P), return; end
bon = P.pct_appariees >= 40 & P.n_colorees_2 >= 20;
for s = 1:n
    moi = strcmp(P.session_1, T.nom{s}) | strcmp(P.session_2, T.nom{s});
    T.n_images_identiques(s) = sum(moi & P.images_identiques == 1);
    T.n_sessions_meme_champ(s) = sum(moi & bon);
    garde = moi & bon & P.images_identiques == 0;
    if any(garde)
        T.accord_couleur_pct(s) = median(P.accord_pct(garde));
        T.accord_hasard_pct(s) = median(P.accord_hasard_pct(garde));
    end
end
end


function [e, x] = ecart(a, b, n)
% b : comptes, ou proportions (somme = 1 : référence sans bruit)
pa = a / sum(a); pb = b / sum(b); e = 50 * sum(abs(pa - pb));
Na = sum(a); Nb = sum(b);
if Nb <= 1.001
    A = mnrnd(Na, pb, n) / Na; B = repmat(pb, n, 1);
else
    p0 = (a + b) / (Na + Nb);
    A = mnrnd(Na, p0, n) / Na; B = mnrnd(Nb, p0, n) / Nb;
end
x = max(0, e - prctile(50 * sum(abs(A - B), 2), 95));
end
