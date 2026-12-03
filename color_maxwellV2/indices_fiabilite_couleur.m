function T = indices_fiabilite_couleur(dossier, n_boot, graine)
%% =========================================================================
%  INDICES_FIABILITE_COULEUR (2 déc., demandée par l'utilisateur)
%  Indices de fiabilité de la couleur MaxwellAuto de chaque cellule, pour
%  calibrer un score P(couleur juste) contre le GT (fiabilite_couleurs_GT).
%  Ne modifie RIEN : relit couleurs_details_Auto.mat (paramètres de fuite,
%  fond, classes) et refait les étapes 1-3 de colorcell_maxwellauto pour
%  avoir les pixels.
%  Indices (une ligne par cellule iscell = 1) :
%    marge        distance à la frontière du triangle (déjà dans details)
%    p_boot       part des tirages bootstrap des pixels du masque (n_boot)
%                 qui gardent la même classe (rejets d'intensité compris)
%    dist_anneau  distance dans le triangle entre la cellule et son anneau
%                 (3 à 8 px, hors ROI), corrigé comme la cellule
%    contraste    log(somme nette cellule / somme nette anneau)
%    contamination  max (somme voisine / somme cellule) des ROI qui touchent
%                 la cellule (masque élargi de 2 px) et d'une autre classe
%    dispersion   médiane de la distance des pixels à la couleur de la
%                 cellule, dans le triangle
%    log_somme    log de la somme nette R+V+B (après fond et poids)
%    n_pixels     pixels du masque érodé
%  =========================================================================
if nargin < 2 || isempty(n_boot), n_boot = 200; end
if nargin < 3 || isempty(graine), graine = 1; end
rng(graine);
d = [regexprep(char(dossier), '[\\/]+$', '') filesep];
det = load([d 'couleurs_details_Auto.mat']);
kgrb = det.params_fuite.k; bgrb = det.params_fuite.b;      % ordre vert rouge bleu
k = [kgrb(2) kgrb(1) kgrb(3)]; b0 = [bgrb(2) bgrb(1) bgrb(3)];   % -> [R V B]
fond = det.fond_image(:)';
poids = det.info_maxwell.poids; seuils = det.info_maxwell.seuils;
classe = det.classe_triangle(:);

% étapes 1-3 de colorcell_maxwellauto (sans écriture)
[red, red890, green, blue, calcium] = brainbow_image_read(d);
In = brainbow_image_processing(d, red, red890, green, blue, calcium);
[ar, ag, ab, ~, ~, ~] = image_alignment_multimodal(In);
[ar, ag, ab] = ajuster_canaux_masques(ar, ag, ab, d);
[R, G, B, Ca, Cmx, Cmy, Cx, Cy, ~, ~, ex] = ROI_extraction2(d, ar, ag, ab, In.calcium);
n = numel(R);
ecart_R = max(abs([R(:) G(:) B(:)] - [det.roi_red(:) det.roi_green(:) det.roi_blue(:)]), [], 'all');
taille = size(ab);
canaux = {ar, ag, ab, In.calcium};

% couleur de la cellule (telle que details)
Pc = [det.r(:) det.g(:) det.b(:)];
Dc = vers_triangle(Pc);
somme_c = det.info_maxwell.somme(:);

% anneau, corrigé comme la cellule
Va = [ex.R_fond ex.G_fond ex.B_fond];
[Pa, somme_a] = proportions(Va, ex.Ca_fond, k, b0, fond, poids);
dist_anneau = sqrt(sum((Dc - vers_triangle(Pa)).^2, 2));
dist_anneau(~(somme_a > 0)) = NaN;
contraste = log((somme_c + 1e-3) ./ (somme_a + 1e-3));

% bootstrap, dispersion
p_boot = nan(n, 1); dispersion = nan(n, 1);
for i = 1:n
    if ~(classe(i) >= 1 && classe(i) <= 6), continue, end
    idx = sub2ind(taille, Cmy{i}, Cmx{i}); np = numel(idx);
    X = zeros(np, 4);
    for c = 1:4, X(:, c) = canaux{c}(idx); end
    T_b = randi(np, np, n_boot);
    M = zeros(n_boot, 4);
    for c = 1:4, M(:, c) = median(reshape(X(T_b, c), np, n_boot), 1)'; end
    cl = classer_avec_rejets(M(:, 1:3), M(:, 4), k, b0, fond, poids, seuils);
    p_boot(i) = mean(cl == classe(i));
    [Pp, sp] = proportions(X(:, 1:3), X(:, 4), k, b0, fond, poids);
    ok = sp > 0;
    if any(ok)
        dispersion(i) = median(sqrt(sum((vers_triangle(Pp(ok, :)) - Dc(i, :)).^2, 2)));
    end
end

% voisines qui touchent, d'une autre classe
lab = zeros(taille);
for j = 1:n
    xj = max(1, min(Cx{j}, taille(2))); yj = max(1, min(Cy{j}, taille(1)));
    lab(sub2ind(taille, yj, xj)) = j;
end
contamination = zeros(n, 1);
se = strel('disk', 2);
for i = 1:n
    xi = max(1, min(Cx{i}, taille(2))); yi = max(1, min(Cy{i}, taille(1)));
    x0 = max(1, min(xi) - 3); x1 = min(taille(2), max(xi) + 3);
    y0 = max(1, min(yi) - 3); y1 = min(taille(1), max(yi) + 3);
    m = false(y1 - y0 + 1, x1 - x0 + 1);
    m(sub2ind(size(m), yi - y0 + 1, xi - x0 + 1)) = true;
    m = imdilate(m, se);
    L = lab(y0:y1, x0:x1);
    v = unique(L(m)); v = v(v > 0 & v ~= i);
    v = v(classe(v) >= 1 & classe(v) <= 6 & classe(v) ~= classe(i));
    if ~isempty(v), contamination(i) = max(somme_c(v)) / max(somme_c(i), 1e-3); end
end

cellule = (1:n)';
T = table(cellule, classe, det.colorcell(:), det.marge(:), p_boot, dist_anneau, contraste, ...
    contamination, dispersion, log(somme_c + 1e-3), ex.n_pixels(:), ...
    'VariableNames', {'cellule', 'classe_triangle', 'colorcell_auto', 'marge', 'p_boot', ...
    'dist_anneau', 'contraste', 'contamination', 'dispersion', 'log_somme', 'n_pixels'});
T.Properties.UserData = struct('ecart_max_valeurs_ROI', ecart_R, 'n_boot', n_boot, 'graine', graine);
end


function D = vers_triangle(P)
D = [P(:, 1) + P(:, 3) * 0.5, P(:, 3) * (sqrt(3) / 2)];
end


function [P, somme] = proportions(V, Ca, k, b0, fond, poids)
% V : [R V B] bruts, Ca : calcium ; fuite, fond, poids comme proportions_auto
V2 = max(0, V - (Ca(:) .* k + b0));
net = max(0, V2 - fond) .* poids;
somme = sum(net, 2);
P = net ./ (somme + 1e-6);
end


function cl = classer_avec_rejets(V, Ca, k, b0, fond, poids, seuils)
% rejets des étapes 4 et 6 (classe 8), puis classes 1-6 de color_classification
% (ep = 0, sans blanc), vectorisé
bas1 = max(V, [], 2) < 0.20;
V2 = max(0, V - (Ca(:) .* k + b0));
bas2 = max(V2, [], 2) < 0.15;
net = max(0, V2 - fond) .* poids;
s = sum(net, 2);
P = net ./ (s + 1e-6);
cl = classer_vec(P, seuils);
cl(bas1 | bas2 | ~(s > 0)) = 8;
end


function cl = classer_vec(P, seuils)
pR = P(:, 1); pG = P(:, 2); pB = P(:, 3);
cl = zeros(size(pR));
dR = pR > pG & pR > pB; dG = ~dR & pG > pR & pG > pB; dB = ~dR & ~dG;
% rouge dominant
s = dR & pG > pB; cl(s & pR - pG > seuils(1)) = 1; cl(s & pR - pG <= seuils(1)) = 4;
s = dR & ~(pG > pB); cl(s & pR - pB > seuils(1)) = 1; cl(s & pR - pB <= seuils(1)) = 5;
% vert dominant
s = dG & pR > pB; cl(s & pG - pR > seuils(2)) = 2; cl(s & pG - pR <= seuils(2)) = 4;
s = dG & ~(pR > pB); cl(s & pG - pB > seuils(2)) = 2; cl(s & pG - pB <= seuils(2)) = 6;
% bleu dominant
s = dB & pR > pG; cl(s & pB - pR > seuils(3)) = 3; cl(s & pB - pR <= seuils(3)) = 5;
s = dB & ~(pR > pG); cl(s & pB - pG > seuils(3)) = 3; cl(s & pB - pG <= seuils(3)) = 6;
cl(pR == 0 & pG == 0 & pB == 0) = 8;
end
