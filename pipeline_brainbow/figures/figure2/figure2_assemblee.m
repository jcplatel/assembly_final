function figure2_assemblee(opts)
%FIGURE2_ASSEMBLEE  Figure 2 de l'article : une assemblée et ses cellules
%   colorées (par défaut 443669_220614_plane0, assemblée 1, analyse
%   nocues\resultats_cascade75_mpd6, assemblées de consensus).
%
%   figure2_assemblee()                       % réglages par défaut
%   figure2_assemblee(struct('assemblee', 2)) % une autre assemblée
%
%   Écrit dans opts.dossier_sortie (défaut E:\Data\Aurelie\analysis\Final\figure\figure2) :
%     A_brainbow_champ        image Brainbow du champ (composite V2 recalée)
%     B_gcamp_champ           image moyenne GCaMP + toutes les ROI (contours)
%     C_assemblee_masques     masques de l'assemblée, couleur Brainbow de chaque cellule
%   en PNG (600 dpi) et PDF, plus (chaque nom porte le suffixe opts.version, ex. _v4)
%     figure2_donnees.mat     tout ce qu'il faut à figure2_montage.py, qui fait les
%                             panneaux D (traces), E (SCE dans le temps, façon
%                             Malvache 2016), F (composition) et le montage
%
%   Aucune donnée brute n'est modifiée : lecture seule dans E:\Data\Aurelie\data.

if nargin < 1, opts = struct(); end
def = struct( ...
    'dossier_analyse', 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6', ...
    'session',         '443669_220614_plane0_sans_indice', ...
    'dossier_s2p',     'E:\Data\Aurelie\data\nocues\443669\220614_plane0', ...
    'fichier_couleur', 'colorcell_MaxwellAuto.mat', ...
    'fichier_composite', 'compositecalcium_V2.tif', ...  % recalage V2 = celui des couleurs MaxwellAuto
    'assemblee',       1, ...
    'um_par_px',       1.377, ...
    'version',         'v6', ...     % suffixe des fichiers écrits (_v4) : une version ne remplace pas l'autre
    'fenetre_s',       90, ...       % durée des traces (panneau D) ; v3 : 30
    'repos_min',       0, ...        % part de repos minimale dans la fenêtre D ; v3 : 0.8
    'fenetre_E_s',     20, ...       % durée de chaque fenêtre du panneau E
    'n_fenetres_E',    3, ...
    'fichier_biais',   'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6\analyses\consensus_K8-14\agregation\champ_globale\resultats_biais_clonal.mat', ...  % panneau H
    'alpha',           0.05, ...
    'dossier_sortie',  'E:\Data\Aurelie\analysis\Final\figure\figure2');
f = fieldnames(def);
for k = 1:numel(f)
    if ~isfield(opts, f{k}), opts.(f{k}) = def.(f{k}); end
end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '..', 'utilitaires'), fullfile(ici, '..', '..', '3_clonal'));
if ~isfolder(opts.dossier_sortie), mkdir(opts.dossier_sortie); end
sortie = @(nom) fullfile(opts.dossier_sortie, avec_version(nom, opts.version));

%% 1. Chargement
dossier_sess = fullfile(opts.dossier_analyse, opts.session);
choix = load(fullfile(dossier_sess, 'choix_K.mat'), 'best_K');
if choix.best_K == 0
    fichier_asm = fullfile(dossier_sess, 'consensus', 'assemblees.mat');
else
    fichier_asm = fullfile(dossier_sess, sprintf('k%d', choix.best_K), 'assemblees.mat');
end
A   = load(fichier_asm, 'assemblyortho', 'PCl_final');
pre = load(fullfile(dossier_sess, 'pretraitement.mat'), 'DFF0', 'Race', 'TRace', 'Raster', 'sampling_rate', 'WinRest', 'speedsm', 'speed');
C   = load(fullfile(dossier_sess, 'clonal', 'stats_clonales.mat'), 'res');
a   = opts.assemblee;
membres = unique(A.assemblyortho{a}(:))';
actif_asm = A.PCl_final(a, :) > 0;              % SCE où l'assemblée est active
fs = pre.sampling_rate;

s2p = avec_separateur(opts.dossier_s2p);
[ox, oy, centres, calcium, ~, mx, my] = charger_geometrie(s2p);
S = load(fullfile(opts.dossier_s2p, opts.fichier_couleur), 'colorcell');
session = struct('dossier', dossier_sess, 'dossier_source', dossier_sess);
colorcell = couleurs_sans_doublons(double(S.colorcell(:)), session);   % comme l'étape 3
NCell = numel(colorcell);
assert(NCell == size(pre.Race, 1), 'Couleurs (%d) et cellules (%d) ne correspondent pas', NCell, size(pre.Race, 1));

% Image Brainbow : canaux 1-3 = R, V, B (canal 4 = calcium)
fc = fullfile(opts.dossier_s2p, opts.fichier_composite);
rgb = zeros([size(calcium), 3]);
for c = 1:3
    rgb(:, :, c) = etirer(double(imread(fc, c)), [0.5 99.7]);
end
img_ca = etirer(double(calcium), [0.5 99.8]);

%% 2. Couleurs et ordre des cellules
% codes : 1 R, 2 V, 3 B, 4 J (RV), 5 M (RB), 6 C (VB), 8 non colorée
noms_coul  = {'rouge', 'vert', 'bleu', 'jaune', 'magenta', 'cyan', '', 'non colorée'};
pur        = [1 0 0; 0 1 0; 0 0 1; 1 1 0; 1 0 1; 0 1 1; 1 1 1; 0 0 0];        % sur les images
fonce      = [0.85 0 0; 0 0.60 0.10; 0.10 0.25 0.95; 0.85 0.65 0; 0.75 0 0.75; ...
              0 0.65 0.75; 0.5 0.5 0.5; 0.45 0.45 0.45];                       % sur fond blanc
ordre_coul = [1 4 5 3 6 2 8];
cc = colorcell(membres); cc(~ismember(cc, 1:6)) = 8;
part_asm = sum(pre.Race(membres, actif_asm) > 0, 2);    % participations aux SCE de l'assemblée
cle = arrayfun(@(x) find(ordre_coul == x), cc(:));
[~, o] = sortrows([cle, -part_asm(:)]);
membres = membres(o); cc = cc(o); part_asm = part_asm(o); %#ok<NASGU>
nM = numel(membres);

%% 3. Fenêtres de temps
T = size(pre.DFF0, 2);
repos = false(1, T); repos(pre.WinRest) = true;
t_sce = pre.TRace(actif_asm);
% D : fenêtre de opts.fenetre_s, au repos (>= opts.repos_min), la plus riche en SCE de l'assemblée
L = round(opts.fenetre_s * fs);
debuts = 1:round(fs / 2):max(1, T - L);
nb = arrayfun(@(d) sum(t_sce >= d & t_sce < d + L), debuts);
frac_repos = arrayfun(@(d) mean(repos(d:d + L - 1)), debuts);
nb(frac_repos < opts.repos_min) = -1;
[~, ib] = max(nb); d0 = debuts(ib);
fen = d0:min(T, d0 + L - 1);
fprintf('Assemblée %d : %d cellules, %d SCE actives sur %d ; fenêtre D %.1f-%.1f s (%d activations, %.0f %% de repos)\n', ...
    a, nM, sum(actif_asm), numel(actif_asm), (d0-1)/fs, (fen(end)-1)/fs, nb(ib), 100 * frac_repos(ib));
% E : opts.n_fenetres_E fenêtres de opts.fenetre_E_s, les plus riches en SCE
% d'assemblées (au moins une de l'assemblée a), sans chevauchement
LE = round(opts.fenetre_E_s * fs);
t_asm_tous = pre.TRace(any(A.PCl_final > 0, 1));
debE = 1:round(fs / 2):max(1, T - LE);
score = arrayfun(@(d) sum(t_asm_tous >= d & t_asm_tous < d + LE), debE);
score(arrayfun(@(d) ~any(t_sce >= d & t_sce < d + LE), debE)) = -1;
fenE = zeros(1, 0);
for k = 1:opts.n_fenetres_E
    [mx_s, i] = max(score);
    if mx_s < 1, break; end
    fenE(end + 1) = debE(i); %#ok<AGROW>
    score(abs(debE - debE(i)) < LE + round(5 * fs)) = -1;   % >= 5 s entre deux fenêtres
end
fenE = sort(fenE);
fprintf('Fenêtres E (s) : %s\n', mat2str(round((fenE - 1) / fs, 1)));

%% 4. Images (A à C) ; les panneaux D à F sont faits par figure2_montage.py
% A. Brainbow
fig = figure('Visible', 'off', 'Color', 'k', 'Units', 'centimeters', 'Position', [2 2 8 8]);
ax = axes(fig, 'Position', [0 0 1 1]); image(ax, rgb); axis(ax, 'image', 'off'); hold(ax, 'on');
barre_echelle(ax, size(rgb), opts.um_par_px, 100, 'w');
exporter(fig, sortie('A_brainbow_champ'), 'k');
imwrite(uint8(255 * rgb), sortie('A_brainbow_champ_brut.tif'));

% B. GCaMP + toutes les ROI
fig = figure('Visible', 'off', 'Color', 'k', 'Units', 'centimeters', 'Position', [2 2 8 8]);
ax = axes(fig, 'Position', [0 0 1 1]); imagesc(ax, img_ca); colormap(ax, gray); axis(ax, 'image', 'off'); hold(ax, 'on');
for n = 1:NCell, contour_roi(ax, ox{n}, oy{n}, [1 1 1], 0.35, 0.4); end
barre_echelle(ax, size(img_ca), opts.um_par_px, 100, 'w');
exporter(fig, sortie('B_gcamp_champ'), 'k');

% C. Masques de l'assemblée (pixels suite2p), couleur Brainbow
lab = zeros(size(calcium));                        % étiquette de chaque pixel (0 = rien)
for n = [setdiff(1:NCell, membres), membres]      % membres en dernier : jamais recouverts
    ok = mx{n} >= 1 & mx{n} <= size(lab, 2) & my{n} >= 1 & my{n} <= size(lab, 1);
    lab(sub2ind(size(lab), my{n}(ok), mx{n}(ok))) = n;
end
fig = figure('Visible', 'off', 'Color', 'k', 'Units', 'centimeters', 'Position', [2 2 8 8]);
ax = axes(fig, 'Position', [0 0 1 1]); imagesc(ax, 0.55 * img_ca); colormap(ax, gray); clim(ax, [0 1]);
axis(ax, 'image', 'off'); hold(ax, 'on');
for n = 1:NCell
    if ~ismember(n, membres), contour_roi(ax, ox{n}, oy{n}, [1 1 1], 0.25, 0.3); end
end
over = zeros([size(lab), 3]); alpha = zeros(size(lab));
for i = 1:nM
    m = lab == membres(i);
    for c = 1:3, tmp = over(:, :, c); tmp(m) = pur(cc(i), c); over(:, :, c) = tmp; end
    alpha(m) = 1;
end
image(ax, over, 'AlphaData', alpha);
for i = 1:nM, contour_roi(ax, ox{membres(i)}, oy{membres(i)}, [1 1 1], 1, 0.6); end
barre_echelle(ax, size(lab), opts.um_par_px, 100, 'w');
exporter(fig, sortie('C_assemblee_masques'), 'k');

%% 5. Données pour le montage Python
% D : traces, transients détectés (Raster), vitesse, repos
X = double(pre.DFF0(membres, fen));
[ri, fi] = find(pre.Raster(membres, fen) > 0);
sce_fen = pre.TRace(actif_asm & pre.TRace >= fen(1) & pre.TRace <= fen(end));
% pics de recrutement : pour chaque SCE de l'assemblée dans la fenêtre, chaque
% membre recruté (Race) -> maximum de dF/F0 entre la SCE et +0,5 s
k_fen = find(actif_asm & pre.TRace >= fen(1) & pre.TRace <= fen(end));
pk_l = []; pk_f = [];
for k = k_fen(:)'
    rec = find(pre.Race(membres, k) > 0);
    zone = pre.TRace(k):min(fen(end), pre.TRace(k) + round(0.5 * fs));
    for r = rec(:)'
        [~, j] = max(pre.DFF0(membres(r), zone));
        pk_l(end + 1) = r; pk_f(end + 1) = zone(j); %#ok<AGROW>
    end
end
% E : cellules de toutes les assemblées (assemblée, puis couleur, puis participation)
nA = numel(A.assemblyortho);
cellE = zeros(0, 1); asmE = zeros(0, 1);
for k = 1:nA
    mk = unique(A.assemblyortho{k}(:));
    mk = mk(~ismember(mk, cellE));
    ck = colorcell(mk); ck(~ismember(ck, 1:6)) = 8;
    cle_k = arrayfun(@(x) find(ordre_coul == x), ck(:));
    [~, ok] = sortrows([cle_k, -sum(pre.Race(mk, A.PCl_final(k, :) > 0) > 0, 2)]);
    cellE = [cellE; mk(ok)]; asmE = [asmE; k * ones(numel(mk), 1)]; %#ok<AGROW>
end
coulE = colorcell(cellE); coulE(~ismember(coulE, 1:6)) = 8;
[rE, sE] = find(pre.Race(cellE, :) > 0);
% pics détectés de ces cellules : début de chaque transient (cascade marque
% plusieurs images de suite pour un même événement)
Rb = full(pre.Raster(cellE, :) > 0);
[rP, fP] = find(Rb & ~[false(numel(cellE), 1), Rb(:, 1:end-1)]);
% composition : assemblée contre champ (cellules colorées seulement)
comp_asm  = arrayfun(@(c) sum(cc == c), 1:6);
cc_champ  = colorcell(ismember(colorcell, 1:6));
comp_chmp = arrayfun(@(c) sum(cc_champ == c), 1:6);

res = C.res;
p_minp = res.p_minp(a);
donnees = struct();
donnees.session      = opts.session;
donnees.version      = opts.version;
donnees.assemblee    = a;
donnees.rgb          = single(rgb);
donnees.calcium      = single(img_ca);
donnees.labels       = int32(lab);              % 0 = fond, n = cellule n (numérotation MATLAB)
donnees.membres      = membres(:);              % ordre d'affichage (par couleur)
donnees.couleur_membres = cc(:);
donnees.colorcell    = colorcell(:);
donnees.contours_x   = ox;  donnees.contours_y = oy;
donnees.centres      = centres;
donnees.dff_fenetre  = single(X);                % brut ; lissage éventuel dans le montage
donnees.t_fenetre    = ((fen(:) - d0) / fs);
donnees.transients_cellule = ri(:);              % ligne dans membres
donnees.transients_t = (fi(:) - 1) / fs;         % s depuis le début de la fenêtre
donnees.vitesse_fenetre = double(pre.speedsm(fen));
donnees.repos_fenetre = double(repos(fen));
donnees.sce_fenetre_s = (sce_fen(:) - d0) / fs;
donnees.pics_sce_ligne = pk_l(:);               % ligne dans membres
donnees.pics_sce_t = (pk_f(:) - d0) / fs;        % s depuis le début de la fenêtre
donnees.debut_fenetre_s = (d0 - 1) / fs;
donnees.E_cellules   = cellE;  donnees.E_assemblee = asmE;  donnees.E_couleur = coulE;
donnees.E_points_ligne = rE(:); donnees.E_points_sce = sE(:);
donnees.E_pics_ligne = rP(:);   donnees.E_pics_t = (fP(:) - 1) / fs;
donnees.TRace_s      = (pre.TRace(:) - 1) / fs;
% H : biais clonal de toutes les assemblées testables, par animal (étape 4, rien de recalculé)
B = load(opts.fichier_biais, 'R', 'bilan');
TB = B.R.testable; sigB = TB & B.R.p_minp < opts.alpha;
tauxB = B.R.taux_nul; tauxB(isnan(tauxB)) = 0;
[animaux, ~, iaB] = unique(B.R.animal);
garde = arrayfun(@(k) any(TB & iaB == k), 1:numel(animaux));
donnees.H_animaux = char(animaux(garde));
donnees.H_n_sig   = arrayfun(@(k) sum(sigB & iaB == k), find(garde))';
donnees.H_n_test  = arrayfun(@(k) sum(TB & iaB == k), find(garde))';
donnees.H_attendu = arrayfun(@(k) 100 * mean(tauxB(TB & iaB == k)), find(garde))';
donnees.H_attendu_tot = 100 * mean(tauxB(TB));
donnees.H_p_glmm  = B.bilan.p_glmm;
donnees.H_OR      = [B.bilan.OR B.bilan.OR_ic(:)'];
donnees.H_alpha   = opts.alpha;
donnees.duree_s      = T / fs;                  % durée du film (raster complet)
donnees.vitesse_film = single(pre.speedsm(:));   % vitesse sur tout le film
donnees.vitesse_brute_film = single(pre.speed(:));   % vitesse brute (non lissée)
donnees.repos_film   = uint8(repos(:));
donnees.fs           = fs;
donnees.PCl_final    = double(A.PCl_final > 0);  % assemblées x SCE
donnees.E_debuts_s   = (fenE(:) - 1) / fs;
donnees.E_duree_s    = opts.fenetre_E_s;
donnees.n_sce_asm    = sum(actif_asm);
donnees.n_sce_total  = numel(actif_asm);
donnees.comp_asm     = comp_asm;  donnees.comp_champ = comp_chmp;
donnees.p_minp       = p_minp;
donnees.n_total      = res.n_total(a);  donnees.n_colorees = res.n_colorees(a);
donnees.um_par_px    = opts.um_par_px;
donnees.fs           = fs;
donnees.pur = pur; donnees.fonce = fonce; donnees.ordre_coul = ordre_coul;
donnees.noms_coul = noms_coul;
save(sortie('figure2_donnees.mat'), '-struct', 'donnees', '-v7');
fprintf('p_min-p = %.2g ; composition (R V B J M C) assemblée %s, champ %s\n', p_minp, mat2str(comp_asm), mat2str(comp_chmp));
fprintf('Fichiers écrits dans %s\n', opts.dossier_sortie);
end


function J = etirer(I, pc)
% Contraste : percentiles pc(1)-pc(2) -> 0-1
lim = prctile(I(:), pc);
J = min(max((I - lim(1)) / max(diff(lim), eps), 0), 1);
end

function contour_roi(ax, x, y, col, alpha, lw)
try, k = convhull(x, y); catch, k = 1:numel(x); end
plot(ax, x(k), y(k), '-', 'Color', [col alpha], 'LineWidth', lw);
end

function barre_echelle(ax, taille, um_px, um, col)
L = um / um_px; x0 = taille(2) - 20 - L; y0 = taille(1) - 20;
plot(ax, [x0, x0 + L], [y0 y0], '-', 'Color', col, 'LineWidth', 2.5);
end

function exporter(fig, base, fond)
if strcmp(fond, 'k'), bg = 'black'; else, bg = 'white'; end
exportgraphics(fig, [base '.png'], 'Resolution', 600, 'BackgroundColor', bg);
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector', 'BackgroundColor', bg);
close(fig)
end


function nom = avec_version(nom, version)
% 'A_brainbow_champ' -> 'A_brainbow_champ_v4' ; 'x.mat' -> 'x_v4.mat'
if isempty(version), return; end
[~, base, ext] = fileparts(nom);
nom = [base '_' version ext];
end
