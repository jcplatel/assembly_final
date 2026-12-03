function figure2_peri_SCE(opts)
%FIGURE2_PERI_SCE  Activité de tout le champ autour de chacune des SCE d'une
%   assemblée (par défaut ± 10 s, 443669_220614_plane0, assemblée 1).
%
%   figure2_peri_SCE()
%   figure2_peri_SCE(struct('assemblee', 2, 'demi_fenetre_s', 5))
%
%   Lignes (cellules), de haut en bas, séparées par un trait noir :
%     1. les membres de l'assemblée étudiée (par couleur Brainbow, puis participation)
%     2. les membres de chacune des autres assemblées (par couleur)
%     3. le reste du champ : cellules dans aucune assemblée (par couleur)
%   Les ROI retirées à l'étape 1 (doublons, tailles) ne sont pas montrées.
%   À gauche de chaque carte : colonne 1 = couleur Brainbow de la cellule (toujours) ;
%   colonne 2 = noir si la cellule est recrutée dans cette SCE (Race).
%   Bande du haut : noir = course, gris = hors de l'enregistrement. Pointillé = SCE.
%
%   Écrit dans <dossier_sortie>\peri_SCE\assemblee_<N>\ (PNG 300 dpi + PDF) :
%     peri_SCE_toutes      une carte dF/F0 (cellules x temps) par SCE
%     peri_SCE_zoom        la même chose sur +/- opts.zoom_s (défaut 2 s)
%     peri_SCE_moyenne     carte moyenne, et dF/F0 moyen (ligne de base retirée) par
%                          groupe : assemblée / autres assemblées / reste du champ,
%                          recrutées ou non
%     peri_SCE_donnees.mat les fenêtres (cellules x temps x SCE)

if nargin < 1, opts = struct(); end
def = struct( ...
    'dossier_analyse', 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6', ...
    'session',         '443669_220614_plane0_sans_indice', ...
    'dossier_s2p',     'E:\Data\Aurelie\data\nocues\443669\220614_plane0', ...
    'fichier_couleur', 'colorcell_MaxwellAuto.mat', ...
    'assemblee',       1, ...
    'demi_fenetre_s',  10, ...
    'clim',            [-0.1 0.6], ...     % échelle dF/F0 des cartes
    'clim_moyenne',    [-0.02 0.25], ...   % échelle dF/F0 de la carte moyenne
    'version',         '', ...             % suffixe des noms de fichiers (ex. 'v2' -> peri_SCE_moyenne_v2)
    'zoom_s',          2, ...              % demi-fenêtre de la vue zoomée
    'base_s',          [-2 -0.5], ...      % ligne de base des courbes moyennes
    'n_colonnes',      10, ...
    'dossier_sortie',  'E:\Data\Aurelie\analysis\Final\figure\figure2');
f = fieldnames(def);
for k = 1:numel(f)
    if ~isfield(opts, f{k}), opts.(f{k}) = def.(f{k}); end
end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '..', 'utilitaires'));
dossier_out = fullfile(opts.dossier_sortie, 'peri_SCE', sprintf('assemblee_%d', opts.assemblee));
if ~isfolder(dossier_out), mkdir(dossier_out); end
if isempty(opts.version), suffixe = ''; else, suffixe = ['_' opts.version]; end

%% Chargement
dossier_sess = fullfile(opts.dossier_analyse, opts.session);
choix = load(fullfile(dossier_sess, 'choix_K.mat'), 'best_K');
if choix.best_K == 0
    fichier_asm = fullfile(dossier_sess, 'consensus', 'assemblees.mat');
else
    fichier_asm = fullfile(dossier_sess, sprintf('k%d', choix.best_K), 'assemblees.mat');
end
A   = load(fichier_asm, 'assemblyortho', 'PCl_final');
pre = load(fullfile(dossier_sess, 'pretraitement.mat'), 'DFF0', 'Race', 'TRace', 'sampling_rate', 'WinRest', 'diagnostic');
S   = load(fullfile(opts.dossier_s2p, opts.fichier_couleur), 'colorcell');
session = struct('dossier', dossier_sess, 'dossier_source', dossier_sess);
colorcell = couleurs_sans_doublons(double(S.colorcell(:)), session);
a  = opts.assemblee;
fs = pre.sampling_rate;
[NCell, T] = size(pre.DFF0);
repos = false(1, T); repos(pre.WinRest) = true;
actif = find(A.PCl_final(a, :) > 0);
nS = numel(actif);

% ROI retirées à l'étape 1 (doublons, tailles) : pas montrées
retirees = zeros(1, 0);
dg = pre.diagnostic;
for champ = {'doublons', 'tailles_roi'}
    if isfield(dg, champ{1}) && isfield(dg.(champ{1}), 'retirees')
        retirees = [retirees, dg.(champ{1}).retirees(:)']; %#ok<AGROW>
    end
end

%% Lignes : assemblée étudiée, autres assemblées, reste du champ
fonce = [0.85 0 0; 0 0.60 0.10; 0.10 0.25 0.95; 0.85 0.65 0; 0.75 0 0.75; ...
         0 0.65 0.75; 0.5 0.5 0.5; 0.78 0.78 0.78];
ordre_coul = [1 4 5 3 6 2 8];
coul = colorcell; coul(~ismember(coul, 1:6)) = 8;
nA = numel(A.assemblyortho);
deja = zeros(0, 1);
blocs = {};  noms_blocs = {};
for k = [a, setdiff(1:nA, a)]
    mk = setdiff(unique(A.assemblyortho{k}(:)), [deja; retirees(:)]);
    blocs{end + 1} = ordonner(mk, coul, ordre_coul, pre.Race(:, actif)); %#ok<AGROW>
    noms_blocs{end + 1} = sprintf('asm %d', k); %#ok<AGROW>
    deja = [deja; mk(:)]; %#ok<AGROW>
end
reste = setdiff((1:NCell)', [deja; retirees(:)]);
blocs{end + 1} = ordonner(reste, coul, ordre_coul, pre.Race(:, actif));
noms_blocs{end + 1} = 'not in assembly';
lignes = vertcat(blocs{:});
taille_blocs = cellfun(@numel, blocs);
bord = cumsum(taille_blocs) + 0.5;               % limites des blocs
groupe = repelem(1:numel(blocs), taille_blocs)'; % 1 = assemblée étudiée, end = reste
cc = coul(lignes);
nL = numel(lignes);

%% Fenêtres autour de chaque SCE
h = round(opts.demi_fenetre_s * fs);
lags = -h:h; t = lags / fs;
W = nan(nL, numel(lags), nS, 'single');
R = nan(numel(lags), nS);                      % repos dans la fenêtre
P = false(nL, nS);                             % recrutement (Race)
for s = 1:nS
    k = actif(s);
    idx = pre.TRace(k) + lags;
    ok = idx >= 1 & idx <= T;
    W(:, ok, s) = pre.DFF0(lignes, idx(ok));
    R(ok, s) = repos(idx(ok));
    P(:, s) = pre.Race(lignes, k) > 0;
end
fprintf('Assemblée %d : %d SCE ; %d cellules montrées (%s)\n', a, nS, nL, ...
    strjoin(arrayfun(@(i) sprintf('%s %d', noms_blocs{i}, taille_blocs(i)), 1:numel(blocs), 'uni', 0), ', '));
for g = [1, numel(blocs)]
    fprintf('   %s : recrutées par SCE, médiane %d\n', noms_blocs{g}, median(sum(P(groupe == g, :))));
end

%% 1. Une carte par SCE : fenêtre entière, puis zoom (le recrutement dure ~0,3 s)
nc = opts.n_colonnes; nr = ceil(nS / nc);
cm = parula(256);
for vue = 1:2
    if vue == 1
        sel = true(size(t)); nom = 'peri_SCE_toutes';
    else
        sel = abs(t) <= opts.zoom_s + 1e-9; nom = 'peri_SCE_zoom';
    end
    fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 3.8 * nc + 3, 9 * nr + 2]);
    tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
    for s = 1:nS
        ax = nexttile(tl);
        carte_SCE(ax, W(:, sel, s), P(:, s), R(sel, s), t(sel), cc, fonce, bord, opts.clim, cm);
        title(ax, sprintf('SCE %d  t = %.1f s  (%d/%d)', actif(s), (pre.TRace(actif(s)) - 1) / fs, ...
            sum(P(groupe == 1, s)), taille_blocs(1)), 'FontSize', 6, 'FontWeight', 'normal');
        if mod(s - 1, nc) == 0, etiqueter_blocs(ax, bord, noms_blocs); end
        if s > nS - nc, xlabel(ax, 'time from SCE (s)', 'FontSize', 6); end
    end
    cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = '\DeltaF/F_0'; cb.FontSize = 6;
    title(tl, sprintf(['dF/F0 of the whole field around each of the %d SCEs of assembly %d (%s%.0f s). ' ...
        'Left: cell color, then black = recruited in this SCE. Top: black = running. ' ...
        'Title: recruited / members of assembly %d'], nS, a, char(177), max(t(sel)), a), 'FontSize', 8);
    exporter(fig, fullfile(dossier_out, [nom suffixe]));
end

%% 2. Moyenne
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 22 12]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');
ax = nexttile(tl);
carte_SCE(ax, mean(W, 3, 'omitnan'), mean(P, 2), mean(R, 2, 'omitnan'), t, cc, fonce, bord, opts.clim_moyenne, cm);
etiqueter_blocs(ax, bord, noms_blocs);
title(ax, sprintf('mean over the %d SCEs of assembly %d', nS, a), 'FontSize', 7);
xlabel(ax, 'time from SCE (s)');
cb = colorbar(ax); cb.Label.String = '\DeltaF/F_0'; cb.FontSize = 6;

ax = nexttile(tl); hold(ax, 'on');
base = t >= opts.base_s(1) & t <= opts.base_s(2);
cats = {groupe == 1, groupe > 1 & groupe < numel(blocs), groupe == numel(blocs)};
noms_cats = {sprintf('assembly %d', a), 'other assemblies', 'not in assembly'};
cols = [0.85 0 0; 0.2 0.4 0.9; 0.3 0.3 0.3];
hl = gobjects(0); lg = {};
for c = 1:3
    for recrute = [true false]
        Wc = W(cats{c}, :, :); Pc = P(cats{c}, :);
        X = reshape(permute(Wc, [2 1 3]), numel(lags), []);
        X = double(X(:, Pc(:) == recrute));
        if isempty(X), continue; end
        m = mean(X, 2, 'omitnan'); m = m - mean(m(base));
        if recrute, st = '-'; lab = 'recruited'; else, st = '--'; lab = 'not recruited'; end
        hl(end + 1) = plot(ax, t, m, st, 'Color', cols(c, :), 'LineWidth', 1); %#ok<AGROW>
        lg{end + 1} = sprintf('%s, %s (n = %d)', noms_cats{c}, lab, size(X, 2)); %#ok<AGROW>
    end
end
xline(ax, 0, ':k'); yline(ax, 0, '-', 'Color', [0.8 0.8 0.8]);
legend(ax, hl, lg, 'Box', 'off', 'FontSize', 6, 'Location', 'northeast');
xlabel(ax, 'time from SCE (s)'); ylabel(ax, sprintf('mean \\DeltaF/F_0 - baseline (%g to %g s)', opts.base_s));
set(ax, 'TickDir', 'out', 'FontSize', 7); xlim(ax, [-3 3]);
title(ax, 'cell x SCE pairs', 'FontSize', 7);
exporter(fig, fullfile(dossier_out, ['peri_SCE_moyenne' suffixe]));

% chiffres clés : pic (+0,1 à +0,3 s) moins ligne de base, par catégorie
pic = t >= 0.05 & t <= 0.35;
for c = 1:3
    for recrute = [true false]
        X = reshape(permute(W(cats{c}, :, :), [2 1 3]), numel(lags), []);
        X = double(X(:, P(cats{c}, :) == recrute));
        d = mean(X(pic, :), 1, 'omitnan') - mean(X(base, :), 1, 'omitnan');
        fprintf('   %-18s recrutées=%d : hausse moyenne %.3f (n = %d)\n', noms_cats{c}, recrute, mean(d, 'omitnan'), size(X, 2));
    end
end

save(fullfile(dossier_out, ['peri_SCE_donnees' suffixe '.mat']), 'W', 'P', 'R', 't', 'lignes', 'groupe', 'noms_blocs', ...
    'cc', 'actif', 'opts', '-v7');
fprintf('Fichiers écrits dans %s\n', dossier_out);
end


function c = ordonner(cellules, coul, ordre_coul, Race_asm)
% par couleur (ordre de la figure), puis participation aux SCE de l'assemblée
cellules = cellules(:);
if isempty(cellules), c = cellules; return; end
cle = arrayfun(@(x) find(ordre_coul == x), coul(cellules));
[~, o] = sortrows([cle(:), -sum(Race_asm(cellules, :) > 0, 2)]);
c = cellules(o);
end

function carte_SCE(ax, M, part, rep, t, cc, fonce, bord, clim_, cm)
% Carte cellules x temps ; à gauche : couleur de la cellule, puis recrutement ;
% bande repos en haut
nL = size(M, 1); dt = t(2) - t(1);
set(ax, 'Color', [0.7 0.7 0.7]);
imagesc(ax, t, 1:nL, M, 'AlphaData', ~isnan(M)); clim(ax, clim_); colormap(ax, cm); hold(ax, 'on');
lw = 0.05 * (t(end) - t(1));
x_rec = t(1) - dt / 2 - lw / 2 - 0.2 * lw;       % colonne recrutement
x_col = x_rec - 1.2 * lw;                        % colonne couleur
% deux colonnes dans une seule image (largeur d'un pixel = écart entre les colonnes)
gauche = cat(2, reshape(fonce(cc, :), nL, 1, 3), repmat(1 - part(:), [1 1 3]));   % noir = recrutée (moyenne : gris)
image(ax, [x_col x_rec], [1 nL], gauche);
bande = repmat(reshape(1 - rep(:)', 1, [], 1), [1 1 3]);
bande(isnan(bande)) = 0.7;
image(ax, t, -0.02 * nL, bande);
plot(ax, [0 0], [0.5 nL + 0.5], 'w:', 'LineWidth', 0.8);
for b = bord(1:end-1), plot(ax, [x_col - lw / 2, t(end) + dt / 2], [b b], 'k-', 'LineWidth', 0.8); end
set(ax, 'YDir', 'reverse', 'FontSize', 6, 'TickDir', 'out', 'YTick', [], 'Box', 'off');
xlim(ax, [x_col - lw / 2, t(end) + dt / 2]); ylim(ax, [-0.04 * nL, nL + 0.5]);
end

function etiqueter_blocs(ax, bord, noms)
debut = [0.5, bord(1:end-1)];
set(ax, 'YTick', (debut + bord) / 2, 'YTickLabel', noms, 'TickLength', [0 0]);
end

function exporter(fig, base)
exportgraphics(fig, [base '.png'], 'Resolution', 300);
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
close(fig)
end
