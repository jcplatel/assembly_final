function comparer_neuropile(opts)
%COMPARER_NEUROPILE  Compare plusieurs corrections du neuropile suite2p sur une
%   session : traces d'exemple, PSTH autour des SCE par groupe, et neuropile
%   lui-même autour des SCE. Les SCE et les assemblées ne sont PAS recalculées
%   (mêmes TRace, Race, assemblées que la détection actuelle) : on isole l'effet
%   de la correction sur le dF/F0.
%
%   Méthodes (F et Fneu de Fall.mat, cellules iscell = data_recording.F) :
%     brut      F                                (pipeline actuel)
%     fixe07    F - 0,7 Fneu                     (classique suite2p)
%     parcell   F - r_i Fneu, r_i par cellule : pente robuste de F sur Fneu
%               (signaux passe-haut, médiane glissante 30 s), images calmes
%               (hors bad frames, hors SCE +/- 1 s, hors transients +/- 1 s),
%               bornée à [0, 1]
%     commune   F - 0,7 Fneu_commun_i, Fneu_commun_i = a_i + b_i G,
%               G = Fneu moyen du champ (ne retire que la part commune)
%   Pour chaque méthode : bad frames interpolées puis baseline_calculation_glissante2
%   (identique à preprocessing_7). La méthode brut doit redonner DFF0.
%
%   comparer_neuropile()
%   comparer_neuropile(struct('session', ..., 'dossier_s2p', ...))

if nargin < 1, opts = struct(); end
def = struct( ...
    'dossier_analyse', 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6', ...
    'session',         '443669_220614_plane0_sans_indice', ...
    'dossier_s2p',     'E:\Data\Aurelie\data\nocues\443669\220614_plane0', ...
    'dossier_sortie',  'E:\Data\Aurelie\analysis\Final\neuropile\443669_220614_plane0', ...
    'coef',            0.7, ...
    'base_s',          [-2 -0.5], ...
    'pic_s',           [0.05 0.35], ...
    'fen_s',           3, ...
    'seuil_fc',        0.2, ...        % médiane(F corrigé) / médiane(F) minimale
    'fenetre_ex_s',    [48.7 78.7], ...% fenêtre des traces d'exemple (panneau D)
    'n_coeurs',        4);
f = fieldnames(def);
for k = 1:numel(f)
    if ~isfield(opts, f{k}), opts.(f{k}) = def.(f{k}); end
end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '..', '1_fonctionnel'), fullfile(ici, '..', '..', 'utilitaires'));
if ~isfolder(opts.dossier_sortie), mkdir(opts.dossier_sortie); end
if isempty(gcp('nocreate')), parpool(opts.n_coeurs); end

%% Chargement
S = load(fullfile(opts.dossier_s2p, 'Fall.mat'), 'F', 'Fneu', 'iscell', 'stat');
ic = find(S.iscell(:, 1) == 1);
F = double(S.F(ic, :)); N = double(S.Fneu(ic, :));
st = S.stat(ic); if ~iscell(st), st = num2cell(st); end
xy = cell2mat(cellfun(@(s) double(s.med(:))', st(:), 'uni', 0));   % [y x]
clear S
dossier_sess = fullfile(opts.dossier_analyse, opts.session);
pre = load(fullfile(dossier_sess, 'pretraitement.mat'), 'DFF0', 'Race', 'TRace', 'Raster', ...
    'bad_frames', 'sampling_rate', 'diagnostic');
choix = load(fullfile(dossier_sess, 'choix_K.mat'), 'best_K');
if choix.best_K == 0, fa = fullfile(dossier_sess, 'consensus', 'assemblees.mat');
else, fa = fullfile(dossier_sess, sprintf('k%d', choix.best_K), 'assemblees.mat'); end
A = load(fa, 'assemblyortho', 'PCl_final');
A.assemblyortho = cellfun(@(x) double(x(:)), A.assemblyortho, 'uni', 0);
fs = pre.sampling_rate;
[NCell, T] = size(F);
assert(isequal(size(pre.DFF0), [NCell T]), 'Fall iscell et pretraitement : tailles différentes');
bad = logical(pre.bad_frames(:)');
retirees = zeros(1, 0);
for champ = {'doublons', 'tailles_roi'}
    if isfield(pre.diagnostic, champ{1}) && isfield(pre.diagnostic.(champ{1}), 'retirees')
        retirees = [retirees, pre.diagnostic.(champ{1}).retirees(:)']; %#ok<AGROW>
    end
end

%% Coefficient par cellule
w1 = round(fs);
calme = ~bad;
for k = pre.TRace(:)'
    calme(max(1, k - w1):min(T, k + w1)) = false;
end
actif_c = movmax(double(pre.Raster > 0), [w1 w1], 2) > 0;
hpF = F - movmedian(F, round(30 * fs), 2);
hpN = N - movmedian(N, round(30 * fs), 2);
r = nan(NCell, 1);
warning('off', 'stats:statrobustfit:IterationLimit');
for i = 1:NCell
    q = calme & ~actif_c(i, :);
    b = robustfit(hpN(i, q)', hpF(i, q)');
    r(i) = min(max(b(2), 0), 1);
end
clear hpF hpN actif_c

%% Composante commune
G = mean(N, 1);
Nc = zeros(size(N));
for i = 1:NCell
    b = [ones(T, 1), G'] \ N(i, :)';
    Nc(i, :) = b(1) + b(2) * G;
end
r2_commun = 1 - sum((N - Nc).^2, 2) ./ sum((N - mean(N, 2)).^2, 2);

%% dF/F0 par méthode
meth  = {'brut', 'fixe07', 'parcell', 'commune'};
noms  = {'raw F', 'F - 0.7 Fneu', 'F - r_i Fneu (per cell)', 'F - 0.7 common Fneu'};
coulm = [0 0 0; 0.15 0.35 0.9; 0.95 0.5 0; 0.1 0.65 0.25];
Fc = {F, F - opts.coef * N, F - r .* N, F - opts.coef * Nc};
nM = numel(meth);
D = cell(1, nM); signale = false(NCell, nM);
for m = 1:nM
    X = interpoler(Fc{m}, bad);
    [D{m}, F0] = baseline_calculation_glissante2(X, bad, fs);
    signale(:, m) = median(Fc{m}, 2) ./ median(F, 2) < opts.seuil_fc | any(F0 <= 0, 2);
end
[DN, ~] = baseline_calculation_glissante2(interpoler(N, bad), bad, fs);
ecart_brut = max(abs(D{1}(:) - double(pre.DFF0(:))));
garde = ~any(signale, 2);
garde(retirees) = false;

%% Fenêtres autour de toutes les SCE
h = round(opts.fen_s * fs); lags = -h:h; t = lags / fs;
base = t >= opts.base_s(1) & t <= opts.base_s(2);
pic  = t >= opts.pic_s(1) & t <= opts.pic_s(2);
nS = numel(pre.TRace);
P = pre.Race > 0;
W = cell(1, nM);
for m = 1:nM, W{m} = fenetres(D{m}, pre.TRace, lags); end
WN = fenetres(DN, pre.TRace, lags);

%% Groupes et hausses, toutes assemblées
nA = numel(A.assemblyortho);
cats = {'members', 'other assemblies', 'not in assembly'};
lignes = {};
courbes = cell(nA, 3, 2, nM + 1);
for a = 1:nA
    sce = find(A.PCl_final(a, :) > 0);
    memb = intersect(A.assemblyortho{a}(:), find(garde));
    autres = setdiff(intersect(vertcat(A.assemblyortho{setdiff(1:nA, a)}), find(garde)), memb);
    tous_asm = unique(vertcat(A.assemblyortho{:}));
    hors = setdiff(find(garde), tous_asm);
    groupes = {memb, autres, hors};
    for c = 1:3
        for rr = 1:2
            recr = rr == 1;
            for m = 1:nM + 1
                if m <= nM, Wm = W{m}; nom_m = meth{m}; else, Wm = WN; nom_m = 'Fneu'; end
                [cm_, d] = moyenne_paires(Wm, groupes{c}, sce, P, recr, base, pic);
                courbes{a, c, rr, m} = cm_;
                lignes(end + 1, :) = {nom_m, a, numel(sce), cats{c}, recr, numel(d), ...
                    mean(d, 'omitnan'), std(d, 'omitnan') / sqrt(sum(~isnan(d)))}; %#ok<AGROW>
            end
        end
    end
end
Tab = cell2table(lignes, 'VariableNames', {'methode', 'assemblee', 'n_SCE', 'groupe', 'recrutees', ...
    'n_paires', 'hausse', 'sem'});
writetable(Tab, fullfile(opts.dossier_sortie, 'hausses_peri_SCE.csv'));

%% Figure 1 : PSTH par groupe, une courbe par méthode, une figure par assemblée
for a = 1:nA
    fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 24 14]);
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for rr = 1:2
        for c = 1:3
            ax = nexttile(tl); hold(ax, 'on');
            for m = 1:nM
                y = courbes{a, c, rr, m};
                if isempty(y), continue; end
                plot(ax, t, y, 'Color', coulm(m, :), 'LineWidth', 1.1);
            end
            y = courbes{a, c, rr, nM + 1};
            if ~isempty(y), plot(ax, t, y, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.1); end
            xline(ax, 0, ':k'); yline(ax, 0, '-', 'Color', [0.85 0.85 0.85]);
            xlim(ax, [-opts.fen_s opts.fen_s]); set(ax, 'TickDir', 'out', 'FontSize', 7);
            sel = strcmp(Tab.methode, 'brut') & Tab.assemblee == a & strcmp(Tab.groupe, cats{c}) & Tab.recrutees == (rr == 1);
            if rr == 1, lab = 'recruited'; else, lab = 'not recruited'; end
            title(ax, sprintf('%s, %s (n = %d pairs)', cats{c}, lab, Tab.n_paires(sel)), 'FontSize', 7);
            if c == 1, ylabel(ax, '\DeltaF/F_0 - baseline'); end
            if rr == 2, xlabel(ax, 'time from SCE (s)'); end
        end
    end
    lg = legend(ax, [noms, {'Fneu (\DeltaF/F_0)'}], 'Box', 'off', 'FontSize', 6);
    lg.Layout.Tile = 'east';
    title(tl, sprintf('Assembly %d (%d SCEs): neuropil corrections, same SCEs and assemblies', ...
        a, sum(A.PCl_final(a, :) > 0)), 'FontSize', 9);
    exporter(fig, fullfile(opts.dossier_sortie, sprintf('psth_methodes_assemblee_%d', a)));
end

%% Figure 2 : le neuropile autour des SCE
hausseN = squeeze(mean(WN(:, pic, :), 2, 'omitnan') - mean(WN(:, base, :), 2, 'omitnan'));  % cellules x SCE
taille = sum(P, 1)';
lab_sce = zeros(nS, 1);
for a = 1:nA, lab_sce(A.PCl_final(a, :) > 0 & lab_sce' == 0) = a; end
hN_sce = mean(hausseN(garde, :), 1, 'omitnan')';
[rho_taille, p_taille] = corr(taille, hN_sce, 'type', 'Spearman', 'rows', 'complete');
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 26 9]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
cA = lines(nA);
hl = gobjects(0); lg = {};
for a = 0:nA
    sce = find(lab_sce == a);
    if isempty(sce), continue; end
    X = reshape(permute(WN(garde, :, sce), [2 1 3]), numel(lags), []);
    y = mean(X, 2, 'omitnan'); y = y - mean(y(base));
    if a == 0, cc = [0.6 0.6 0.6]; nm = 'no assembly'; else, cc = cA(a, :); nm = sprintf('assembly %d', a); end
    hl(end + 1) = plot(ax, t, y, 'Color', cc, 'LineWidth', 1.1); %#ok<AGROW>
    lg{end + 1} = sprintf('%s (%d SCEs)', nm, numel(sce)); %#ok<AGROW>
end
xline(ax, 0, ':k'); legend(ax, hl, lg, 'Box', 'off', 'FontSize', 6, 'Location', 'northwest');
xlabel(ax, 'time from SCE (s)'); ylabel(ax, 'Fneu \DeltaF/F_0 - baseline (all cells)');
set(ax, 'TickDir', 'out', 'FontSize', 7); title(ax, 'Neuropil around SCEs', 'FontSize', 7);
ax = nexttile(tl); hold(ax, 'on');
for a = 0:nA
    s = lab_sce == a;
    if a == 0, cc = [0.6 0.6 0.6]; else, cc = cA(a, :); end
    scatter(ax, taille(s), hN_sce(s), 10, cc, 'filled', 'MarkerFaceAlpha', 0.7);
end
xlabel(ax, 'cells recruited in the SCE'); ylabel(ax, 'Fneu rise (mean over cells)');
title(ax, sprintf('SCE size vs neuropil rise: Spearman %.2f (p = %.1g)', rho_taille, p_taille), 'FontSize', 7);
set(ax, 'TickDir', 'out', 'FontSize', 7);
% spatial : hausse du Fneu des non-membres aux SCE de l'assemblée 1 contre distance au plus proche membre
ax = nexttile(tl); hold(ax, 'on');
a = 1; sce = find(A.PCl_final(a, :) > 0);
memb = intersect(A.assemblyortho{a}(:), find(garde));
non = setdiff(find(garde), A.assemblyortho{a}(:));
dist = min(pdist2(xy(non, :), xy(memb, :)), [], 2);
hcell = mean(hausseN(non, sce), 2, 'omitnan');
[rho_dist, p_dist] = corr(dist, hcell, 'type', 'Spearman', 'rows', 'complete');
scatter(ax, dist, hcell, 6, [0.4 0.4 0.4], 'filled', 'MarkerFaceAlpha', 0.5);
yline(ax, mean(mean(hausseN(memb, sce), 2, 'omitnan')), '-', 'members', 'Color', [0.85 0 0], 'FontSize', 6);
xlabel(ax, 'distance to nearest member of assembly 1 (px)'); ylabel(ax, 'Fneu rise at assembly 1 SCEs');
title(ax, sprintf('Non-members: Spearman %.2f (p = %.1g)', rho_dist, p_dist), 'FontSize', 7);
set(ax, 'TickDir', 'out', 'FontSize', 7);
exporter(fig, fullfile(opts.dossier_sortie, 'neuropile_autour_SCE'));

%% Figure 3 : traces d'exemple
a = 1; sce1 = find(A.PCl_final(a, :) > 0);
memb = intersect(A.assemblyortho{a}(:), find(garde));
[~, o] = sort(sum(P(memb, sce1), 2), 'descend'); ex_m = memb(o(1:min(2, end)));
non = setdiff(find(garde), unique(vertcat(A.assemblyortho{:})));
ratio = median(N, 2) ./ median(F, 2);
[~, o] = sort(ratio(non), 'descend'); ex_h = non(o(1:2));
[~, o] = sort(ratio(non), 'ascend');  ex_b = non(o(1:2));
ex = [ex_m(:); ex_h(:); ex_b(:)];
lab_ex = [repmat({'asm 1'}, numel(ex_m), 1); {'high Fneu/F'; 'high Fneu/F'; 'low Fneu/F'; 'low Fneu/F'}];
[~, ib] = max(sum(P(memb, sce1), 1)); k_zoom = pre.TRace(sce1(ib));
tt = (0:T - 1) / fs;
fen = {tt >= opts.fenetre_ex_s(1) & tt <= opts.fenetre_ex_s(2), abs(tt - tt(k_zoom)) <= 2};
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 28 20]);
tl = tiledlayout(fig, numel(ex), 2, 'TileSpacing', 'tight', 'Padding', 'compact');
for e = 1:numel(ex)
    i = ex(e);
    for v = 1:2
        ax = nexttile(tl); hold(ax, 'on');
        s = fen{v};
        for k = pre.TRace(sce1)
            if s(k), xline(ax, tt(k), '-', 'Color', [1 0.75 0.85], 'LineWidth', 1.5); end
        end
        plot(ax, tt(s), DN(i, s), '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.7);
        for m = 1:nM
            plot(ax, tt(s), D{m}(i, s), 'Color', coulm(m, :), 'LineWidth', 0.8);
        end
        xlim(ax, [tt(find(s, 1)), tt(find(s, 1, 'last'))]);
        set(ax, 'TickDir', 'out', 'FontSize', 6, 'Box', 'off');
        if v == 1
            ylabel(ax, sprintf('cell %d\n%s\nr = %.2f, Fneu/F = %.2f', i, lab_ex{e}, r(i), ratio(i)), 'FontSize', 6);
        end
        if e == numel(ex), xlabel(ax, 'time (s)'); end
    end
end
lg = legend(ax, [{'SCE asm 1', 'Fneu'}, noms], 'Box', 'off', 'FontSize', 6); lg.Layout.Tile = 'south';
lg.NumColumns = 6;
title(tl, sprintf('\\DeltaF/F_0 by method (left: %.1f-%.1f s; right: SCE at %.1f s, \\pm2 s)', ...
    opts.fenetre_ex_s, tt(k_zoom)), 'FontSize', 9);
exporter(fig, fullfile(opts.dossier_sortie, 'traces_exemple'));

%% Sauvegarde et résumé
DFF = cellfun(@single, D, 'uni', 0); DFF_neuropile = single(DN); %#ok<NASGU>
save(fullfile(opts.dossier_sortie, 'dff_methodes.mat'), 'DFF', 'DFF_neuropile', 'meth', 'r', 'r2_commun', ...
    'signale', 'garde', 'ic', 'opts', '-v7.3');
fprintf('Validation : brut contre DFF0 du pipeline, écart max %.3g\n', ecart_brut);
fprintf('r_i : médiane %.2f [p10 %.2f, p90 %.2f], à 0 : %d, à 1 : %d\n', median(r), prctile(r, 10), ...
    prctile(r, 90), sum(r == 0), sum(r == 1));
fprintf('Part de Fneu expliquée par le Fneu moyen du champ (R2) : médiane %.2f\n', median(r2_commun));
fprintf('Cellules signalées (F corrigé trop faible ou F0 <= 0) : %s ; gardées %d / %d\n', ...
    strjoin(arrayfun(@(m) sprintf('%s %d', meth{m}, sum(signale(:, m))), 1:nM, 'uni', 0), ', '), sum(garde), NCell);
fprintf('Fneu : hausse par SCE contre taille, Spearman %.2f (p = %.2g) ; non-membres asm 1 contre distance %.2f (p = %.2g)\n', ...
    rho_taille, p_taille, rho_dist, p_dist);
sel = Tab.assemblee == 1;
disp(Tab(sel, {'methode', 'groupe', 'recrutees', 'n_paires', 'hausse'}));
fprintf('Fichiers dans %s\n', opts.dossier_sortie);
end


function X = interpoler(X, bad)
X(:, bad) = NaN;
X = fillmissing(X, 'linear', 2, 'EndValues', 'nearest');
end

function W = fenetres(D, TRace, lags)
[nC, T] = size(D);
W = nan(nC, numel(lags), numel(TRace), 'single');
for s = 1:numel(TRace)
    idx = TRace(s) + lags; ok = idx >= 1 & idx <= T;
    W(:, ok, s) = D(:, idx(ok));
end
end

function [m, d] = moyenne_paires(W, cel, sce, P, recr, base, pic)
m = []; d = [];
if isempty(cel) || isempty(sce), return; end
X = W(cel, :, sce);
Pc = P(cel, sce) == recr;
X = reshape(permute(X, [2 1 3]), size(W, 2), []);
X = double(X(:, Pc(:)));
if isempty(X), return; end
m = mean(X, 2, 'omitnan'); m = m - mean(m(base));
d = mean(X(pic, :), 1, 'omitnan') - mean(X(base, :), 1, 'omitnan');
end

function exporter(fig, base)
exportgraphics(fig, [base '.png'], 'Resolution', 200);
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
close(fig)
end
