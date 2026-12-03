function res = neuropile_variations(opts)
%NEUROPILE_VARIATIONS  Soustraction des seules variations du neuropile :
%   Fc = F - r * (Fneu - Fneu0), Fneu0 = ligne de base glissante du neuropile
%   (même calcul que celle des cellules). Le niveau du neuropile n'est pas
%   retiré, donc F0 change très peu et le dF/F0 reste comparable au brut.
%   Même idée que Redman et al. 2022 (eLife, CA1), avec r fixe.
%
%   Mêmes SCE, mêmes assemblées que la détection actuelle (pas de CASCADE).
%   Figures : PSTH par groupe (brut contre corrigé, part retirée en tirets,
%   même échelle par ligne) et traces d'exemple.
%
%   neuropile_variations()                       r = 0,5, 443669 220614 p0
%   neuropile_variations(struct('r', 0.3))

if nargin < 1, opts = struct(); end
def = struct( ...
    'dossier_analyse', 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6', ...
    'session',         '443669_220614_plane0_sans_indice', ...
    'dossier_s2p',     'E:\Data\Aurelie\data\nocues\443669\220614_plane0', ...
    'dossier_sortie',  '', ...          % défaut : Final\neuropile\<session>\variations
    'assemblee',       1, ...           % assemblée des traces d'exemple
    'r',               0.5, ...
    'base_s',          [-2 -0.5], ...
    'pic_s',           [0.05 0.35], ...
    'fen_s',           3, ...
    'fenetre_ex_s',    [], ...          % vide : 30 s centrées sur la SCE du zoom
    'n_coeurs',        4);
f = fieldnames(def);
for k = 1:numel(f)
    if ~isfield(opts, f{k}), opts.(f{k}) = def.(f{k}); end
end
if isempty(opts.dossier_sortie)
    opts.dossier_sortie = fullfile('E:\Data\Aurelie\analysis\Final\neuropile', ...
        strrep(opts.session, '_sans_indice', ''), 'variations');
end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '..', '1_fonctionnel'), fullfile(ici, '..', '..', 'utilitaires'));
if ~isfolder(opts.dossier_sortie), mkdir(opts.dossier_sortie); end
if isempty(gcp('nocreate')), parpool(opts.n_coeurs); end
suf = sprintf('r%02d', round(100 * opts.r));

%% Chargement
S = load(fullfile(opts.dossier_s2p, 'Fall.mat'), 'F', 'Fneu', 'iscell');
DR = load(fullfile(opts.dossier_s2p, 'data_recording.mat'), 'data_recording');
Fd = double(DR.data_recording.F); clear DR
ic = find(S.iscell(:, 1) == 1);
if ~(isequal(size(Fd), [numel(ic), size(S.F, 2)]) && max(abs(Fd(:) - reshape(double(S.F(ic, :)), [], 1))) < 1e-3)
    % data_recording.F n'est pas Fall.F(iscell) dans l'ordre : appariement par corrélation
    assert(size(Fd, 2) == size(S.F, 2), 'data_recording et Fall : nombres d''images différents');
    R = corr(Fd', double(S.F)');
    [rmax, ic] = max(R, [], 2);
    assert(min(rmax) > 0.999 && numel(unique(ic)) == numel(ic), ...
        'data_recording.F et Fall.F non appariables (r min %.4f)', min(rmax));
    fprintf('Appariement data_recording -> Fall par corrélation (r min %.5f)\n', min(rmax));
end
F = double(S.F(ic, :)); N = double(S.Fneu(ic, :));
clear S Fd
dossier_sess = fullfile(opts.dossier_analyse, opts.session);
pre = load(fullfile(dossier_sess, 'pretraitement.mat'), 'DFF0', 'Race', 'TRace', 'bad_frames', ...
    'sampling_rate', 'diagnostic');
choix = load(fullfile(dossier_sess, 'choix_K.mat'), 'best_K');
if choix.best_K == 0, fa = fullfile(dossier_sess, 'consensus', 'assemblees.mat');
else, fa = fullfile(dossier_sess, sprintf('k%d', choix.best_K), 'assemblees.mat'); end
A = load(fa, 'assemblyortho', 'PCl_final');
A.assemblyortho = cellfun(@(x) double(x(:)), A.assemblyortho, 'uni', 0);
fs = pre.sampling_rate;
[NCell, T] = size(F);
bad = logical(pre.bad_frames(:)');
retirees = zeros(1, 0);
for champ = {'doublons', 'tailles_roi'}
    if isfield(pre.diagnostic, champ{1}) && isfield(pre.diagnostic.(champ{1}), 'retirees')
        retirees = [retirees, pre.diagnostic.(champ{1}).retirees(:)']; %#ok<AGROW>
    end
end
garde = true(NCell, 1); garde(retirees) = false;

%% Signaux
Fi = interpoler(F, bad); Ni = interpoler(N, bad);
[Db, F0b] = baseline_calculation_glissante2(Fi, bad, fs);          % brut
[~, N0]   = baseline_calculation_glissante2(Ni, bad, fs);          % ligne de base du neuropile
dN = Ni - N0;
[Dc, F0c] = baseline_calculation_glissante2(Fi - opts.r * dN, bad, fs);
Dr = opts.r * dN ./ F0c;                                           % part retirée, en dF/F0 de la cellule
ecart_brut = max(abs(Db(:) - double(pre.DFF0(:))));
rapport_F0 = median(F0c, 2) ./ median(F0b, 2);
bruit = @(D) median(abs(diff(D, 1, 2)), 2) / 0.6745 / sqrt(2);     % bruit image à image (MAD)
rapport_bruit = bruit(Dc) ./ bruit(Db);
ratio = median(N, 2) ./ median(F, 2);

%% Fenêtres et hausses
h = round(opts.fen_s * fs); lags = -h:h; t = lags / fs;
base = t >= opts.base_s(1) & t <= opts.base_s(2);
pic  = t >= opts.pic_s(1) & t <= opts.pic_s(2);
P = pre.Race > 0;
Wb = fenetres(Db, pre.TRace, lags); Wc = fenetres(Dc, pre.TRace, lags); Wr = fenetres(Dr, pre.TRace, lags);
nA = numel(A.assemblyortho);
cats = {'members', 'other assemblies', 'not in assembly'};
lignes = {}; C = cell(nA, 3, 2, 3); n_paires = zeros(nA, 3, 2);
tous_asm = unique(vertcat(A.assemblyortho{:}));
for a = 1:nA
    sce = find(A.PCl_final(a, :) > 0);
    memb = intersect(A.assemblyortho{a}, find(garde));
    autres = setdiff(intersect(vertcat(A.assemblyortho{setdiff(1:nA, a)}), find(garde)), memb);
    hors = setdiff(find(garde), tous_asm);
    G = {memb, autres, hors};
    for c = 1:3
        for rr = 1:2
            recr = rr == 1;
            [C{a, c, rr, 1}, db] = moyenne_paires(Wb, G{c}, sce, P, recr, base, pic);
            [C{a, c, rr, 2}, dc] = moyenne_paires(Wc, G{c}, sce, P, recr, base, pic);
            [C{a, c, rr, 3}, dr] = moyenne_paires(Wr, G{c}, sce, P, recr, base, pic);
            n_paires(a, c, rr) = numel(db);
            lignes(end + 1, :) = {a, numel(sce), cats{c}, recr, numel(db), mean(db, 'omitnan'), ...
                mean(dc, 'omitnan'), mean(dr, 'omitnan')}; %#ok<AGROW>
        end
    end
end
Tab = cell2table(lignes, 'VariableNames', {'assemblee', 'n_SCE', 'groupe', 'recrutees', 'n_paires', ...
    'hausse_brut', 'hausse_corrigee', 'part_retiree'});
writetable(Tab, fullfile(opts.dossier_sortie, ['hausses_' suf '.csv']));

%% Figure PSTH, une par assemblée, même échelle sur chaque ligne
nom_c = sprintf('F - %.1f (Fneu - Fneu_0)', opts.r);
for a = 1:nA
    fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 24 13]);
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    axs = gobjects(2, 3);
    for rr = 1:2
        for c = 1:3
            ax = nexttile(tl); hold(ax, 'on'); axs(rr, c) = ax;
            yline(ax, 0, '-', 'Color', [0.85 0.85 0.85]); xline(ax, 0, ':k');
            if ~isempty(C{a, c, rr, 3}), h3 = plot(ax, t, C{a, c, rr, 3}, '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1); end
            if ~isempty(C{a, c, rr, 1}), h1 = plot(ax, t, C{a, c, rr, 1}, 'k', 'LineWidth', 1.3); end
            if ~isempty(C{a, c, rr, 2}), h2 = plot(ax, t, C{a, c, rr, 2}, 'Color', [0.85 0.1 0.1], 'LineWidth', 1.3); end
            if rr == 1, lab = 'recruited'; else, lab = 'not recruited'; end
            title(ax, sprintf('%s, %s (%d pairs)', cats{c}, lab, n_paires(a, c, rr)), 'FontSize', 7);
            set(ax, 'TickDir', 'out', 'FontSize', 7); xlim(ax, [-opts.fen_s opts.fen_s]);
            if c == 1, ylabel(ax, '\DeltaF/F_0 - baseline'); end
            if rr == 2, xlabel(ax, 'time from SCE (s)'); end
        end
        linkaxes(axs(rr, :), 'y');
    end
    lg = legend(axs(1, 1), [h1 h2 h3], {'raw F (current)', nom_c, 'part removed'}, 'Box', 'off', 'FontSize', 7);
    lg.Layout.Tile = 'south'; lg.NumColumns = 3;
    title(tl, sprintf('Assembly %d, %d SCEs: mean \\DeltaF/F_0 of cell x SCE pairs (same SCEs and assemblies)', ...
        a, sum(A.PCl_final(a, :) > 0)), 'FontSize', 9);
    exporter(fig, fullfile(opts.dossier_sortie, sprintf('psth_%s_assemblee_%d', suf, a)));
end

%% Traces d'exemple (assemblée opts.assemblee)
a = opts.assemblee; sce1 = find(A.PCl_final(a, :) > 0);
memb = intersect(A.assemblyortho{a}, find(garde));
[~, o] = sort(sum(P(memb, sce1), 2), 'descend'); ex_m = memb(o(1:2));
non = setdiff(find(garde), tous_asm);
[~, o] = sort(ratio(non), 'descend'); ex_h = non(o(1:2));
[~, o] = sort(ratio(non), 'ascend');  ex_b = non(o(1:2));
ex = [ex_m; ex_h; ex_b];
lab_ex = {sprintf('asm %d member', a), sprintf('asm %d member', a), 'not in asm, high Fneu/F', ...
    'not in asm, high Fneu/F', 'not in asm, low Fneu/F', 'not in asm, low Fneu/F'};
[~, ib] = max(sum(P(memb, sce1), 1)); k_zoom = pre.TRace(sce1(ib));
tt = (0:T - 1) / fs;
if isempty(opts.fenetre_ex_s)
    opts.fenetre_ex_s = min(max(tt(k_zoom) + [-15 15], 0), tt(end));
end
fen = {tt >= opts.fenetre_ex_s(1) & tt <= opts.fenetre_ex_s(2), abs(tt - tt(k_zoom)) <= 3};
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 28 22]);
tl = tiledlayout(fig, numel(ex), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for e = 1:numel(ex)
    i = ex(e); axr = gobjects(1, 2);
    for v = 1:2
        ax = nexttile(tl); hold(ax, 'on'); axr(v) = ax;
        s = fen{v};
        for k = pre.TRace(sce1)
            if s(k), xline(ax, tt(k), '-', 'Color', [1 0.75 0.85], 'LineWidth', 1.5); end
        end
        h3 = plot(ax, tt(s), Dr(i, s), '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.8);
        h1 = plot(ax, tt(s), Db(i, s), 'k', 'LineWidth', 0.9);
        h2 = plot(ax, tt(s), Dc(i, s), 'Color', [0.85 0.1 0.1], 'LineWidth', 0.9);
        xlim(ax, [tt(find(s, 1)), tt(find(s, 1, 'last'))]);
        set(ax, 'TickDir', 'out', 'FontSize', 6, 'Box', 'off');
        if v == 1
            ylabel(ax, sprintf('cell %d\n%s\nFneu/F = %.2f', i, lab_ex{e}, ratio(i)), 'FontSize', 6);
        end
        if e == numel(ex), xlabel(ax, 'time (s)'); end
    end
    linkaxes(axr, 'y');
end
lg = legend(ax, [h1 h2 h3], {'raw F (current)', nom_c, 'part removed'}, 'Box', 'off', 'FontSize', 7);
lg.Layout.Tile = 'south'; lg.NumColumns = 3;
title(tl, sprintf('%s: \\DeltaF/F_0 (left: %.1f-%.1f s, pink = SCEs of assembly %d; right: SCE at %.1f s, \\pm3 s)', ...
    strrep(opts.session, '_', ' '), opts.fenetre_ex_s, a, tt(k_zoom)), 'FontSize', 9);
exporter(fig, fullfile(opts.dossier_sortie, ['traces_' suf]));

%% Résumé
save(fullfile(opts.dossier_sortie, ['dff_' suf '.mat']), 'Dc', 'Dr', 'ic', 'opts', '-v7.3');
fprintf('Validation brut contre DFF0 du pipeline : écart max %.3g\n', ecart_brut);
fprintf('F0 corrigé / F0 brut : médiane %.3f [p5 %.3f, p95 %.3f]\n', median(rapport_F0), prctile(rapport_F0, 5), prctile(rapport_F0, 95));
fprintf('Bruit corrigé / bruit brut : médiane %.3f [p5 %.3f, p95 %.3f] ; Fneu/F > 0,9 : %.3f\n', median(rapport_bruit), ...
    prctile(rapport_bruit, 5), prctile(rapport_bruit, 95), median(rapport_bruit(ratio > 0.9)));
disp(Tab(Tab.assemblee == 1, {'groupe', 'recrutees', 'n_paires', 'hausse_brut', 'hausse_corrigee', 'part_retiree'}));
g = Tab(strcmp(Tab.groupe, 'not in assembly') & ~Tab.recrutees, :);
disp(g(:, {'assemblee', 'n_SCE', 'hausse_brut', 'hausse_corrigee'}));
fprintf('Fichiers dans %s\n', opts.dossier_sortie);
res = struct('session', opts.session, 'assemblee', opts.assemblee, 'Tab', Tab, 't', t, ...
    'courbes', {squeeze(C(opts.assemblee, :, :, :))}, 'n_paires', squeeze(n_paires(opts.assemblee, :, :)), ...
    'rapport_F0', median(rapport_F0), 'rapport_bruit', median(rapport_bruit), 'ecart_brut', ecart_brut, ...
    'n_SCE', sum(A.PCl_final(opts.assemblee, :) > 0), 'ratio_Fneu_F', median(ratio));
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
