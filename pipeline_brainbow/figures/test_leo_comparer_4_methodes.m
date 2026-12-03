function T4 = test_leo_comparer_4_methodes(dossier)
%TEST_LEO_COMPARER_4_METHODES  (1er déc. 2026, demandé par l'utilisateur)
%   Données de Léo (328 iscell, F0 du pipeline, toutes les images = repos).
%   Compare 4 détections, avec la même mesure des faux (même méthode
%   appliquée à la trace inversée 2·médiane − dF/F0) :
%     findpeaks    : SG 3/7, proéminence >= 3,09 x bruit, MPD 2
%     ancien       : CASCADE GC8m 7,5 Hz 100 ms, PA discrets, dF/F0 rééchantillonné à 7,5 Hz
%     sans_reech   : idem, traces à 7,29 Hz données telles quelles
%     calibre      : sans_reech + cascade_discrets_calibres (taux, 0,05 faux/min)
%   Événement = suite d'images avec >= 1 PA (une par pic pour findpeaks).
%   Concordance avec findpeaks : % de pics findpeaks à <= 2 images d'un PA
%   gardé et % d'événements avec un pic findpeaks à <= 2 images.
%   Sorties : comparaison_cascade_findpeaks\comparaison_4_methodes.csv / .png
if nargin < 1 || isempty(dossier), dossier = 'D:\leo\08-04-2026'; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '1_fonctionnel'));
base = fullfile(dossier, 'comparaison_cascade_findpeaks');
modele = 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise';
S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1);
DFF0 = baseline_calculation_glissante2(double(S.F(garde, :)), [], fs);
[N, T] = size(DFF0); mins = T / fs / 60;
INV = 2 * median(DFF0, 2) - DFF0;
bruit = 100 * median(abs(diff(DFF0, 1, 2)), 2) / sqrt(fs);

% findpeaks : bruit et seuil de la vraie trace appliqués aux deux traces
[pics, ~, th] = transient_detection_shot_theta2(sgolayfilt(DFF0', 3, 7)', 2, 3.09, 1:T, DFF0);
Tinv = sgolayfilt(INV', 3, 7)';
pics_inv = zeros(N, T);
for i = 1:N
    if ~(th(i) > 0), continue; end
    [~, l] = findpeaks(Tinv(i, :), 'MinPeakProminence', th(i), 'MinPeakDistance', 2);
    pics_inv(i, l) = 1;
end
% CASCADE : caches des contrôles trace inversée
t0 = (0:T - 1) / fs; t_r = 0:1 / 7.5:t0(end); io = min(T, round(t_r * fs) + 1);
M = sparse(1:numel(io), io, 1, numel(io), T);
lire = @(d, v, sh) double(getfield(load(fullfile(d, v, ['cascade_discrets_' modele sh '.mat']), 'n_pa'), 'n_pa')); %#ok<GFLD>
d_old = fullfile(base, 'controle_inverse', modele);
d_new = fullfile(base, 'controle_inverse', [modele '_sans_reech']);
old = {full(lire(d_old, 'reel', '_7.5Hz') * M), full(lire(d_old, 'inverse', '_7.5Hz') * M)};
new = {lire(d_new, 'reel', ''), lire(d_new, 'inverse', '')};
[cal, info] = cascade_discrets_calibres(DFF0, fs, struct('modele', modele, 'hz', [], 'dossier', d_new, 'mode', 'taux', 'lambda', 0.05));

% masque commun pour compter les faux sur la trace inversée : autour des
% vrais événements forts (spike_prob sans rééchantillonnage, masse >= 2),
% de -0,5 s à +3 s, comme dans cascade_discrets_calibres ; un vrai
% transient retourné crée un faux « pic » (niveau avant la chute) ou de
% faux PA (lente remontée). Faux comptés hors masque, remis à l'échelle.
P = load(fullfile(d_new, 'reel', ['cascade_' modele '.mat']), 'spike_prob');
spr = double(P.spike_prob); spr(isnan(spr)) = 0;
masque = false(N, T);
for i = 1:N
    a = spr(i, :) > 0.04; a(2:end - 1) = a(2:end - 1) | (a(1:end - 2) & a(3:end));
    d = diff([false a false]); deb = find(d == 1); fin = find(d == -1) - 1;
    for e = 1:numel(deb)
        if sum(spr(i, deb(e):fin(e))) >= 2
            masque(i, max(1, deb(e) - round(0.5 * fs)):min(T, fin(e) + round(3 * fs))) = true;
        end
    end
end
echelle = T ./ max(1, sum(~masque, 2));
fprintf('masque : %.1f %% du temps (médiane par cellule)\n', 100 * median(mean(masque, 2)));
noms = {'findpeaks', 'ancien', 'sans_reech', 'calibre'};
reel = {pics, old{1}, new{1}, cal};
faux = {echelle .* count_ev(pics_inv .* ~masque, true), echelle .* count_ev(old{2}, false, masque), ...
    echelle .* count_ev(new{2}, false, masque), info.faux_par_min_estime * mins};
lignes = {};
bornes = [0 4 5 6 8 Inf];
Rc = table(garde - 1, bruit, 'VariableNames', {'roi_suite2p', 'bruit'});
for m = 1:4
    ev = count_ev(reel{m}, m == 1);
    [a, b] = concordance(pics, reel{m});
    Rc.([noms{m} '_ev_min']) = ev / mins;
    Rc.([noms{m} '_faux_min']) = faux{m} / mins;
    Rc.([noms{m} '_PA_min']) = sum(reel{m}, 2) / mins;
    Rc.([noms{m} '_pics_vus']) = a; Rc.([noms{m} '_ev_avec_pic']) = b;
end
writetable(Rc, fullfile(base, 'comparaison_4_methodes_cellules.csv'));
for b = 0:numel(bornes) - 1
    if b == 0, sel = true(N, 1); nb = 'toutes'; else
        sel = bruit >= bornes(b) & bruit < bornes(b + 1); nb = sprintf('%g-%g', bornes(b), bornes(b + 1)); end
    if ~any(sel), continue; end
    for m = 1:4
        e = Rc.([noms{m} '_ev_min'])(sel); f = Rc.([noms{m} '_faux_min'])(sel);
        lignes(end + 1, :) = {nb, sum(sel), noms{m}, median(e), median(f), 100 * sum(f) / max(eps, sum(e)), ...
            median(Rc.([noms{m} '_PA_min'])(sel)), 100 * median(Rc.([noms{m} '_pics_vus'])(sel), 'omitnan'), ...
            100 * median(Rc.([noms{m} '_ev_avec_pic'])(sel), 'omitnan')}; %#ok<AGROW>
    end
end
T4 = cell2table(lignes, 'VariableNames', {'bruit', 'n', 'methode', 'ev_min', 'faux_min', 'pct_faux', 'PA_min', ...
    'pct_pics_findpeaks_vus', 'pct_ev_avec_pic'});
writetable(T4, fullfile(base, 'comparaison_4_methodes.csv'));
disp(T4(strcmp(T4.bruit, "toutes"), :));
fprintf('par bruit (faux/vrais %%) :\n');
for nb = unique(T4.bruit, 'stable')'
    t = T4(strcmp(T4.bruit, nb{1}), :);
    fprintf('%s (n %d) : %s\n', nb{1}, t.n(1), strjoin(arrayfun(@(k) sprintf('%s %.2f ev/min, %.0f %% faux', t.methode{k}, t.ev_min(k), t.pct_faux(k)), 1:height(t), 'UniformOutput', false), ' | '));
end
% figure
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1500 450]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
co = [0.3 0.3 0.3; 0.93 0.60 0.05; 0.85 0.33 0.10; 0.10 0.45 0.80];
cl = setdiff(unique(T4.bruit, 'stable'), {'toutes'}, 'stable');
champs = {'ev_min', 'pct_faux', 'pct_ev_avec_pic'};
tit = {'Events / min (median)', 'False events (inverted trace) / real, %', 'Events with a findpeaks peak (+-2 frames), %'};
for p = 1:3
    ax = nexttile(tl); hold(ax, 'on');
    for m = 1:4
        y = arrayfun(@(c) T4.(champs{p})(strcmp(T4.bruit, cl{c}) & strcmp(T4.methode, noms{m})), 1:numel(cl));
        plot(ax, 1:numel(cl), y, '-o', 'Color', co(m, :), 'MarkerFaceColor', co(m, :), 'LineWidth', 1.5);
    end
    ax.XTick = 1:numel(cl); ax.XTickLabel = cl; xlabel(ax, 'CASCADE noise level'); title(ax, tit{p}); box(ax, 'off');
    if p == 1, legend(ax, {'findpeaks', 'CASCADE resampled 7.5 Hz (old)', 'CASCADE no resampling', 'no resampling + calibrated'}, 'Box', 'off', 'Location', 'northwest'); end
end
title(tl, 'Leo 08-04-2026, 328 cells: findpeaks vs CASCADE GC8m 7.5 Hz 100 ms (same false-event measure: inverted trace)', 'Interpreter', 'none');
exportgraphics(fig, fullfile(base, 'comparaison_4_methodes.png'), 'Resolution', 130);
close(fig);
end

function n = count_ev(X, unitaire, masque)
% nombre d'événements par cellule : suites d'images > 0 (ou un par pic) ;
% masque (facultatif) : événements dont le début est masqué ignorés
if unitaire, n = sum(X > 0, 2); return; end
a = X > 0;
debut = diff([false(size(a, 1), 1), a], 1, 2) == 1;
if nargin > 2, debut = debut & ~masque; end
n = sum(debut, 2);
end

function [vus, avec] = concordance(pics, X)
% % des pics findpeaks avec un PA à <= 2 images ; % des événements avec un pic à <= 2 images
N = size(X, 1); vus = nan(N, 1); avec = nan(N, 1);
for i = 1:N
    lp = find(pics(i, :)); a = X(i, :) > 0;
    d = diff([false a false]); deb = find(d == 1); fin = find(d == -1) - 1;
    if ~isempty(lp)
        prox = movmax(double(a), [2 2]) > 0; vus(i) = mean(prox(lp));
    end
    if ~isempty(deb)
        pp = movmax(double(pics(i, :)), [2 2]) > 0;
        avec(i) = mean(arrayfun(@(e) any(pp(deb(e):fin(e))), 1:numel(deb)));
    end
end
end
