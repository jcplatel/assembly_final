function R = evenements_fneu_champ(dossier_data, dossier_pre, dossier_sortie)
% EVENEMENTS_FNEU_CHAMP  Bosses du neuropile moyen du champ et SCE.
%   Analyse par événement (28 nov. 2026) : un événement global du réseau
%   compatible avec un ripple ?
%   1. Bosses du Fneu moyen du champ au repos (sans regarder les cellules) :
%      Fneu moyen des ROI iscell -> dF/F (médiane glissante 30 s) ->
%      passe-haut (- médiane glissante 3 s) -> z robuste (médiane / MAD du
%      repos) -> findpeaks (z >= 3, 6 images d'écart).
%   2. Coïncidence avec les SCE (± 2 images) contre décalages circulaires
%      des bosses sur la ligne de temps du repos (1000 tirages, >= 10 s).
%      SCE redétectées sur F - 0,7 Fneu (le pipeline les détecte sur F brut,
%      où la coïncidence serait fabriquée) ; SCE du pipeline en comparaison.
%   3. Artefacts : déplacement (ops.xoff/yoff), corrXY et vitesse autour des
%      bosses contre des temps de repos tirés au hasard.
%   4. Comparaison aux ripples : fréquence, repos / course, amplitude contre
%      recrutement, uniformité spatiale (4 quadrants du champ).
%   Lecture seule des données ; tout est écrit dans dossier_sortie.

if ~isfolder(dossier_sortie), mkdir(dossier_sortie); end
rng(1);

%% Chargement
A = load(fullfile(dossier_data, 'Fall.mat'), 'F', 'Fneu', 'iscell', 'ops', 'stat');
P = load(fullfile(dossier_pre, 'pretraitement.mat'), 'sampling_rate', 'WinRest', ...
    'WinActive', 'bad_frames', 'TRace', 'speed', 'Race');
fs = P.sampling_rate;
ic = A.iscell(:, 1) > 0;
F  = double(A.F(ic, :));  Fn = double(A.Fneu(ic, :));
st = A.stat(ic);
[N, T] = size(F);
t = (0:T-1) / fs;

repos = false(1, T); repos(P.WinRest) = true;
course = false(1, T); course(P.WinActive) = true;
bad = logical(P.bad_frames(:)');
repos_ok = repos & ~bad;
course_ok = course & ~bad;

dx = double(A.ops.xoff(:)'); dy = double(A.ops.yoff(:)');
corrXY = double(A.ops.corrXY(:)');
dep = [0, hypot(diff(dx), diff(dy))];          % déplacement image à image (px)
vit = double(P.speed(:)');

%% 1. Fneu moyen du champ -> z robuste
g = mean(Fn, 1);
gb = movmedian(g, round(30 * fs));
gd = (g - gb) ./ gb;
gh = gd - movmedian(gd, round(3 * fs));
z = zrobuste(gh, repos_ok);

seuil_z = 3; mpd = 6;
ev_repos = bosses(z, repos_ok, seuil_z, mpd);
ev_course = bosses(z, course_ok, seuil_z, mpd);
duree_repos_min = sum(repos_ok) / fs / 60;
duree_course_min = sum(course_ok) / fs / 60;

%% SCE sur F - 0,7 Fneu (et contrôle sur F brut, même méthode)
[sce_c, nact_c, thr_c, ras_c] = detecter_sce(F - 0.7 * Fn, repos_ok, fs);
[sce_b, ~, thr_b] = detecter_sce(F, repos_ok, fs);
sce_p = P.TRace(:)';                           % SCE du pipeline (F brut, CASCADE)

%% 2. Coïncidence
fen = 2; nperm = 1000;
C.corr  = coincidence(ev_repos, sce_c, repos_ok, fen, nperm, fs);
C.brut  = coincidence(ev_repos, sce_b, repos_ok, fen, nperm, fs);
C.pipe  = coincidence(ev_repos, sce_p, repos_ok, fen, nperm, fs);

%% 3. Artefacts autour des bosses
lag = -round(3 * fs):round(3 * fs);
sig = struct('dep', dep, 'corrXY', corrXY, 'vit', vit, 'z', z);
noms = fieldnames(sig);
pos_repos = find(repos_ok);
for k = 1:numel(noms)
    s = sig.(noms{k});
    PE.(noms{k}) = peri(s, ev_repos, lag);
    H = zeros(200, numel(lag));
    for r = 1:200
        H(r, :) = peri(s, pos_repos(randi(numel(pos_repos), 1, numel(ev_repos))), lag);
    end
    PE_hasard.(noms{k}) = prctile(H, [2.5 50 97.5], 1);
end
% classement événement par événement
dep_ref = prctile(dep(repos_ok), 99);
cxy_ref = median(corrXY(repos_ok)) - 3 * 1.4826 * mad(corrXY(repos_ok), 1);
mouv = false(size(ev_repos));
for i = 1:numel(ev_repos)
    w = max(1, ev_repos(i) - 2):min(T, ev_repos(i) + 2);
    mouv(i) = any(dep(w) > dep_ref) || any(corrXY(w) < cxy_ref) || any(vit(w) > 1);
end
ev_propres = ev_repos(~mouv);
C.corr_propres = coincidence(ev_propres, sce_c, repos_ok, fen, nperm, fs);

%% 4. Comparaison avec les ripples
% amplitude contre recrutement (nb de cellules actives, F corrigé, ± 1 image)
nact_ev = arrayfun(@(e) max(nact_c(max(1, e-1):min(T, e+1))), ev_repos);
amp_ev = z(ev_repos);
[rho_amp, p_amp] = corr(amp_ev(:), nact_ev(:), 'type', 'Spearman');
% uniformité spatiale : Fneu par quadrant
med = cell2mat(cellfun(@(s) double(s.med(:)'), st(:), 'uni', 0));   % [y x]
yc = median(med(:, 1)); xc = median(med(:, 2));
q = 1 + (med(:, 1) > yc) + 2 * (med(:, 2) > xc);
zq = zeros(4, T);
for k = 1:4
    gk = mean(Fn(q == k, :), 1);
    gk = (gk - movmedian(gk, round(30 * fs))) ./ movmedian(gk, round(30 * fs));
    gk = gk - movmedian(gk, round(3 * fs));
    zq(k, :) = zrobuste(gk, repos_ok);
end
zq_ev = zq(:, ev_repos);
frac_4quadrants = mean(all(zq_ev > 2, 1));
frac_1quadrant = mean(sum(zq_ev > 2, 1) == 1);
rq = corr(zq(:, repos_ok)');
r_quadrants = mean(rq(triu(true(4), 1)));

% spectre (contrôle d'artefacts) : repos, segments >= 30 s
[Pg, fP] = spectre_repos(gd, repos_ok, fs);
[Pd, ~]  = spectre_repos(dep, repos_ok, fs);
[Pc, ~]  = spectre_repos(corrXY, repos_ok, fs);

%% Bilan
R = struct();
R.n_cellules = N; R.fs = fs;
R.duree_repos_min = duree_repos_min; R.duree_course_min = duree_course_min;
R.n_bosses_repos = numel(ev_repos);
R.taux_repos_par_min = numel(ev_repos) / duree_repos_min;
R.taux_course_par_min = numel(ev_course) / duree_course_min;
R.n_sce_corrige = numel(sce_c); R.seuil_sce_corrige = thr_c;
R.n_sce_brut = numel(sce_b); R.seuil_sce_brut = thr_b;
R.n_sce_pipeline = numel(sce_p);
R.taux_sce_corrige_par_min = numel(sce_c) / duree_repos_min;
R.coincidence = C;
R.n_bosses_mouvement = sum(mouv);
R.frac_bosses_mouvement = mean(mouv);
R.seuils_mouvement = struct('dep_px', dep_ref, 'corrXY', cxy_ref, 'vitesse', 1);
R.rho_amplitude_recrutement = rho_amp; R.p_amplitude_recrutement = p_amp;
R.frac_bosses_4quadrants = frac_4quadrants;
R.frac_bosses_1quadrant = frac_1quadrant;
R.r_moyen_quadrants = r_quadrants;
R.ev_repos = ev_repos; R.ev_course = ev_course; R.mouv = mouv;
R.sce_corrige = sce_c; R.sce_brut = sce_b;
R.amp_ev = amp_ev; R.nact_ev = nact_ev;
R.PE = PE; R.PE_hasard = PE_hasard; R.lag_s = lag / fs;
save(fullfile(dossier_sortie, 'evenements_fneu.mat'), 'R', 'z', 'zq', 'nact_c', '-v7.3');

figure_bilan(R, t, z, nact_c, repos_ok, sce_c, Pg, Pd, Pc, fP, dossier_sortie);
ecrire_resume(R, dossier_sortie);
end

%% ------------------------------------------------------------------------
function z = zrobuste(x, masque)
m = median(x(masque)); s = 1.4826 * mad(x(masque), 1);
z = (x - m) / s;
end

function ev = bosses(z, masque, seuil, mpd)
y = z; y(~masque) = -Inf;
[~, ev] = findpeaks(y, 'MinPeakHeight', seuil, 'MinPeakDistance', mpd);
ev = ev(masque(ev));
end

function [sce, nact, thr, ras] = detecter_sce(X, repos, fs)
% dF/F (8e percentile glissant 60 s), Savitzky-Golay 7, pics > 3,09 bruit
[N, T] = size(X);
w = round(60 * fs); pas = 10;
c = 1:pas:T; B = zeros(N, numel(c));
for k = 1:numel(c)
    i0 = max(1, c(k) - floor(w/2)); i1 = min(T, c(k) + floor(w/2));
    B(:, k) = prctile(X(:, i0:i1), 8, 2);
end
B = interp1(c, B', 1:T, 'linear', 'extrap')';
D = (X - B) ./ abs(B);
D = sgolayfilt(D, 2, 7, [], 2);
r = D - movmedian(D, round(3 * fs), 2);
bruit = 1.4826 * mad(r(:, repos), 1, 2);
ras = false(N, T);
for i = 1:N
    y = D(i, :); y(~repos) = -Inf;
    [~, p] = findpeaks(y, 'MinPeakHeight', 3.09 * bruit(i) + median(D(i, repos)), ...
        'MinPeakDistance', 2);
    ras(i, p) = true;
end
nact = movsum(double(ras), [0 1], 2); nact = sum(nact > 0, 1);
% seuil : 99,9e percentile des sommes après décalage circulaire par cellule
idx = find(repos); Rr = ras(:, idx); nr = numel(idx);
S = zeros(100, nr);
for s = 1:100
    Rs = false(N, nr);
    for i = 1:N, Rs(i, :) = circshift(Rr(i, :), randi(nr)); end
    S(s, :) = sum(movsum(double(Rs), [0 1], 2) > 0, 1);
end
thr = max(5, prctile(S(:), 99.9));
y = nact; y(~repos) = -Inf;
[~, sce] = findpeaks(y, 'MinPeakHeight', thr, 'MinPeakDistance', 6);
end

function C = coincidence(ev, sce, repos, fen, nperm, fs)
% fraction des bosses à <= fen images d'une SCE, contre décalages circulaires
% des bosses sur la ligne de temps du repos (décalage >= 10 s)
idx = find(repos); nr = numel(idx);
rang = zeros(1, numel(repos)); rang(idx) = 1:nr;
er = rang(ev); er = er(er > 0);
sr = rang(sce); sr = sr(sr > 0);
proche = @(e) mean(arrayfun(@(x) any(abs(sr - x) <= fen), e));
obs = proche(er);
nul = zeros(1, nperm); mind = round(10 * fs);
for p = 1:nperm
    d = mind + randi(nr - 2 * mind);
    nul(p) = proche(mod(er - 1 + d, nr) + 1);
end
C = struct('n_ev', numel(er), 'n_sce', numel(sr), 'obs', obs, ...
    'hasard_median', median(nul), 'hasard_95', prctile(nul, 95), ...
    'rapport', obs / median(nul), 'p', (1 + sum(nul >= obs)) / (1 + nperm), ...
    'frac_sce_avec_bosse', mean(arrayfun(@(x) any(abs(er - x) <= fen), sr)));
end

function m = peri(s, ev, lag)
T = numel(s); M = nan(numel(ev), numel(lag));
for i = 1:numel(ev)
    j = ev(i) + lag; ok = j >= 1 & j <= T;
    M(i, ok) = s(j(ok));
end
m = mean(M, 1, 'omitnan');
end

function [Pm, f] = spectre_repos(x, repos, fs)
d = diff([0 repos 0]); a = find(d == 1); b = find(d == -1) - 1;
L = round(30 * fs); Pm = []; n = 0;
for k = 1:numel(a)
    if b(k) - a(k) + 1 < L, continue, end
    [p, f] = pwelch(x(a(k):b(k)) - mean(x(a(k):b(k))), hann(L), round(L/2), L, fs);
    if isempty(Pm), Pm = p; else, Pm = Pm + p; end
    n = n + 1;
end
if n == 0, f = []; Pm = []; else, Pm = Pm / n; end
end

function figure_bilan(R, t, z, nact, repos, sce, Pg, Pd, Pc, f, dossier)
fig = figure('Visible', 'off', 'Position', [50 50 1400 950]);
tl = tiledlayout(fig, 3, 4, 'TileSpacing', 'compact');
% A : extrait de 120 s
nexttile(tl, [1 4]);
i0 = find(t >= 200, 1); w = i0:min(numel(t), i0 + round(120 * R.fs));
yyaxis left; plot(t(w), z(w), 'k'); hold on
e = R.ev_repos(R.ev_repos >= w(1) & R.ev_repos <= w(end));
plot(t(e), z(e), 'rv', 'MarkerFaceColor', 'r'); ylabel('Fneu champ (z)')
yyaxis right; plot(t(w), nact(w), 'Color', [0.2 0.5 0.9]);
s = sce(sce >= w(1) & sce <= w(end)); plot(t(s), nact(s), 'b^');
ylabel('cellules actives (F - 0,7 Fneu)'); xlabel('temps (s)')
title('A. Bosses du Fneu (rouge) et SCE sur F corrigé (bleu)')
% B-E : péri-événements
noms = {'z', 'dep', 'corrXY', 'vit'};
tit = {'B. Fneu champ (z)', 'C. déplacement image (px)', 'D. corrXY', 'E. vitesse'};
for k = 1:4
    nexttile(tl);
    H = R.PE_hasard.(noms{k});
    fill([R.lag_s fliplr(R.lag_s)], [H(1, :) fliplr(H(3, :))], [0.85 0.85 0.85], ...
        'EdgeColor', 'none'); hold on
    plot(R.lag_s, R.PE.(noms{k}), 'r', 'LineWidth', 1.5);
    xline(0, ':'); title(tit{k}); xlabel('temps / bosse (s)')
end
% F : amplitude contre recrutement
nexttile(tl);
scatter(R.nact_ev, R.amp_ev, 12, double(R.mouv), 'filled'); colormap(gca, [0 0 0; 1 0.5 0]);
xlabel('cellules actives (± 1 image)'); ylabel('amplitude (z)');
title(sprintf('F. rho = %.2f (p = %.1g) ; orange = mouvement', ...
    R.rho_amplitude_recrutement, R.p_amplitude_recrutement))
% G : coïncidence
nexttile(tl);
C = R.coincidence; nm = {'corr', 'corr_propres', 'brut', 'pipe'};
lab = {'F corr.', 'F corr. sans mvt', 'F brut', 'pipeline'};
o = cellfun(@(n) C.(n).obs, nm); h = cellfun(@(n) C.(n).hasard_median, nm);
h95 = cellfun(@(n) C.(n).hasard_95, nm);
bar([o; h]'); hold on; plot(1:4, h95, 'k_', 'MarkerSize', 20);
set(gca, 'XTickLabel', lab); ylabel('bosses à ± 0,2 s d''une SCE')
legend({'observé', 'hasard (médiane)'}, 'Location', 'northwest'); title('G. Coïncidence')
% H : spectres
nexttile(tl);
if ~isempty(f)
    loglog(f, Pg / max(Pg), 'k', f, Pd / max(Pd), 'r', f, Pc / max(Pc), 'b');
    legend({'Fneu champ', 'déplacement', 'corrXY'}, 'Location', 'southwest');
    xlabel('fréquence (Hz)'); title('H. Spectres au repos (normalisés)')
end
exportgraphics(fig, fullfile(dossier, 'evenements_fneu.png'), 'Resolution', 150);
close(fig);
end

function ecrire_resume(R, dossier)
fid = fopen(fullfile(dossier, 'resume.txt'), 'w', 'n', 'UTF-8');
C = R.coincidence;
fprintf(fid, 'cellules %d ; repos %.1f min ; course %.1f min\n', R.n_cellules, R.duree_repos_min, R.duree_course_min);
fprintf(fid, 'bosses Fneu repos %d (%.2f /min) ; course %.2f /min\n', R.n_bosses_repos, R.taux_repos_par_min, R.taux_course_par_min);
fprintf(fid, 'SCE F corrigé %d (seuil %g cellules, %.2f /min) ; F brut %d (seuil %g) ; pipeline %d\n', ...
    R.n_sce_corrige, R.seuil_sce_corrige, R.taux_sce_corrige_par_min, R.n_sce_brut, R.seuil_sce_brut, R.n_sce_pipeline);
nm = fieldnames(C);
for k = 1:numel(nm)
    c = C.(nm{k});
    fprintf(fid, 'coinc %-13s bosses %4d : obs %.3f, hasard %.3f [95%% %.3f], x%.2f, p %.4f ; SCE avec bosse %.3f\n', ...
        nm{k}, c.n_ev, c.obs, c.hasard_median, c.hasard_95, c.rapport, c.p, c.frac_sce_avec_bosse);
end
fprintf(fid, 'bosses avec mouvement %d (%.1f %%)\n', R.n_bosses_mouvement, 100 * R.frac_bosses_mouvement);
fprintf(fid, 'amplitude vs recrutement rho %.3f p %.2g\n', R.rho_amplitude_recrutement, R.p_amplitude_recrutement);
fprintf(fid, 'quadrants : 4/4 > 2 z %.3f ; 1 seul %.3f ; r moyen %.3f\n', R.frac_bosses_4quadrants, R.frac_bosses_1quadrant, R.r_moyen_quadrants);
fclose(fid);
end
