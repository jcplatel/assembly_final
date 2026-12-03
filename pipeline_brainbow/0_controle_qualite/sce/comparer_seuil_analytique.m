function T = comparer_seuil_analytique(racine, nNull)
%COMPARER_SEUIL_ANALYTIQUE  Seuil des SCE : règle 'fdr' par décalages
%   circulaires (SCE_detection5) contre un seuil analytique.
%   Nul analytique : cellules indépendantes, cellule i active dans une
%   fenêtre de (synchronous_frames + 1) trames de repos avec la probabilité
%   p_i observée -> nombre de cellules co-actives ~ binomiale de Poisson
%   (exacte, par convolutions). Idée de la collègue (« hypergéométrique » :
%   loi exacte pour 2 cellules ; la binomiale de Poisson la généralise).
%   Pour chaque session (pretraitement.mat d'A108, hors hétérozygotes) :
%     s_enregistre   seuil utilisé (opts.sce_n_cells_threshold_calcule)
%     s_fdr          règle fdr refaite (nNull décalages circulaires)
%     s_ana_fdr      même règle (20 %), en fenêtres : hasard Nfen x P(X > s)
%                    contre fenêtres observées au-dessus de s
%     s_ana_p95/p99  95e / 99e percentile de la loi par fenêtre
%     s_ana_bonf     plus petit s avec Nfen x P(X > s) <= 0,05
%     ratio_queue    P(X > s_fdr) circulaire / analytique (validation de la loi)
%     nSCE_*         SCE détectés à chaque seuil
%   2 déc. 2026.
if nargin < 1 || isempty(racine)
    racine = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
end
if nargin < 2, nNull = 20; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(ici), '..', '1_fonctionnel'));
f = dir(fullfile(racine, '*', 'pretraitement.mat'));
f = f(~contains({f.folder}, {'444112', '444118'}));
n = numel(f);
L = cell(n, 1);
for k = 1:n
    [~, nom] = fileparts(f(k).folder);
    S = load(fullfile(f(k).folder, f(k).name), 'Raster', 'WinRest', 'bad_frames', 'opts');
    o = S.opts; sf = o.synchronous_frames; mpd = o.MinPeakDistancesce;
    Nz = size(S.Raster, 2);
    bad = false(1, Nz); bad(logical(S.bad_frames(:)')) = true;
    bad = logical(movmax(double(bad), [(o.SG_window - 1) / 2, (o.SG_window - 1) / 2]));
    repos = false(1, Nz); repos(S.WinRest) = true; repos = repos & ~bad;
    Rast = double(S.Raster > 0); Rast(:, bad) = 0;

    % règle fdr comme SCE_detection5
    oc = o; oc.sce_n_cells_threshold = o.sce_minimum; oc.max_cells_SCE = 150;
    [seuils, N_obs, N_has] = courbe_SCE_hasard(Rast, repos, oc, Inf, nNull, 1);
    s_fdr = regle_fdr(seuils, N_has, N_obs, o.sce_fdr);

    % loi analytique par fenêtre
    R = Rast(:, repos); Nr = size(R, 2);
    W = movmax(R, [0 sf], 2); W = W(:, 1:Nr - sf); Nfen = size(W, 2);
    p = mean(W, 2);
    pmf = binom_poisson(p);                    % pmf(j+1) = P(X = j)
    queue = flip(cumsum(flip(pmf)));           % queue(j+1) = P(X >= j)
    Pgt = @(s) queue(min(s + 2, numel(queue)));  % P(X > s)
    Nh_ana = arrayfun(@(s) Nfen * Pgt(s), seuils);
    % fenêtres contre fenêtres (le hasard analytique compte des fenêtres,
    % pas des pics) ; seuils sans fenêtre observée ignorés
    Mobs = activite_cosynchrone(R, sf);
    Nobs_fen = arrayfun(@(s) sum(Mobs > s), seuils);
    ok = Nobs_fen > 0;
    s_ana_fdr = regle_fdr(seuils(ok), Nh_ana(ok), Nobs_fen(ok), o.sce_fdr);
    cdf = cumsum(pmf);
    s_p95 = find(cdf >= 0.95, 1) - 1; s_p99 = find(cdf >= 0.99, 1) - 1;
    s_bonf = find(Nfen * [queue(2:end); 0] <= 0.05, 1) - 1;

    % validation : queue circulaire (par fenêtre) au seuil fdr
    rng(7); nb = 0;
    for r = 1:nNull
        Rn = zeros(size(R));
        for c = 1:size(R, 1), Rn(c, :) = circshift(R(c, :), randi(Nr)); end
        M = activite_cosynchrone(Rn, sf);
        nb = nb + mean(M > s_fdr) / nNull;
    end
    ratio_queue = nb / max(Pgt(s_fdr), eps);

    nsce = @(s) sum(N_obs(seuils == s));
    nsce_s = @(s) nsce_tous(Rast, repos, sf, mpd, s);
    L{k} = {nom, size(R, 1), Nr, mean(p) * 100, o.sce_n_cells_threshold_calcule, s_fdr, s_ana_fdr, ...
        s_p95, s_p99, s_bonf, ratio_queue, nsce_s(s_fdr), nsce_s(s_ana_fdr), nsce_s(s_p95), nsce_s(s_bonf)};
    fprintf('%s : fdr %d, analytique %d, p95 %d, bonf %d\n', nom, s_fdr, s_ana_fdr, s_p95, s_bonf);
end
T = cell2table(vertcat(L{:}), 'VariableNames', {'session', 'n_cell', 'n_trames_repos', 'p_moy_pct', ...
    's_enregistre', 's_fdr', 's_ana_fdr', 's_ana_p95', 's_ana_p99', 's_ana_bonf', 'ratio_queue', ...
    'nSCE_fdr', 'nSCE_ana_fdr', 'nSCE_p95', 'nSCE_bonf'});
end

function s = regle_fdr(seuils, N_has, N_obs, q)
trop = N_has > q * N_obs;
d = find(trop, 1, 'last');
if isempty(d), s = seuils(1); else, s = seuils(d) + 1; end
end

function pmf = binom_poisson(p)
pmf = zeros(numel(p) + 1, 1); pmf(1) = 1;
for i = 1:numel(p)
    pmf(2:end) = pmf(2:end) * (1 - p(i)) + pmf(1:end-1) * p(i);
    pmf(1) = pmf(1) * (1 - p(i));
end
end

function n = nsce_tous(Rast, repos, sf, mpd, s)
% comme SCE_detection5 : MAct sur toute la session, raster hors repos à 0
Rr = Rast; Rr(:, ~repos) = 0;
M = activite_cosynchrone(Rr, sf);
if max(M) <= s, n = 0; return, end
pk = findpeaks(double(M), 'MinPeakHeight', s, 'MinPeakDistance', mpd);
n = sum(pk <= 150);
end
