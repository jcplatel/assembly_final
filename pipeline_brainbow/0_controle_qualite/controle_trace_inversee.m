function R = controle_trace_inversee(DFF0, WinRest, fs, modele, hz, dossier, n_proc)
%CONTROLE_TRACE_INVERSEE  (30 nov. 2026, demandé par l'utilisateur)
%   Estime les fausses détections de CASCADE (PA discrets) : CASCADE est
%   lancé sur la vraie trace et sur la trace inversée autour de sa médiane
%   (2*médiane - dF/F0 : même bruit, plus de vrais transients montants).
%   Tout ce qui est trouvé sur la trace inversée est une fausse détection.
%
%   Événement = suite d'images avec >= 1 PA ; taille = somme des PA ; placé
%   à l'image du maximum ; compté s'il est au repos (WinRest).
%   Deux seuils testés : taille >= k PA (k = 1..6), et masse de spike_prob
%   de l'événement >= k (même règle, sur spike_prob > 0,1, comme
%   transient_detection_cascade).
%
%   hz : rééchantillonnage (7.5 pour un modèle 7,5 Hz) ou [] ; les PA sont
%   ramenés aux images d'origine. Caches : <dossier>\reel et <dossier>\inverse.
%   Sortie : une ligne par cellule (bruit CASCADE, taux par min de repos).

if nargin < 7 || isempty(n_proc), n_proc = 24; end
[N, T] = size(DFF0);
repos = false(1, T); repos(WinRest) = true;
min_repos = sum(repos) / fs / 60;
o = struct('cascade_modele', modele, 'cascade_graine', 1, 'cascade_processus', n_proc);
if ~isempty(hz), o.cascade_reechantillonnage_Hz = hz; end
mediane = median(DFF0, 2, 'omitnan');
traces = {DFF0, 2 * mediane - DFF0};
noms = {'reel', 'inverse'};
K = 1:6;
R = table((1:N)', 100 * median(abs(diff(DFF0, 1, 2)), 2, 'omitnan') / sqrt(fs), 'VariableNames', {'cellule', 'bruit'});
for v = 1:2
    d = fullfile(dossier, noms{v});
    if ~isfolder(d), mkdir(d); end
    transient_detection_cascade_discrets(traces{v}, WinRest, [d filesep], fs, o);
    if isempty(hz), suf = ''; else, suf = sprintf('_%gHz', hz); end
    C = load(fullfile(d, ['cascade_discrets_' modele suf '.mat']), 'n_pa');
    P = load(fullfile(d, ['cascade_' modele suf '.mat']), 'spike_prob');
    n_pa = double(C.n_pa); sp = double(P.spike_prob); sp(isnan(sp)) = 0;
    if ~isempty(hz)
        t0 = (0:T - 1) / fs; t_r = 0:1 / hz:t0(end);
        io = min(T, round(t_r * fs) + 1);
        M = sparse(1:numel(io), io, 1, numel(io), T);
        n_pa = full(n_pa * M);
        sp = full(sp * M);            % masse de probabilité par image d'origine
    end
    taille_pa = evenements(n_pa > 0, n_pa, repos);
    taille_sp = evenements(sp > 0.1, sp, repos);
    R.(['PA_min_' noms{v}]) = sum(n_pa(:, repos), 2) / min_repos;
    for k = K
        R.(sprintf('ev_pa%d_%s', k, noms{v})) = cellfun(@(x) sum(x >= k), taille_pa) / min_repos;
        R.(sprintf('ev_sp%d_%s', k, noms{v})) = cellfun(@(x) sum(x >= k), taille_sp) / min_repos;
    end
end
end

function tailles = evenements(actif, valeur, repos)
% tailles des événements (suites d'images actives) dont le maximum est au repos
N = size(actif, 1);
tailles = cell(N, 1);
for i = 1:N
    d = diff([false actif(i, :) false]);
    deb = find(d == 1); fin = find(d == -1) - 1;
    t = zeros(1, numel(deb)); g = false(1, numel(deb));
    for e = 1:numel(deb)
        seg = valeur(i, deb(e):fin(e));
        t(e) = sum(seg);
        [~, m] = max(seg); g(e) = repos(deb(e) + m - 1);
    end
    tailles{i} = t(g);
end
end
