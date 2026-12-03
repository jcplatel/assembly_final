function [n_pa, info] = cascade_discrets_calibres(DFF0, fs, opts)
%CASCADE_DISCRETS_CALIBRES  (1er déc. 2026, demandé par l'utilisateur)
%   PA discrets de CASCADE sans les PA isolés créés par le bruit : seuil sur
%   la masse des événements, calibré sur la trace inversée.
%   Pas encore branché dans le pipeline (fonction autonome, en test).
%
%   1. CASCADE (spike_prob) et PA discrets (infer_discrete_spikes) sur la
%      vraie trace et sur la trace inversée autour de sa médiane
%      (2·médiane − dF/F0) : même bruit (blanc ou lent), plus de transients
%      montants. Tout ce qui est trouvé sur la trace inversée est faux.
%   2. Événements = suites d'images où spike_prob > opts.support (0,04,
%      comme le support interne de CASCADE), trous d'une image comblés ;
%      masse = somme de spike_prob ; placé au maximum.
%   3. Sur la trace inversée, on ignore les événements qui suivent un vrai
%      événement fort (masse >= opts.masse_forte) : un transient retourné
%      remonte lentement et peut créer de faux PA. On ne compte que le temps
%      non masqué.
%   4. Seuil sur la masse, deux modes (opts.mode) :
%      'taux' (défaut) : plus petite masse m telle que le taux de faux
%         événements (>= m') reste <= opts.lambda par minute de repos pour
%         tout m' >= m. Taux estimé sur les opts.n_voisins cellules de bruit
%         le plus proche (la cellule comprise) : ne dépend que du bruit, pas
%         de l'activité de la cellule.
%      'fdr' : par cellule, fausses(>= m') / vraies(>= m') <= opts.alpha.
%   5. On garde les PA discrets de CASCADE dans les événements retenus
%      (élargis de opts.marge images du modèle). Seuls les événements au
%      repos servent au calibrage ; les PA gardés le sont partout.
%      'fixe' (1er déc., choisi à l'œil par l'utilisateur) : même seuil
%         opts.masse_min pour toutes les cellules, plus opts.pic_min sur la
%         probabilité maximale de l'événement (0 = sans). La trace inversée
%         ne sert plus qu'à estimer les faux (info), pas à fixer le seuil.
%   Validation croisée : seuil appris sur une moitié du film, faux mesurés
%   sur l'autre (info.vc : taux de faux par min et faux / vrais).
%   1er déc. (demandé par l'utilisateur) : opts.vc_blocs_s (défaut [] =
%   moitiés comme avant) = blocs alternés de cette durée répartis en
%   opts.vc_groupes groupes (défaut 4 ; bloc b -> groupe mod(b-1, G)+1) :
%   pour chaque groupe, seuil appris sur les autres groupes, faux mesurés sur
%   lui. Chaque groupe couvre ainsi tout le film (course, photoblanchiment).
%
%   opts : modele, hz (rééchantillonnage, [] sinon), dossier (caches
%   <dossier>\reel et \inverse), repos (logique 1 x T, défaut : tout), mode,
%   lambda (0,05 /min), n_voisins (30), alpha (0,05), support (0,04),
%   grille (0.5:0.25:8), masse_forte (2), masque_avant_s (0,5),
%   masque_apres_s (3), marge (2), graine (1), processus (24).
%   n_pa : cellules x images d'origine, nombre de PA gardés.
[N, T] = size(DFF0);
o = struct('modele', 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise', 'hz', 7.5, 'dossier', '', ...
    'repos', true(1, T), 'mode', 'taux', 'lambda', 0.05, 'n_voisins', 30, 'alpha', 0.05, ...
    'support', 0.04, 'grille', 0.5:0.25:8, 'masse_forte', 2, 'masque_avant_s', 0.5, ...
    'masque_apres_s', 3, 'marge', 2, 'graine', 1, 'processus', 24, 'vc_blocs_s', [], 'vc_groupes', 4, ...
    'masque_eleve_sigma', [], 'masque_creux_sigma', [], 'marge_course_s', [], 'seuil_min', [], ...
    'masse_min', 0.7, 'pic_min', 0);
if nargin >= 3, for f = fieldnames(opts)', o.(f{1}) = opts.(f{1}); end, end
if isempty(o.dossier), error('opts.dossier requis (caches CASCADE)'); end
if isempty(o.pic_min), o.pic_min = 0; end
G = o.grille(:)';
if strcmp(o.mode, 'fixe'), G = unique([G, o.masse_min]); end   % seuil fixe exactement sur la grille

% ---------- CASCADE sur vraie trace et trace inversée (caches)
oc = struct('cascade_modele', o.modele, 'cascade_graine', o.graine, 'cascade_processus', o.processus);
if ~isempty(o.hz), oc.cascade_reechantillonnage_Hz = o.hz; suf = sprintf('_%gHz', o.hz); else, suf = ''; end
traces = {DFF0, 2 * median(DFF0, 2, 'omitnan') - DFF0};
noms = {'reel', 'inverse'};
sp = cell(1, 2); np = cell(1, 2);
for v = 1:2
    d = fullfile(o.dossier, noms{v}); if ~isfolder(d), mkdir(d); end
    transient_detection_cascade_discrets(traces{v}, 1:T, [d filesep], fs, oc);
    P = load(fullfile(d, ['cascade_' o.modele suf '.mat']), 'spike_prob');
    C = load(fullfile(d, ['cascade_discrets_' o.modele suf '.mat']), 'n_pa');
    s = double(P.spike_prob); s(isnan(s)) = 0;
    sp{v} = s; np{v} = double(C.n_pa);
end
Tm = size(sp{1}, 2);
if isempty(o.hz), fm = fs; io = 1:T; else
    fm = o.hz; t_r = (0:Tm - 1) / fm; io = min(T, round(t_r * fs) + 1);
end
repos = logical(o.repos(io));
bruit = 100 * median(abs(diff(DFF0, 1, 2)), 2, 'omitnan') / sqrt(fs);
masque_av = round(o.masque_avant_s * fm); masque_ap = round(o.masque_apres_s * fm);
if isempty(o.vc_blocs_s)
    moitie = false(1, Tm); moitie(1:floor(Tm / 2)) = true;
    groupes = {moitie, ~moitie};              % 1re moitié, 2e moitié
else
    bloc = floor((0:Tm - 1) / max(1, round(o.vc_blocs_s * fm)));
    g_img = mod(bloc, o.vc_groupes) + 1;
    groupes = arrayfun(@(g) g_img == g, 1:o.vc_groupes, 'UniformOutput', false);
end
nG = numel(groupes);
parts = [{true(1, Tm)}, groupes];             % tout, puis chaque groupe test

% ---------- masques supplémentaires du modèle nul (1er déc., demandé par
% l'utilisateur ; inactifs si les options sont vides) :
%   masque_eleve_sigma : images où la vraie trace lissée 0,5 s dépasse
%       médiane du repos + k·σ (toute la fin des bouffées), -0,5 s / +1 s ;
%   masque_creux_sigma : images où la vraie trace passe sous médiane − k·σ
%       (creux d'artefact, sans équivalent positif), ±1 s ;
%   marge_course_s [avant après] : temps exclu autour de chaque période hors
%       repos (course, bad frames).
%   σ = 1,4826·MAD(diff)/√2 par cellule. Ces masques ne servent qu'au
%   calibrage (temps et faux comptés), pas à la détection.
msq_supp = false(N, Tm);
if ~isempty(o.masque_eleve_sigma) || ~isempty(o.masque_creux_sigma) || ~isempty(o.marge_course_s)
    M = false(N, T);
    rep0 = logical(o.repos(:)');
    med = arrayfun(@(i) median(DFF0(i, rep0), 'omitnan'), (1:N)');
    sig = 1.4826 * median(abs(diff(DFF0, 1, 2) - median(diff(DFF0, 1, 2), 2, 'omitnan')), 2, 'omitnan') / sqrt(2);
    if ~isempty(o.masque_eleve_sigma)
        xs = movmean(DFF0, max(1, round(0.5 * fs)), 2, 'omitnan');
        B = xs > med + o.masque_eleve_sigma * sig;
        M = M | dilater(B, round(0.5 * fs), round(1 * fs));
    end
    if ~isempty(o.masque_creux_sigma)
        B = DFF0 < med - o.masque_creux_sigma * sig;
        M = M | dilater(B, round(1 * fs), round(1 * fs));
    end
    if ~isempty(o.marge_course_s)
        B = repmat(~rep0, N, 1);
        M = M | dilater(B, round(o.marge_course_s(1) * fs), round(o.marge_course_s(end) * fs));
    end
    msq_supp = M(:, io);
end

% ---------- événements, masque, comptes par cellule (et par partie du film)
E = struct('d1', {}, 'f1', {}, 'm1', {}, 'p1', {}, 'm2', {}, 'p2', {}, 'ok2', {}, 'min_nul', {}, 'min_vrai', {});
for i = 1:N
    [d1, f1, m1, p1] = evenements(sp{1}(i, :), o.support);
    [~, ~, m2, p2] = evenements(sp{2}(i, :), o.support);
    msq = false(1, Tm);
    for e = find(m1 >= o.masse_forte)
        msq(max(1, d1(e) - masque_av):min(Tm, f1(e) + masque_ap)) = true;
    end
    msq = msq | msq_supp(i, :);
    % filtre sur le pic de probabilité (opts.pic_min) : un événement dont la
    % probabilité maximale reste sous pic_min n'existe pas (réel et inversé)
    if o.pic_min > 0
        m1(sp{1}(i, p1) < o.pic_min) = -Inf; m2(sp{2}(i, p2) < o.pic_min) = -Inf;
    end
    min_nul = cellfun(@(P) sum(repos & P & ~msq) / fm / 60, parts);
    min_vrai = cellfun(@(P) sum(repos & P) / fm / 60, parts);
    E(i) = struct('d1', d1, 'f1', f1, 'm1', m1, 'p1', p1, 'm2', m2, 'p2', p2, ...
        'ok2', ~msq(p2) & repos(p2), 'min_nul', min_nul, 'min_vrai', min_vrai);
end
% courbes : vrais(>= g) et faux(>= g) par cellule, par partie
nP = numel(parts);
NV = zeros(N, numel(G), nP); NF = zeros(N, numel(G), nP);
for i = 1:N
    for k = 1:nP
        P = parts{k};
        mv = E(i).m1(repos(E(i).p1) & P(E(i).p1));
        mf = E(i).m2(E(i).ok2 & P(E(i).p2));
        NV(i, :, k) = sum(mv(:) >= G, 1);
        NF(i, :, k) = sum(mf(:) >= G, 1);
    end
end
MN = reshape([E.min_nul], nP, N)';    % minutes de repos non masquées
MV = reshape([E.min_vrai], nP, N)';
% parties d'apprentissage : tout moins le groupe test (comptes additifs)
for g = 1:nG
    NV(:, :, nP + g) = NV(:, :, 1) - NV(:, :, 1 + g);
    NF(:, :, nP + g) = NF(:, :, 1) - NF(:, :, 1 + g);
    MN(:, nP + g) = MN(:, 1) - MN(:, 1 + g);
    MV(:, nP + g) = MV(:, 1) - MV(:, 1 + g);
end
[~, ordre] = sort(bruit);
rang(ordre) = 1:N;
voisins = cell(N, 1);
for i = 1:N
    h = floor(o.n_voisins / 2);
    a = max(1, min(rang(i) - h, N - o.n_voisins + 1)); b = min(N, a + o.n_voisins - 1);
    voisins{i} = ordre(a:b);
end

% ---------- seuils (tout le film) et validation croisée
seuils = @(k) arrayfun(@(i) seuil_cellule(i, k), (1:N)');
seuil = seuils(1);
vc = zeros(nG, 3);                   % [faux, vrais, minutes] sur le groupe test
for g = 1:nG
    kA = nP + g; kB = 1 + g;          % apprentissage = autres groupes ; test = groupe g
    sA = seuils(kA);
    for i = 1:N
        j = find(G >= sA(i), 1);
        if isempty(j), continue; end
        vc(g, :) = vc(g, :) + [NF(i, j, kB) * MV(i, kB) / max(MN(i, kB), eps), NV(i, j, kB), MV(i, kB)];
    end
end

% ---------- PA gardés
garde = false(N, Tm); n_ev = zeros(N, 1); faux_min = nan(N, 1);
for i = 1:N
    if ~isfinite(seuil(i)), continue; end
    k = find(E(i).m1 >= seuil(i));
    n_ev(i) = sum(repos(E(i).p1(k)));
    for e = k
        garde(i, max(1, E(i).d1(e) - o.marge):min(Tm, E(i).f1(e) + o.marge)) = true;
    end
    j = find(G >= seuil(i), 1);
    v = voisins{i};
    faux_min(i) = sum(NF(v, j, 1)) / sum(MN(v, 1));
end
n_m = np{1} .* garde;
if isempty(o.hz), n_pa = n_m; else, n_pa = full(n_m * sparse(1:Tm, io, 1, Tm, T)); end
info = struct('seuil_masse', seuil, 'bruit', bruit, 'evenements_gardes', n_ev, ...
    'faux_par_min_estime', faux_min, 'PA_bruts', sum(np{1}, 2), 'PA_gardes', sum(n_m, 2), ...
    'vc_faux_par_min', vc(:, 1) ./ vc(:, 3), 'vc_faux_sur_vrais', vc(:, 1) ./ max(1, vc(:, 2)), ...
    'vc_comptes', vc, 'opts', o);

    function s = seuil_cellule(i, k)
        if strcmp(o.mode, 'fixe'), s = o.masse_min; return; end   % même seuil pour toutes les cellules
        if strcmp(o.mode, 'taux')
            v = voisins{i};
            taux = sum(NF(v, :, k), 1) / max(sum(MN(v, k)), eps);
            mauvais = find(taux > o.lambda, 1, 'last');
        else
            r = NF(i, :, k) * MV(i, k) / max(MN(i, k), eps) ./ max(NV(i, :, k), 1);
            mauvais = find(r > o.alpha, 1, 'last');
        end
        if isempty(mauvais), s = G(1);
        elseif mauvais == numel(G), s = Inf;       % rien de fiable : aucun événement gardé
        else, s = G(mauvais + 1);
        end
        if ~isempty(o.seuil_min), s = max(s, o.seuil_min); end
    end
end

function M = dilater(B, av, ap)
% M(i, t) vrai s'il existe s avec B(i, s) et s - av <= t <= s + ap
% (av images avant chaque zone, ap images après)
[n, T] = size(B);
c = [zeros(n, 1), cumsum(double(B), 2)];
a = max(1, (1:T) - ap); b = min(T, (1:T) + av);
M = (c(:, b + 1) - c(:, a)) > 0;
end

function [deb, fin, masse, pic] = evenements(x, support)
a = x > support;
a(2:end - 1) = a(2:end - 1) | (a(1:end - 2) & a(3:end));   % trous d'une image comblés
d = diff([false a false]); deb = find(d == 1); fin = find(d == -1) - 1;
masse = zeros(size(deb)); pic = zeros(size(deb));
for e = 1:numel(deb)
    seg = x(deb(e):fin(e)); masse(e) = sum(seg);
    [~, k] = max(seg); pic(e) = deb(e) + k - 1;
end
end
