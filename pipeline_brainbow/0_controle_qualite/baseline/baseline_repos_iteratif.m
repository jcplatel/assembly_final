function [F0, sig, garde] = baseline_repos_iteratif(F, repos, fs, opts)
%BASELINE_REPOS_ITERATIF  Ligne de base F0 (cellules x images) estimée sur
%   les images de REPOS seulement, interpolée pendant la course.
%   Outil de diagnostic (diagnostic_baseline.m, figures_baseline_exemples.m),
%   pas utilisé par le pipeline.
%
%   repos : masque logique 1 x images (WinRest de preprocessing_7 : hors
%           course et hors bad frames élargies).
%   opts (facultatif) :
%     fenetre_s   largeur de la fenêtre glissante (défaut 60 s)
%     pas_s       pas entre ancrages (défaut 5 s)
%     marge_s     images de repos retirées de chaque côté d'une course ou
%                 d'une bad frame (défaut 2 s) : les creux d'artefact
%                 débordent un peu de la course
%     min_garde_s ancrage ignoré (puis interpolé) si moins de ce temps est
%                 gardé après retrait des pics et des creux (défaut 10 s)
%     lissage     nombre d'ancrages de la médiane glissante (défaut 5 = 25 s)
%     ouverture_s min puis max glissants des ancrages (défaut 120 s ; 0 =
%                 aucune) : retire les bosses plus courtes (queues de GCaMP)
%   Sorties : F0, sig (σ du bruit, unités de F, global par cellule),
%             garde (masque cellules x images des images de repos utilisées
%             au moins une fois comme ligne de base).
%
%   Méthode : σ global par cellule = 1,4826·MAD(différences image à image
%   au repos)/√2 (insensible aux bursts lents). Dans chaque fenêtre, départ
%   au percentile 10 puis m = médiane des images dans [m - 3σ, m + 3σ]
%   jusqu'à stabilité : les pics (au-dessus) et les creux d'artefact
%   (au-dessous, ex. 444119 220919 p0 cellules 18 et 321) sont exclus.
%
%   Historique (28-29 nov. 2026, remarques de l'utilisateur) :
%   v1 fenêtre 120 s, σ = MAD des valeurs : suivait les longs bursts.
%   v2 σ par différences, départ au percentile 10 : idem pour les cellules
%      qui déchargent sans arrêt 1-2 min.
%   v3 fenêtre 600 s, σ global : ne suit plus les bursts, mais trop lente
%      pour la plupart des cellules.
%   v4 (ici) fenêtre 60 s par défaut, creux exclus (< m - 3σ), marge de 2 s
%      autour des courses et bad frames, ancrages trop pauvres interpolés.
if nargin < 4, opts = struct(); end
fenetre_s = lire(opts, 'fenetre_s', 60);
pas_s = lire(opts, 'pas_s', 5);
marge_s = lire(opts, 'marge_s', 2);
min_garde_s = lire(opts, 'min_garde_s', 10);
lissage = lire(opts, 'lissage', 5);
ouverture_s = lire(opts, 'ouverture_s', 120);

[nc, nz] = size(F);
repos = logical(repos(:)');
if marge_s > 0
    m_img = round(marge_s * fs);
    repos = repos & ~logical(movmax(double(~repos), [m_img m_img]));
end
d = diff(F, 1, 2); d(:, ~(repos(1:end-1) & repos(2:end))) = NaN;
s_glob = 1.4826 * median(abs(d), 2, 'omitnan') / sqrt(2);

demi = floor(fs * fenetre_s / 2); pas = max(1, floor(fs * pas_s));
centres = unique([1:pas:nz, nz]);
A = nan(nc, numel(centres));
garde = false(nc, nz);
for k = 1:numel(centres)
    idx = max(1, centres(k) - demi):min(nz, centres(k) + demi);
    idx = idx(repos(idx));
    if numel(idx) < round(min_garde_s * fs), continue, end
    X = F(:, idx);
    m = prctile(X, 10, 2);
    for it = 1:30
        dedans = X >= m - 3 * s_glob & X <= m + 3 * s_glob;
        Xk = X; Xk(~dedans) = NaN;
        m2 = median(Xk, 2, 'omitnan');
        if all(abs(m2 - m) < 0.01 * s_glob | isnan(m2)), m = m2; break, end
        m = m2;
    end
    n_garde = sum(dedans, 2);
    m(n_garde < round(min_garde_s * fs)) = NaN;
    A(:, k) = m;
    garde(:, idx) = garde(:, idx) | (dedans & ~isnan(m));
end
A = fillmissing(A, 'linear', 2, 'EndValues', 'nearest');
% ouverture (min puis max glissants) des ancrages : enlève les bosses plus
% courtes que ouverture_s (queues lentes du GCaMP sous lesquelles
% l'itération s'accroche), garde les tendances plus lentes (cf. maximin)
if ouverture_s > 0
    ko = max(1, round(ouverture_s / pas_s)) + 1;
    A = movmax(movmin(A, ko, 2), ko, 2);
end
if lissage > 1, A = movmedian(A, lissage, 2, 'omitnan'); end
ok = ~all(isnan(A), 1);
F0 = nan(nc, nz);
if sum(ok) >= 2
    % points de requête en colonne : sortie nz x nc même pour une seule cellule
    F0 = interp1(centres(ok)', A(:, ok)', (1:nz)', 'linear', 'extrap')';
    av = 1:nz < centres(find(ok, 1)); ap = 1:nz > centres(find(ok, 1, 'last'));
    F0(:, av) = repmat(A(:, find(ok, 1)), 1, sum(av));
    F0(:, ap) = repmat(A(:, find(ok, 1, 'last')), 1, sum(ap));
elseif sum(ok) == 1
    F0 = repmat(A(:, ok), 1, nz);
end
sig = repmat(s_glob, 1, nz);
end

function v = lire(opts, champ, defaut)
if isfield(opts, champ) && ~isempty(opts.(champ)), v = opts.(champ); else, v = defaut; end
end
