function X = remplir_badframes(X, bad, methode, fs, graine)
%REMPLIR_BADFRAMES  Remplace les trames de bad (masque logique 1 x Nz) dans
%   chaque ligne de X (cellules x trames).
%   methode : 'lineaire'        rampe linéaire (comportement historique)
%             (les deux méthodes suivantes ancrent la rampe sur la médiane
%             de min(L/2, 2 s) trames propres de chaque côté, au moins 1)
%             'lineaire_bruit'  rampe + bruit blanc gaussien de sigma local
%                               (MAD des différences dans max(L, 10 s) de
%                               trames propres de chaque côté de la plage)
%             'lineaire_fourier' rampe + résidu des voisins à phases
%                               aléatoires (même spectre) ; pour comparaison
%                               seulement (crée des pics, voir ANALYSIS_LOG
%                               du 1 déc. 2026)
%   graine : tirage reproductible (le générateur global est restauré).
%   1 déc. 2026.
if nargin < 3 || isempty(methode), methode = 'lineaire'; end
if nargin < 5 || isempty(graine), graine = 1; end
bad = logical(bad(:)');
if ~any(bad), return, end
classe = class(X);
X = double(X);
Xn = X; Xn(:, bad) = NaN;
X = fillmissing(Xn, 'linear', 2, 'EndValues', 'nearest');
if strcmp(methode, 'lineaire'), X = cast(X, classe); return, end

etat = rng; rng(graine, 'twister');
Nz = numel(bad);
d = diff([0 bad 0]); debut = find(d == 1); fin = find(d == -1) - 1;
for k = 1:numel(debut)
    g = debut(k):fin(k); L = numel(g);
    % rampe ancrée sur la médiane de h trames propres de chaque côté :
    % h = L/2 borné à [1 trame, 2 s] (trou court : comme avant, une trame ;
    % trou long : une trame sur un transitoire ne décale plus toute la rampe)
    h = min(max(1, round(L / 2)), max(1, round(2 * fs)));
    ga = debut(k) - h:debut(k) - 1; ga = ga(ga >= 1);   ga = ga(~bad(ga));
    dr = fin(k) + 1:fin(k) + h;     dr = dr(dr <= Nz); dr = dr(~bad(dr));
    if ~isempty(ga), a = median(Xn(:, ga), 2); end
    if ~isempty(dr), b = median(Xn(:, dr), 2); end
    if isempty(ga) && isempty(dr), continue, end
    if isempty(ga), a = b; end
    if isempty(dr), b = a; end
    X(:, g) = a + (b - a) .* ((1:L) / (L + 1));
    M = max(L, round(10 * fs));
    v = [max(1, debut(k) - M):debut(k) - 1, fin(k) + 1:min(Nz, fin(k) + M)];
    v = v(~bad(v));
    if numel(v) < 10, continue, end
    switch methode
        case 'lineaire_bruit'
            sig = 1.4826 * mad(diff(Xn(:, v), 1, 2), 1, 2) / sqrt(2);
            X(:, g) = X(:, g) + sig .* randn(size(X, 1), L);
        case 'lineaire_fourier'
            for c = 1:size(X, 1)
                X(c, g) = X(c, g) + bruit_fourier(Xn(c, v), L, fs);
            end
        otherwise
            error('remplir_badframes : méthode inconnue %s', methode);
    end
end
rng(etat);
X = cast(X, classe);
end

function b = bruit_fourier(v, L, fs)
r = v - smoothdata(v, 'movmedian', round(3 * fs));
n = numel(r); R = fft(r - mean(r));
k = 2:floor((n - 1) / 2) + 1;
R(k) = R(k) .* exp(2i * pi * rand(1, numel(k)));
R(n - k + 2) = conj(R(k));
s = real(ifft(R));
while numel(s) < L, s = [s, s(randperm(numel(s)))]; end %#ok<AGROW>
b = s(1:L);
end
