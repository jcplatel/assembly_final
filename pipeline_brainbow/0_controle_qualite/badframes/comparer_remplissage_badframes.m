function R = comparer_remplissage_badframes(fichiers, durees_s, n_cell, graine)
%COMPARER_REMPLISSAGE_BADFRAMES  Trous artificiels dans des traces propres,
%   remplis par plusieurs méthodes, comparés à la vraie trace.
%   Méthodes :
%     lin        interpolation linéaire (actuelle)
%     lin_blanc  linéaire + bruit blanc gaussien (sigma local robuste)
%     lin_fourier linéaire + bruit coloré : résidu des trames voisines,
%                phases aléatoires (même spectre de puissance)
%     ar         fillgaps (prédiction AR avant/arrière), si disponible
%   Métriques par (méthode, durée) :
%     ratio_bruit  sigma(diff) dans le trou / sigma(diff) autour (cible 1)
%     ratio_lent   écart-type du résidu lent (lissé 1 s) dans le trou / autour
%     rmse_sig     RMSE / sigma local contre la vraie trace
%     pics_exces   pics détectés dans le trou rempli moins pics dans la vraie
%                  trace (par trou ; SG 3/7, proéminence >= 3,09 sigma)
%   1 déc. 2026.
if nargin < 2 || isempty(durees_s), durees_s = [0.3 1 3 10 60]; end
if nargin < 3 || isempty(n_cell), n_cell = 40; end
if nargin < 4, graine = 1; end
rng(graine);
a_ar = exist('fillgaps', 'file') == 2;
meth = {'lin', 'lin_blanc', 'lin_fourier'};
if a_ar, meth{end+1} = 'ar'; end
nm = numel(meth); nd = numel(durees_s);
acc = cell(nm, nd);   % lignes [ratio_bruit ratio_lent rmse pics]

for f = 1:numel(fichiers)
    S = load(fichiers{f}, 'DFF0', 'bad_frames', 'sampling_rate');
    X = double(S.DFF0); fs = S.sampling_rate; Nz = size(X, 2);   % dF/F0 non lissé (Tr1b sauvegardé = lissé SG)
    bad = false(1, Nz); bad(logical(S.bad_frames(:)')) = true;
    bad = logical(movmax(double(bad), [round(fs) round(fs)]));
    cells = randperm(size(X, 1), min(n_cell, size(X, 1)));
    for d = 1:nd
        L = max(2, round(durees_s(d) * fs));
        M = max(L, round(10 * fs));          % voisinage de référence
        for c = cells
            x = X(c, :);
            % début du trou : voisinage +/- M sans vraie bad frame
            for essai = 1:50
                t0 = randi([M + 1, Nz - L - M]);
                zone = t0 - M : t0 + L - 1 + M;
                if ~any(bad(zone)), break, end
            end
            if any(bad(zone)), continue, end
            g = t0 : t0 + L - 1;
            voisins = [t0 - M : t0 - 1, t0 + L : t0 + L - 1 + M];
            sig = sigma_rob(x(voisins));
            xr = x; xr(g) = NaN;
            lin = fillmissing(xr, 'linear', 'EndValues', 'nearest');
            for m = 1:nm
                switch meth{m}
                    case 'lin',        y = lin;
                    case 'lin_blanc',  y = lin; y(g) = y(g) + sig * randn(1, L);
                    case 'lin_fourier', y = lin; y(g) = y(g) + bruit_fourier(x, t0, L, M, fs);
                    case 'ar'
                        seg = xr(zone);
                        y = lin; y(zone) = fillgaps(seg, M, 20);
                end
                acc{m, d}(end+1, :) = metriques(y, x, g, voisins, sig, fs); %#ok<AGROW>
            end
        end
    end
end

ligne = 0; R = table();
for m = 1:nm
    for d = 1:nd
        v = acc{m, d}; ligne = ligne + 1;
        R(ligne, :) = {meth(m), durees_s(d), size(v, 1), median(v(:, 1)), median(v(:, 2)), ...
            median(v(:, 3)), mean(v(:, 4))};
    end
end
R.Properties.VariableNames = {'methode', 'duree_s', 'n_trous', 'ratio_bruit', 'ratio_lent', ...
    'rmse_sig', 'pics_exces'};
end

function s = sigma_rob(v)
s = 1.4826 * mad(diff(v), 1) / sqrt(2);
end

function b = bruit_fourier(x, t0, L, M, fs)
% résidu (trace - tendance lissée 3 s) des voisins, phases aléatoires
v = [x(t0 - M : t0 - 1), x(t0 + L : t0 + L - 1 + M)];
r = v - smoothdata(v, 'movmedian', round(3 * fs));
n = numel(r);
R = fft(r - mean(r));
ph = exp(2i * pi * rand(1, floor((n - 1) / 2)));
k = 2 : floor((n - 1) / 2) + 1;
R(k) = R(k) .* ph;
R(n - k + 2) = conj(R(k));
s = real(ifft(R));
while numel(s) < L, s = [s, s(randperm(numel(s)))]; end %#ok<AGROW>
b = s(1:L);
end

function out = metriques(y, x, g, voisins, sig, fs)
w = round(fs);
rb = sigma_rob(y(g)) / sig;
lent = @(v) std(smoothdata(v, 'movmean', w) - smoothdata(v, 'movmedian', round(10 * fs)));
rl = lent(y(g)) / max(lent(x(voisins)), eps);
rm = sqrt(mean((y(g) - x(g)).^2)) / sig;
pics = @(v) numel(findpeaks(sgolayfilt(v, 3, 7), 'MinPeakProminence', 3.09 * sig));
if numel(g) >= 7
    pe = pics(y(g)) - pics(x(g));
else
    pe = 0;
end
out = [rb rl rm pe];
end
