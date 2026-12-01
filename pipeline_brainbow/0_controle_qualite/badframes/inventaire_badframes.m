function T = inventaire_badframes(racine)
%INVENTAIRE_BADFRAMES  Longueur des plages de bad frames (A108).
%   Lit bad_frames et sampling_rate dans chaque pretraitement.mat de racine
%   (hors animaux hétérozygotes 444112, 444118). Renvoie une ligne par
%   session : nb de plages, % de trames, longueur médiane / max (trames, s).
%   1 déc. 2026.
if nargin < 1
    racine = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
end
f = dir(fullfile(racine, '*', 'pretraitement.mat'));
f = f(~contains({f.folder}, {'444112', '444118'}));
n = numel(f);
[nom, nplages, pct, lmed, lmax, smax, fs] = deal(cell(n,1), zeros(n,1), zeros(n,1), ...
    zeros(n,1), zeros(n,1), zeros(n,1), zeros(n,1));
toutes = [];
for i = 1:n
    [~, nom{i}] = fileparts(f(i).folder);
    S = load(fullfile(f(i).folder, f(i).name), 'bad_frames', 'sampling_rate');
    b = logical(S.bad_frames(:)');
    fs(i) = S.sampling_rate;
    L = longueurs_plages(b);
    toutes = [toutes, L / fs(i)]; %#ok<AGROW>
    nplages(i) = numel(L); pct(i) = 100 * mean(b);
    if isempty(L), L = 0; end
    lmed(i) = median(L); lmax(i) = max(L); smax(i) = max(L) / fs(i);
end
T = table(nom, fs, nplages, pct, lmed, lmax, smax, ...
    'VariableNames', {'session', 'fs', 'n_plages', 'pct_trames', 'L_med', 'L_max', 'L_max_s'});
fprintf('%d sessions, %d plages\n', n, numel(toutes));
fprintf('durée des plages (s) : p50 %.2f  p90 %.2f  p99 %.2f  max %.1f\n', ...
    prctile(toutes, [50 90 99]), max(toutes));
end

function L = longueurs_plages(b)
d = diff([0 b 0]);
L = find(d == -1) - find(d == 1);
end
