function T = comparer_seuils_detection(sessions, versions)
%COMPARER_SEUILS_DETECTION  Nombre et taille des cellules selon la version
%   de suite2p (2 déc. 2026, demandé par l'utilisateur : masques suite2p tels
%   quels, détection plus sensible). LECTURE SEULE (stat, iscell de Fall.mat).
%   sessions : dossiers de session ; versions : sous-dossiers ('' = ancien
%   Fall.mat à la racine). Écrit reports\comparer_seuils_detection.csv.
if nargin < 2
    versions = {'', 'suite2p_20261126\plane0', 'suite2p_20261202_seuil05\plane0', 'suite2p_20261202_seuil03\plane0'};
end
um = 705 / 512;
T = table();
for i = 1:numel(sessions)
    for v = 1:numel(versions)
        f = fullfile(sessions{i}, versions{v}, 'Fall.mat');
        if ~isfile(f), continue, end
        X = load(f, 'stat', 'iscell');
        n = numel(X.stat); npx = zeros(n, 1); comp = zeros(n, 1);
        for k = 1:n
            if iscell(X.stat), s = X.stat{k}; else, s = X.stat(k); end
            npx(k) = numel(s.xpix);
            if isfield(s, 'compact'), comp(k) = s.compact; else, comp(k) = NaN; end
        end
        p = X.iscell(:, 2); c = X.iscell(:, 1) == 1;
        diam = @(m) 2 * sqrt(median(npx(m)) / pi) * um;
        nomv = versions{v}; if isempty(nomv), nomv = 'ancien Fall.mat'; end
        T = [T; table(string(sessions{i}), string(nomv), n, sum(c), sum(p >= 0.3), sum(p >= 0.1), ...
            round(diam(c), 1), round(diam(p >= 0.1 & ~c), 1), round(100 * mean(npx(c) > 2.5 * median(npx(c))), 1), ...
            'VariableNames', {'session', 'version', 'n_roi', 'iscell', 'p_ge_03', 'p_ge_01', ...
            'diam_iscell_um', 'diam_ajoutees_01_um', 'pct_gros'})]; %#ok<AGROW>
    end
end
writetable(T, 'D:\claude\brainbow project\reports\comparer_seuils_detection.csv');
disp(T(:, 2:end))
end
