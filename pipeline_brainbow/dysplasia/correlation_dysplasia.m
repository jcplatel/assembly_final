function R = correlation_dysplasia(sortie, pas_s)
%CORRELATION_DYSPLASIA  (3 déc. 2026, demandé par l'utilisateur)
%   Corrélations de Pearson entre toutes les paires de cellules iscell de
%   chaque session (comme compute_pairwise_corr du dépôt leo-FCD, corrcoef).
%     corr_dff     : sur dF/F0 (F0 v4 = baseline_repos_iteratif, tout = repos),
%                    à la fréquence native ;
%     corr_cascade : sur les PA discrets CASCADE (resultats.mat) sommés par
%                    fenêtres de pas_s secondes (0,5 s par défaut), cellules
%                    sans PA exclues (NaN).
%   Par cellule : médiane de ses r avec les autres cellules -> <session>\
%   corr_dff.mat et corr_cascade.mat (variable v, lue par
%   figure_age_cascade_dysplasia). Par session : médiane des r de toutes les
%   paires -> resume_correlation.csv. Une session déjà faite est sautée.
if nargin < 1 || isempty(sortie), sortie = 'E:\Data\project dysplasia\analysis\cascade'; end
if nargin < 2 || isempty(pas_s), pas_s = 0.5; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '0_controle_qualite', 'baseline'));
T = readtable(fullfile(sortie, 'resume_sessions.csv'), 'Delimiter', ';', 'TextType', 'string');
T.animal = string(T.animal);
n = height(T);
[T.r_dff, T.r_cascade, T.n_actives] = deal(nan(n, 1));
for s = 1:n
    ds = fullfile(sortie, sprintf('%s_%s_%s_%s_%s', T.groupe(s), T.lignee(s), T.animal(s), T.date(s), T.tseries(s)));
    f1 = fullfile(ds, 'corr_dff.mat'); f2 = fullfile(ds, 'corr_cascade.mat');
    try
        if ~isfile(f1) || ~isfile(f2)
            t = tic;
            L = load(fullfile(ds, 'resultats.mat'), 'roi', 'n_pa', 'info');
            fs = L.info.fs;
            % ---- dF/F0
            F = charger_F_iscell(L.info.fall);
            F = double(F(L.roi + 1, :)); nt = size(F, 2);
            F0 = baseline_repos_iteratif(F, true(1, nt), fs);
            [v, r_paires] = par_cellule(((F - F0) ./ F0)');
            save(f1, 'v', 'r_paires');
            % ---- CASCADE binné
            pas = max(1, round(pas_s * fs)); nb = floor(nt / pas);
            P = full(L.n_pa(:, 1:nb * pas));
            B = squeeze(sum(reshape(P', pas, nb, []), 1));      % fenêtres x cellules
            if isvector(B), B = B(:); end
            act = any(B > 0, 1);
            v = nan(size(B, 2), 1); r_paires = NaN;
            if sum(act) >= 2, [v(act), r_paires] = par_cellule(B(:, act)); end
            pas_fenetre_s = pas / fs; %#ok<NASGU>
            save(f2, 'v', 'r_paires', 'pas_fenetre_s');
            fprintf('%s : %d cellules, %.1f min\n', ds, numel(L.roi), toc(t) / 60);
        end
        A = load(f1, 'r_paires'); T.r_dff(s) = median(A.r_paires, 'omitnan');
        B = load(f2, 'r_paires', 'v'); T.r_cascade(s) = median(B.r_paires, 'omitnan'); T.n_actives(s) = sum(isfinite(B.v));
    catch e
        fprintf('%s : ERREUR %s\n', ds, e.message);
    end
end
R = T(:, {'groupe', 'lignee', 'animal', 'date', 'tseries', 'fs', 'n_iscell', 'n_actives', 'r_dff', 'r_cascade'});
writetable(R, fullfile(sortie, 'resume_correlation.csv'), 'Delimiter', ';');
fprintf('%d sessions dans %s\n', sum(isfinite(R.r_dff)), fullfile(sortie, 'resume_correlation.csv'));
end

function [v, r_paires] = par_cellule(X)
% X : temps x cellules. v = médiane par cellule des r avec les autres.
C = corrcoef(X);
r_paires = C(triu(true(size(C)), 1));
C(logical(eye(size(C)))) = NaN;
v = median(C, 2, 'omitnan');
end
