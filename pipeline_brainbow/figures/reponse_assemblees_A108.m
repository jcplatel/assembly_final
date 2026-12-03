function T = reponse_assemblees_A108()
%REPONSE_ASSEMBLEES_A108  Intensité de la réponse moyenne de chaque
%   assemblée d'A108 à ses SCE (28 nov. 2026, demandé par l'utilisateur).
%   Par SCE : moyenne du DFF0 des membres (retirées exclues), ligne de base
%   -2 à -0,5 s retirée ; puis moyenne des SCE. pic = max de 0 à +0,5 s ;
%   fenetre = moyenne de +0,05 à +0,35 s. Jointure avec le biais clonal.
racine = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
B = readtable(fullfile(racine, 'analyses', 'consensus_K8-14', 'agregation', 'champ_globale', ...
    'resultats_biais_clonal.csv'), 'TextType', 'char');
dd = dir(fullfile(racine, '*_sans_indice')); lignes = {};
for k = 1:numel(dd)
    d = fullfile(racine, dd(k).name);
    if ~isfile(fullfile(d, 'pretraitement.mat')) || ~isfile(fullfile(d, 'choix_K.mat')), continue, end
    pre = load(fullfile(d, 'pretraitement.mat'), 'DFF0', 'TRace', 'sampling_rate', 'diagnostic');
    c = load(fullfile(d, 'choix_K.mat'), 'best_K');
    if c.best_K == 0, fa = fullfile(d, 'consensus', 'assemblees.mat'); else, fa = fullfile(d, sprintf('k%d', c.best_K), 'assemblees.mat'); end
    if ~isfile(fa), continue, end
    A = load(fa, 'assemblyortho', 'PCl_final');
    ret = [];
    for ch = {'doublons', 'tailles_roi'}
        if isfield(pre.diagnostic, ch{1}) && isfield(pre.diagnostic.(ch{1}), 'retirees'), ret = [ret; pre.diagnostic.(ch{1}).retirees(:)]; end %#ok<AGROW>
    end
    [N, T0] = size(pre.DFF0); fs = pre.sampling_rate;
    lags = -round(3 * fs):round(3 * fs); t = lags / fs;
    base = t >= -2 & t <= -0.5; fen = t >= 0.05 & t <= 0.35; pk = t >= 0 & t <= 0.5;
    for a = 1:numel(A.assemblyortho)
        m = setdiff(double(A.assemblyortho{a}(:)), ret);
        sce = find(A.PCl_final(a, :) > 0);
        M = nan(numel(lags), numel(sce));
        for s = 1:numel(sce)
            idx = pre.TRace(sce(s)) + lags; ok = idx >= 1 & idx <= T0;
            M(ok, s) = mean(double(pre.DFF0(m, idx(ok))), 1)';
        end
        M = M - mean(M(base, :), 1, 'omitnan'); mc = mean(M, 2, 'omitnan');
        ps = max(M(pk, :), [], 1);   % pic de chaque SCE
        lignes(end + 1, :) = {dd(k).name, a, numel(m), numel(sce), max(mc(pk)), mean(mc(fen)), ...
            median(ps, 'omitnan'), std(ps, 'omitnan') / sqrt(numel(sce))}; %#ok<AGROW>
    end
end
T = cell2table(lignes, 'VariableNames', {'session_u', 'assemblee', 'n_membres', 'n_SCE', 'pic_moyen', ...
    'fenetre_moyenne', 'pic_median_par_SCE', 'sem_pic'});
B = B(:, intersect({'session_u', 'assemblee', 'testable', 'p_minp', 'q', 'categorie'}, B.Properties.VariableNames, 'stable'));
T = outerjoin(T, B, 'Keys', {'session_u', 'assemblee'}, 'MergeKeys', true, 'Type', 'left');
dos = 'E:\Data\Aurelie\analysis\Final\figure\psth_assemblees_A108';
writetable(T, fullfile(dos, 'reponse_par_assemblee.csv'));
writetable(T, 'D:\claude\brainbow project\reports\reponse_par_assemblee_A108.csv');
ok = T.testable == 1; bi = ok & T.p_minp < 0.05; te = ok & T.p_minp >= 0.05;
fprintf('%d assemblées (%d sessions) ; testables %d (biaisées %d)\n', height(T), numel(unique(T.session_u)), sum(ok), sum(bi));
fprintf('pic moyen, médiane [IQR] : toutes %.3f [%.3f-%.3f] ; biaisées %.3f [%.3f-%.3f] ; testables non biaisées %.3f [%.3f-%.3f]\n', ...
    q3(T.pic_moyen), q3(T.pic_moyen(bi)), q3(T.pic_moyen(te)));
if sum(bi) > 1 && sum(te) > 1, fprintf('Wilcoxon biaisées vs non biaisées : p = %.3g\n', ranksum(T.pic_moyen(bi), T.pic_moyen(te))); end
[r, p] = corr(T.pic_moyen(ok), T.n_membres(ok), 'type', 'Spearman', 'rows', 'complete');
fprintf('Spearman pic vs n membres (testables) : %.2f (p %.2g)\n', r, p);
[r, p] = corr(T.pic_moyen(ok), T.n_SCE(ok), 'type', 'Spearman', 'rows', 'complete');
fprintf('Spearman pic vs n SCE (testables) : %.2f (p %.2g)\n', r, p);
end
function v = q3(x), x = x(~isnan(x)); v = [median(x), prctile(x, 25), prctile(x, 75)]; end
