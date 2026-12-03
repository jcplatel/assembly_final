%% TEST_CASCADE_BRUIT_BLANC_LEO (1er déc. 2026, demandé par l'utilisateur)
%  Pourquoi CASCADE met-il des PA dans des cellules silencieuses de Léo ?
%  On compare, pour les 328 iscell (dF/F0 du pipeline, rééchantillonné à
%  7,5 Hz comme d'habitude), GC8m 7,5 Hz 100 ms :
%    reel     : la vraie trace
%    melange  : mêmes valeurs, ordre des images tiré au hasard (bruit blanc,
%               même distribution, plus aucune structure temporelle)
%    gauss    : bruit blanc gaussien de même écart-type robuste (1,4826 MAD)
%  et la part de bruit lent : rapport entre l'écart-type total (MAD) et
%  celui attendu d'un bruit blanc d'après les différences (MAD(diff)/sqrt 2).
%  Si melange/gauss donnent peu de PA, ce sont les fluctuations lentes (non
%  blanches) qui créent les PA ; sinon c'est le comportement du modèle.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '1_fonctionnel'));
dossier = 'D:\leo\08-04-2026';
d = fullfile(dossier, 'comparaison_cascade_findpeaks', 'test_bruit_blanc');
if ~isfolder(d), mkdir(d); end
modele = 'GC8m_EXC_7.5Hz_smoothing100ms_high_noise';
S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1);
DFF0 = baseline_calculation_glissante2(double(S.F(garde, :)), [], fs);
[N, T] = size(DFF0);
t0 = (0:T - 1) / fs; t_r = 0:1 / 7.5:t0(end);
X = interp1(t0, DFF0', t_r, 'linear')';          % comme le pipeline (7,5 Hz)
rng(1);
Xm = X; for i = 1:N, Xm(i, :) = X(i, randperm(size(X, 2))); end
sd = 1.4826 * mad(X, 1, 2);
Xg = median(X, 2) + sd .* randn(size(X));
% bruit lent : écart-type total / écart-type d'un bruit blanc tiré des différences
sd_diff = 1.4826 * mad(diff(X, 1, 2), 1, 2) / sqrt(2);
rapport_lent = sd ./ sd_diff;
duree_min = size(X, 2) / 7.5 / 60;
o = struct('cascade_modele', modele, 'cascade_graine', 1, 'cascade_processus', 24);
noms = {'reel', 'melange', 'gauss'}; traces = {X, Xm, Xg};
R = table(garde - 1, rapport_lent, 'VariableNames', {'roi_suite2p', 'rapport_bruit_lent'});
for v = 1:3
    dv = fullfile(d, noms{v}); if ~isfolder(dv), mkdir(dv); end
    % traces déjà à 7,5 Hz : pas de rééchantillonnage ici
    transient_detection_cascade_discrets(traces{v}, 1:size(X, 2), [dv filesep], 7.5, o);
    C = load(fullfile(dv, ['cascade_discrets_' modele '.mat']), 'n_pa');
    n = double(C.n_pa);
    R.(['bruit_' noms{v}]) = 100 * median(abs(diff(traces{v}, 1, 2)), 2) / sqrt(7.5);
    R.(['PA_min_' noms{v}]) = sum(n, 2) / duree_min;
    R.(['images_PA_min_' noms{v}]) = sum(n > 0, 2) / duree_min;
end
writetable(R, fullfile(d, 'resultats.csv'));
fprintf('rapport bruit lent : med %.2f [p10 %.2f p90 %.2f] (1 = bruit blanc)\n', median(rapport_lent), prctile(rapport_lent, [10 90]));
for v = 1:3
    fprintf('%-8s | bruit med %.2f | PA/min med %.1f [p10 %.1f p90 %.1f]\n', noms{v}, median(R.(['bruit_' noms{v}])), ...
        median(R.(['PA_min_' noms{v}])), prctile(R.(['PA_min_' noms{v}]), [10 90]));
end
i = find(R.roi_suite2p == 449);
fprintf('ROI 449 : rapport lent %.2f | PA/min reel %.1f, melange %.1f, gauss %.1f\n', R.rapport_bruit_lent(i), R.PA_min_reel(i), R.PA_min_melange(i), R.PA_min_gauss(i));
