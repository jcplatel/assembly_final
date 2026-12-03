function T = test_leo_comparer_variantes(dossier)
%TEST_LEO_COMPARER_VARIANTES  (1er déc. 2026, demandé par l'utilisateur)
%   Données de Léo (328 iscell), sans rééchantillonnage. Compare :
%     F0 : 'p10' (pipeline, percentile 10 sur 120 s) ou 'v4'
%          (baseline_repos_iteratif, 60 s, toutes les images = repos)
%     modèle : GC8m 7,5 Hz 100 ms ou 200 ms
%     détection : findpeaks (par F0), CASCADE brut, CASCADE calibré
%     (cascade_discrets_calibres, taux 0,05 faux/min).
%   Faux = même détection sur la trace inversée (2·médiane − dF/F0), hors
%   masque (-0,5 à +3 s autour des vrais événements forts de la variante,
%   masse >= 2), remis à l'échelle. Calibré : faux mesurés en validation
%   croisée (moitié test).
%   Sorties : comparaison_cascade_findpeaks\variantes\variantes.csv / .png
if nargin < 1 || isempty(dossier), dossier = 'D:\leo\08-04-2026'; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '1_fonctionnel'), fullfile(ici, '..', '0_controle_qualite', 'baseline'));
base = fullfile(dossier, 'comparaison_cascade_findpeaks');
sortie = fullfile(base, 'variantes'); if ~isfolder(sortie), mkdir(sortie); end
S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1);
F = double(S.F(garde, :));
[N, T] = size(F); mins = T / fs / 60;
D.p10 = baseline_calculation_glissante2(F, [], fs);
F0v4 = baseline_repos_iteratif(F, true(1, T), fs);
D.v4 = (F - F0v4) ./ F0v4;
modeles = {'GC8m_EXC_7.5Hz_smoothing100ms_high_noise', '100 ms'; 'GC8m_EXC_7.5Hz_smoothing200ms_high_noise', '200 ms'};
lignes = {};
for f0 = {'p10', 'v4'}
    X = D.(f0{1});
    bruit = 100 * median(abs(diff(X, 1, 2)), 2) / sqrt(fs);
    % findpeaks : vraie trace et trace inversée, même seuil
    [pics, ~, th] = transient_detection_shot_theta2(sgolayfilt(X', 3, 7)', 2, 3.09, 1:T, X);
    Ti = sgolayfilt((2 * median(X, 2) - X)', 3, 7)';
    pics_inv = zeros(N, T);
    for i = 1:N
        if ~(th(i) > 0), continue; end
        [~, l] = findpeaks(Ti(i, :), 'MinPeakProminence', th(i), 'MinPeakDistance', 2);
        pics_inv(i, l) = 1;
    end
    for m = 1:2
        if strcmp(f0{1}, 'p10') && m == 1
            d = fullfile(base, 'controle_inverse', [modeles{m, 1} '_sans_reech']);   % déjà calculé
        else
            d = fullfile(sortie, sprintf('%s_%s', f0{1}, strrep(modeles{m, 2}, ' ', '')));
        end
        t = tic;
        [cal, info] = cascade_discrets_calibres(X, fs, struct('modele', modeles{m, 1}, 'hz', [], 'dossier', d, 'mode', 'taux', 'lambda', 0.05));
        fprintf('%s %s : %.1f min\n', f0{1}, modeles{m, 2}, toc(t) / 60);
        brut = double(getfield(load(fullfile(d, 'reel', ['cascade_discrets_' modeles{m, 1} '.mat']), 'n_pa'), 'n_pa')); %#ok<GFLD>
        brut_inv = double(getfield(load(fullfile(d, 'inverse', ['cascade_discrets_' modeles{m, 1} '.mat']), 'n_pa'), 'n_pa')); %#ok<GFLD>
        sp = double(getfield(load(fullfile(d, 'reel', ['cascade_' modeles{m, 1} '.mat']), 'spike_prob'), 'spike_prob')); %#ok<GFLD>
        sp(isnan(sp)) = 0;
        msq = masque_forts(sp, fs);
        ech = T ./ max(1, sum(~msq, 2));
        variantes = {'findpeaks', pics, ech .* sum(pics_inv .* ~msq, 2); ...
                     'CASCADE brut', brut, ech .* n_ev(brut_inv, msq); ...
                     'CASCADE calibré', cal, []};
        for v = 1:3
            if m == 2 && v == 1, continue; end      % findpeaks ne dépend pas du modèle
            if v == 1, ev = sum(pics, 2); else, ev = n_ev(variantes{v, 2}); end
            if v == 3
                pct = 100 * mean(info.vc_faux_sur_vrais); fmin = mean(info.vc_faux_par_min);
            else
                pct = 100 * sum(variantes{v, 3}) / sum(ev); fmin = median(variantes{v, 3}) / mins;
            end
            [vus, avec] = concordance(pics, variantes{v, 2});
            if v == 1, nm_m = '-'; else, nm_m = modeles{m, 2}; end
            for b = 1:4
                bornes = [0 5 6 Inf];
                if b == 4, sel = true(N, 1); nb = 'toutes'; else
                    sel = bruit >= bornes(b) & bruit < bornes(b + 1); nb = sprintf('%g-%g', bornes(b), bornes(b + 1)); end
                if v == 3
                    pct_b = pct;   % validation croisée : global seulement
                else
                    pct_b = 100 * sum(variantes{v, 3}(sel)) / max(1, sum(ev(sel)));
                end
                lignes(end + 1, :) = {f0{1}, nm_m, variantes{v, 1}, nb, sum(sel), median(ev(sel)) / mins, ...
                    pct_b, fmin, median(sum(variantes{v, 2}(sel, :), 2)) / mins, median(bruit(sel)), ...
                    100 * median(vus(sel), 'omitnan'), 100 * median(avec(sel), 'omitnan')}; %#ok<AGROW>
            end
        end
    end
end
T = cell2table(lignes, 'VariableNames', {'F0', 'modele', 'detection', 'bruit', 'n', 'ev_min', 'pct_faux', ...
    'faux_min', 'PA_min', 'bruit_median', 'pct_pics_vus', 'pct_ev_avec_pic'});
writetable(T, fullfile(sortie, 'variantes.csv'));
disp(T(strcmp(T.bruit, 'toutes'), {'F0', 'modele', 'detection', 'ev_min', 'pct_faux', 'faux_min', 'PA_min', 'bruit_median', 'pct_ev_avec_pic'}));
end

function msq = masque_forts(sp, fs)
[N, T] = size(sp); msq = false(N, T);
for i = 1:N
    a = sp(i, :) > 0.04; a(2:end - 1) = a(2:end - 1) | (a(1:end - 2) & a(3:end));
    d = diff([false a false]); deb = find(d == 1); fin = find(d == -1) - 1;
    for e = 1:numel(deb)
        if sum(sp(i, deb(e):fin(e))) >= 2
            msq(i, max(1, deb(e) - round(0.5 * fs)):min(T, fin(e) + round(3 * fs))) = true;
        end
    end
end
end

function n = n_ev(X, msq)
a = X > 0;
debut = diff([false(size(a, 1), 1), a], 1, 2) == 1;
if nargin > 1, debut = debut & ~msq; end
n = sum(debut, 2);
end

function [vus, avec] = concordance(pics, X)
N = size(X, 1); vus = nan(N, 1); avec = nan(N, 1);
for i = 1:N
    lp = find(pics(i, :)); a = X(i, :) > 0;
    d = diff([false a false]); deb = find(d == 1); fin = find(d == -1) - 1;
    if ~isempty(lp), prox = movmax(double(a), [2 2]) > 0; vus(i) = mean(prox(lp)); end
    if ~isempty(deb)
        pp = movmax(double(pics(i, :)), [2 2]) > 0;
        avec(i) = mean(arrayfun(@(e) any(pp(deb(e):fin(e))), 1:numel(deb)));
    end
end
end
