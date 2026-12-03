function lancer_cascade_v2_dysplasia(variantes, base)
%LANCER_CASCADE_V2_DYSPLASIA  (3 déc. 2026, demandé par l'utilisateur) « V2 »
%   Même entrée que lancer_cascade_dysplasia (F0 v4, iscell, modèle GC8 le
%   plus proche de fs, sans rééchantillonnage), mais PA discrets CASCADE
%   filtrés par cascade_discrets_calibres :
%     'calibre'   : mode 'taux', lambda 0,05 faux/min (réglage des tests Léo) ;
%     'm07_p025'  : mode 'fixe', masse >= 0,7 et pic >= 0,25 (réglage choisi
%                   à l'œil le 1er déc., A108 v4 calibré) ;
%     'm07_p03'   : mode 'fixe', masse >= 0,7 et pic >= 0,3.
%   Sorties : <base>\cascade_v2_<variante>\<session>\resultats.mat (mêmes
%   champs que la V1 + cal = info de calibrage) et resume_sessions.csv, donc
%   synthese_cascade_dysplasia, figure_age_cascade_dysplasia et
%   correlation_dysplasia marchent avec sortie = ce dossier.
%   Caches CASCADE (vraie trace et trace inversée) partagés :
%   <base>\cascade_v2_cache\<session>\{reel,inverse} ; le spike_prob de la
%   vraie trace est repris de la V1 (<base>\cascade\<session>\cache).
if nargin < 1 || isempty(variantes), variantes = {'calibre', 'm07_p025', 'm07_p03'}; end
if nargin < 2 || isempty(base), base = 'E:\Data\project dysplasia\analysis'; end
ici = fileparts(mfilename('fullpath'));
addpath(fullfile(ici, '..', '1_fonctionnel'), fullfile(ici, '..', '0_controle_qualite', 'baseline'));
reglages = struct('calibre', struct('mode', 'taux', 'lambda', 0.05), ...
    'm07_p025', struct('mode', 'fixe', 'masse_min', 0.7, 'pic_min', 0.25), ...
    'm07_p03', struct('mode', 'fixe', 'masse_min', 0.7, 'pic_min', 0.3));
v1 = fullfile(base, 'cascade');
T = readtable(fullfile(v1, 'resume_sessions.csv'), 'Delimiter', ';', 'TextType', 'string');
T.animal = string(T.animal);
lignes = repmat({{}}, 1, numel(variantes));
for s = 1:height(T)
    id = sprintf('%s_%s_%s_%s_%s', T.groupe(s), T.lignee(s), T.animal(s), T.date(s), T.tseries(s));
    try
        L = load(fullfile(v1, id, 'resultats.mat'), 'roi', 'info');
        info = L.info; fs = info.fs; modele = info.modele; roi = L.roi;
        dc = fullfile(base, 'cascade_v2_cache', id); dr = fullfile(dc, 'reel');
        if ~isfolder(dr), mkdir(dr); end
        for f = ["cascade_", "cascade_discrets_"]
            src = fullfile(v1, id, 'cache', f + modele + ".mat"); dst = fullfile(dr, f + modele + ".mat");
            if isfile(src) && ~isfile(dst), copyfile(src, dst); end
        end
        D = [];
        for k = 1:numel(variantes)
            ds = fullfile(base, ['cascade_v2_' variantes{k}], id); fr = fullfile(ds, 'resultats.mat');
            if ~isfile(fr)
                t = tic;
                if isempty(D)
                    F = charger_F_iscell(info.fall); F = double(F(roi + 1, :)); nt = size(F, 2);
                    F0 = baseline_repos_iteratif(F, true(1, nt), fs); D = (F - F0) ./ F0;
                end
                o = reglages.(variantes{k}); o.modele = modele; o.hz = []; o.dossier = dc; o.processus = 24;
                [n_pa, cal] = cascade_discrets_calibres(D, fs, o);
                nt = size(D, 2); mins = nt / fs / 60;
                bruit = 100 * median(abs(diff(D, 1, 2)), 2, 'omitnan') / sqrt(fs);
                a = n_pa > 0;
                ev_min = sum(diff([false(size(a, 1), 1), a], 1, 2) == 1, 2) / mins;
                pa_min = sum(n_pa, 2) / mins;
                n_pa = sparse(n_pa);
                info.variante = variantes{k}; info.reglage = reglages.(variantes{k}); info.date_calcul = char(datetime('now'));
                if ~isfolder(ds), mkdir(ds); end
                save(fr, 'roi', 'bruit', 'ev_min', 'pa_min', 'n_pa', 'info', 'cal', '-v7.3');
                writetable(table(roi, bruit, ev_min, pa_min), fullfile(ds, 'cellules.csv'));
                fprintf('%s %s : %.1f min\n', variantes{k}, id, toc(t) / 60);
            end
            R = load(fr, 'bruit', 'ev_min', 'pa_min', 'cal');
            lignes{k}(end + 1, :) = {T.groupe(s), T.lignee(s), T.animal(s), T.date(s), T.tseries(s), fs, modele, ...
                T.n_images(s), numel(R.ev_min), median(R.bruit), median(R.ev_min), median(R.pa_min), ...
                mean(R.ev_min == 0) * 100, median(R.cal.vc_faux_par_min, 'omitnan')};
        end
    catch e
        fprintf('%s : ERREUR %s\n', id, e.message);
    end
end
for k = 1:numel(variantes)
    R = cell2table(lignes{k}, 'VariableNames', {'groupe', 'lignee', 'animal', 'date', 'tseries', 'fs', 'modele', ...
        'n_images', 'n_iscell', 'bruit_median', 'ev_min_median', 'PA_min_median', 'pct_sans_PA', 'faux_min_vc_median'});
    writetable(R, fullfile(base, ['cascade_v2_' variantes{k}], 'resume_sessions.csv'), 'Delimiter', ';');
    fprintf('%s : %d sessions\n', variantes{k}, height(R));
end
end
