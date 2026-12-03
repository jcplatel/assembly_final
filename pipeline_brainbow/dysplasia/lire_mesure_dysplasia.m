function [v, nom, unite] = lire_mesure_dysplasia(ds, mesure)
%LIRE_MESURE_DYSPLASIA  (3 déc. 2026) Valeurs par cellule d'une session.
%   'ev_min', 'pa_min', 'bruit' : resultats.mat (lancer_cascade_dysplasia) ;
%   autre mesure : <ds>\<mesure>.mat, variable v (p. ex. corr_dff,
%   corr_cascade de correlation_dysplasia). Valeurs non finies retirées.
%   Avec ds vide : renvoie seulement le nom et l'unité.
v = [];
if ~isempty(ds)
    switch mesure
        case {'ev_min', 'pa_min', 'bruit'}
            L = load(fullfile(ds, 'resultats.mat'), mesure); v = L.(mesure);
        otherwise
            L = load(fullfile(ds, [mesure '.mat']), 'v'); v = L.v;
    end
    v = double(v(:)); v = v(isfinite(v));
end
switch mesure
    case 'ev_min', nom = 'Activity frequency'; unite = 'events / min / cell';
    case 'pa_min', nom = 'Spike rate'; unite = 'spikes / min / cell';
    case 'bruit', nom = 'Noise'; unite = 'noise';
    case 'corr_dff', nom = 'Pairwise Pearson correlation (dF/F0)'; unite = 'median r per cell';
    case 'corr_cascade', nom = 'Pairwise Pearson correlation (CASCADE spikes, 0.5 s bins)'; unite = 'median r per cell';
    case 'sce_min', nom = 'SCE rate (FDR 0.2, no cell cap)'; unite = 'SCE / min (session)';
    case 'sce_taille', nom = 'SCE size'; unite = '% of cells recruited per SCE';
    case 'fen_taux', nom = 'Population rate in 10 s windows'; unite = 'events / min / cell per window';
    otherwise, nom = strrep(mesure, '_', ' '); unite = nom;
end
end
