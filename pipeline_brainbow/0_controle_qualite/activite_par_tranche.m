function T = activite_par_tranche(noms, dossier_sortie, tranche_min)
%ACTIVITE_PAR_TRANCHE  Activité au repos par tranche de temps (QC, 26 nov. 2026).
%   noms : noms de sessions (colonne nom de qualite_sessions.xlsx)
%   Même chaîne que cq_session (Tr, DFF0 glissant, Tr1b, repos, détection des
%   transients theta2). Par tranche de tranche_min minutes (5 par défaut) :
%     repos_min        minutes de repos dans la tranche
%     trans_cell_min   transients / cellule / min de repos
%     grands_cell_min  transients > 6 x bruit / cellule / min de repos
%     pct_actives      % de cellules avec au moins un grand transient
%     amp_med          amplitude médiane des transients (en unités de bruit)
%   Écrit activite_par_tranche.csv et activite_par_tranche.png. LECTURE SEULE.
if nargin < 3, tranche_min = 5; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici)));
addpath(fullfile(fileparts(fileparts(ici)), 'color_maxwellV2'));
o = cq_options();
if ~isfolder(dossier_sortie), mkdir(dossier_sortie); end
q = detectImportOptions(o.fichier_sessions);
q = setvartype(q, {'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', 'dossier_suite2p', ...
    'fichier_colorcell'}, 'char');
S = readtable(o.fichier_sessions, q);
S.nom = strcat(S.id_animal, '_', S.id_session, '_', S.id_champ, '_', S.id_condition);
T = table();
for k = 1:numel(noms)
    l = find(strcmp(S.nom, noms{k}), 1);
    s = S(l, :);
    d = s.dossier_suite2p{1}; if ~any(d(end) == '\/'), d = [d filesep]; end
    X = load(s.fichier_data{1}, 'data_recording'); rec = X.data_recording; clear X
    F = single(rec.F); sr = double(rec.sampling_rate); [NCell, Nz] = size(F);
    v = double(rec.speed(:)'); if numel(v) >= Nz, v = v(1:Nz); else, v(end+1:Nz) = NaN; end
    vs = smoothdata(v, 'gaussian', 50);
    [Tr, bad] = motion_correction_substraction2(F, d, v, false);
    if numel(bad) ~= Nz, bad = false(1, Nz); end
    bad = logical(bad(:)');
    if isfile([d 'images_rejetees_manuelles.mat'])
        M = load([d 'images_rejetees_manuelles.mat'], 'intervalles_s'); t = (0:Nz-1) / sr;
        for j = 1:size(M.intervalles_s, 1)
            bad = bad | (t >= M.intervalles_s(j, 1) & t <= M.intervalles_s(j, 2));
        end
    end
    DFF0 = baseline_calculation_glissante2(double(Tr), bad, sr);
    Tr1b = sgolayfilt(DFF0', 3, o.pre.SG_window)';
    demi = (o.pre.SG_window - 1) / 2;
    bad_e = logical(movmax(double(bad), [demi demi]));
    actif = logical(movmax(double(vs > 1), [3 3]));
    rep = bwareaopen(~actif & vs > -0.1 & ~bad_e, floor(sr * 3));
    WinRest = find(rep);
    [~, Act, th, Prom] = transient_detection_shot_theta2(Tr1b, o.pre.MinPeakDistance, ...
        o.pre.threshold_peak, WinRest, DFF0, false);
    bruit = th(:) / o.pre.threshold_peak;
    L = round(tranche_min * 60 * sr); nb = floor(Nz / L);
    for b = 1:nb
        i0 = (b - 1) * L + 1; i1 = b * L;
        rm = sum(rep(i0:i1)) / sr / 60;
        n = zeros(NCell, 1); ng = n; amp = [];
        for i = 1:NCell
            in = Act{i}(:) >= i0 & Act{i}(:) <= i1;
            n(i) = sum(in);
            if bruit(i) > 0
                p = double(Prom{i}(:)) / bruit(i); p = p(in);
                ng(i) = sum(p > 6); amp = [amp; p]; %#ok<AGROW>
            end
        end
        T = [T; table(string(s.nom{1}), b, (b - 1) * tranche_min, round(rm, 1), ...
            round(mean(n) / rm, 2), round(mean(ng) / rm, 2), round(100 * mean(ng > 0)), round(median(amp), 1), ...
            'VariableNames', {'session', 'tranche', 'debut_min', 'repos_min', 'trans_cell_min', ...
            'grands_cell_min', 'pct_actives', 'amp_med'})]; %#ok<AGROW>
    end
    fprintf('%s fait\n', s.nom{1});
end
T.trans_cell_min(T.repos_min < 0.5) = NaN; T.grands_cell_min(T.repos_min < 0.5) = NaN;
writetable(T, fullfile(dossier_sortie, 'activite_par_tranche.csv'));
f = figure('Visible', 'off', 'Position', [50 50 1200 800], 'Color', 'w');
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact');
va = {'trans_cell_min', 'grands_cell_min', 'pct_actives', 'amp_med'};
lab = {'transients / cell / min repos', 'grands transients / cell / min repos', '% cellules avec grand transient', 'amplitude médiane (x bruit)'};
u = unique(T.session, 'stable'); c = lines(numel(u));
for j = 1:4
    ax = nexttile(tl); hold(ax, 'on')
    for k = 1:numel(u)
        r = T.session == u(k);
        st = '-o'; if contains(u(k), {'230320', '231120', '190124'}), st = '--s'; end
        plot(ax, T.debut_min(r) + tranche_min / 2, T.(va{j})(r), st, 'Color', c(k, :), 'LineWidth', 1.2, 'MarkerSize', 4);
    end
    ylabel(ax, lab{j}); xlabel(ax, 'temps (min)'); box(ax, 'off')
end
lg = legend(ax, strrep(u, '_', ' '), 'FontSize', 7); lg.Layout.Tile = 'east';
title(tl, sprintf('Activité au repos par tranche de %d min (tirets = références)', tranche_min));
exportgraphics(f, fullfile(dossier_sortie, 'activite_par_tranche.png'), 'Resolution', 110); close(f)
end
