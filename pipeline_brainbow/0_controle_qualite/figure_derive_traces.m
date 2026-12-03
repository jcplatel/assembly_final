function R = figure_derive_traces(animaux_sessions, dossier_sortie)
%FIGURE_DERIVE_TRACES  Traces de F des sessions à forte dérive (QC, 26 nov. 2026).
%   animaux_sessions : {'411582','230330'; ...} (id_animal, id_session)
%   Pour chaque plan de chaque session, et pour la session incluse la moins
%   dérivante du même animal (référence), une figure :
%     haut   : F moyen de la population (même Tr que cq_session) + vitesse
%     milieu : 8 cellules (F / médiane du premier dixième), choisies du
%              quantile 5 % au 95 % du rapport dernier / premier dixième
%     bas    : histogramme de ce rapport par cellule (session vs référence)
%   Une baisse commune à toutes les cellules = photoblanchiment / laser ;
%   des cellules qui baissent pendant que d'autres montent = dérive en z.
%   LECTURE SEULE. R : tableau de synthèse.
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
Q = readtable(fullfile(o.sortie, 'qualite_sessions.xlsx'), 'Sheet', 'sessions', 'TextType', 'char');
[~, ia, ib] = intersect(S.nom, Q.nom, 'stable');
S = S(ia, :); S.derive = Q.derive_F_pct(ib);
R = table();
for a = 1:size(animaux_sessions, 1)
    an = animaux_sessions{a, 1}; se = animaux_sessions{a, 2};
    lig = find(strcmp(S.id_animal, an) & strcmp(S.id_session, se) & S.inclure == 1)';
    autres = find(strcmp(S.id_animal, an) & ~strcmp(S.id_session, se) & S.inclure == 1);
    [~, k] = min(S.derive(autres)); ref = autres(k);
    Dref = [];
    if ~isempty(ref), Dref = charger(S(ref, :)); end
    for l = lig
        D = charger(S(l, :));
        f = figure('Visible', 'off', 'Position', [50 50 1100 950], 'Color', 'w');
        t = tiledlayout(f, 4, 1, 'TileSpacing', 'compact');
        title(t, sprintf('%s   dérive %.0f %%', strrep(S.nom{l}, '_', ' '), S.derive(l)));
        ax = nexttile(t); tm = (0:D.Nz-1) / D.sr / 60;
        yyaxis(ax, 'right'); plot(ax, tm, D.v, 'Color', [.75 .75 .75]); ylabel(ax, 'vitesse');
        yyaxis(ax, 'left'); plot(ax, tm, D.pop, 'k'); ylabel(ax, 'F moyen pop.');
        xline(ax, tm([D.q, D.Nz-D.q]), '--b'); xlim(ax, tm([1 end])); box(ax, 'off')
        ax = nexttile(t, [2 1]); hold(ax, 'on')
        [~, o_] = sort(D.ratio); n = numel(o_);
        pick = o_(max(1, round(linspace(0.05, 0.95, 8) * n)));
        for j = 1:numel(pick)
            y = movmean(D.Tr(pick(j), :) / D.f0(pick(j)), round(D.sr));
            plot(ax, tm, y + 1.2 * (j - 1), 'LineWidth', 0.6);
            text(ax, tm(end), 1.2 * (j - 1) + 1, sprintf(' c%d  x%.2f', pick(j), D.ratio(pick(j))), 'FontSize', 8);
        end
        xlim(ax, tm([1 end])); xlabel(ax, 'temps (min)'); ylabel(ax, 'F / F(début), lissé 1 s, décalé');
        ax = nexttile(t); hold(ax, 'on'); e = linspace(-1.5, 1.5, 61);
        histogram(ax, log2(D.ratio), e, 'Normalization', 'probability', 'FaceColor', [.85 .3 .2]);
        lg = {sprintf('session (méd x%.2f)', median(D.ratio))};
        if ~isempty(Dref)
            histogram(ax, log2(Dref.ratio), e, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', 'k', 'LineWidth', 1.2);
            lg{end+1} = sprintf('réf. %s (dérive %.0f %%, méd x%.2f)', strrep(S.nom{ref}, '_', ' '), S.derive(ref), median(Dref.ratio)); %#ok<AGROW>
        end
        xline(ax, 0, 'k:'); legend(ax, lg, 'Location', 'northwest', 'Box', 'off');
        xlabel(ax, 'log2(F dernier dixième / F premier dixième), par cellule'); ylabel(ax, 'part des cellules');
        fp = fullfile(dossier_sortie, [S.nom{l} '.png']);
        exportgraphics(f, fp, 'Resolution', 110); close(f)
        r = D.ratio;
        R = [R; table(string(S.nom{l}), numel(r), round(S.derive(l)), round(median(r), 2), ...
            round(100 * mean(r < 0.7)), round(100 * mean(r > 1/0.7)), round(iqr(log2(r)), 2), ...
            round(median(Dref.ratio), 2), round(iqr(log2(Dref.ratio)), 2), string(S.nom{ref}), ...
            'VariableNames', {'session', 'n_cell', 'derive_pct', 'rapport_med', 'pct_baisse30', 'pct_hausse30', ...
            'iqr_log2', 'ref_rapport_med', 'ref_iqr_log2', 'reference'})]; %#ok<AGROW>
        fprintf('%s fait\n', S.nom{l});
    end
end
writetable(R, fullfile(dossier_sortie, 'synthese_derive.csv'));
disp(R)
end

function D = charger(s)
d = s.dossier_suite2p{1}; if ~any(d(end) == '\/'), d = [d filesep]; end
X = load(s.fichier_data{1}, 'data_recording'); rec = X.data_recording;
F = single(rec.F); D.sr = double(rec.sampling_rate); D.Nz = size(F, 2);
v = double(rec.speed(:)'); if numel(v) >= D.Nz, v = v(1:D.Nz); else, v(end+1:D.Nz) = NaN; end
Tr = motion_correction_substraction2(F, d, v, false);
D.Tr = double(Tr); D.v = smoothdata(v, 'gaussian', 50);
D.pop = mean(D.Tr, 1); D.q = floor(D.Nz / 10);
D.f0 = median(D.Tr(:, 1:D.q), 2);
D.ratio = median(D.Tr(:, end-D.q+1:end), 2) ./ D.f0;
D.ratio(~(D.ratio > 0)) = NaN;
end
