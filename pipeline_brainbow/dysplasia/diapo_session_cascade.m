function ok = diapo_session_cascade(ds, titre, ppt)
%DIAPO_SESSION_CASCADE  (2 déc. 2026, demandé par l'utilisateur)
%   Une diapositive par session terminée de lancer_cascade_dysplasia, ajoutée
%   à la fin de ppt (append_ppt_log.py, append-only).
%   Figure : 6 cellules de la session, bruit faible (<= p20) / moyen (p40-p60)
%   / fort (>= p80), chacune peu active (ev/min <= p25 du niveau) ou active
%   (>= p75). Trace = (F - F0 v4 moyen)/F0 v4 moyen, MÊME échelle pour les
%   6 cellules, barre d'échelle ; dessous, PA discrets CASCADE.
%   Crée ds\diapo_faite.txt si la diapo a été ajoutée (sinon réessai au
%   prochain lancement, p. ex. si le PPT est ouvert).
ok = false;
if isfile(fullfile(ds, 'diapo_faite.txt')), ok = true; return; end
L = load(fullfile(ds, 'resultats.mat'), 'roi', 'bruit', 'ev_min', 'n_pa', 'info');
br = L.bruit(:); ev = L.ev_min(:); n = numel(br);
% ---------- choix des 6 cellules
choix = zeros(0, 3);      % cellule, niveau, actif
if n >= 6
    q = prctile(br, [20 40 60 80]);
    niv = {br <= q(1), br >= q(2) & br <= q(3), br >= q(4)};
    rng(1);
    for v = 1:3
        for a = 1:2
            m = niv{v};
            if a == 1, c = find(m & ev <= prctile(ev(m), 25)); else, c = find(m & ev >= prctile(ev(m), 75)); end
            c = setdiff(c, choix(:, 1));
            if ~isempty(c), choix(end + 1, :) = [c(randi(numel(c))), v, a]; end %#ok<AGROW>
        end
    end
else
    choix = [(1:n)', ones(n, 1), ones(n, 1)];
end
nc = size(choix, 1);
F = charger_F_iscell(L.info.fall);
F = double(F(L.roi(choix(:, 1)) + 1, :));
fs = L.info.fs; T = size(F, 2); t = (0:T - 1) / fs; dur = t(end);
F0 = baseline_repos_iteratif(F, true(1, T), fs);
m0 = mean(F0, 2); Y = (F - m0) ./ m0; Y0 = (F0 - m0) ./ m0;
ylo = prctile(Y(:), 0.1); yhi = prctile(Y(:), 99.9);
pas = [0.1 0.2 0.25 0.5 1 2 5]; barre = pas(find(pas <= (yhi - ylo) / 2, 1, 'last'));
if isempty(barre), barre = 0.05; end
sc = @(y) 1.2 + 3 * (min(max(y, ylo), yhi) - ylo) / (yhi - ylo);
nb = {'low noise', 'medium noise', 'high noise'}; na = {'low activity', 'high activity'};
% ---------- figure
fig = figure('Color', 'w', 'Position', [20 20 2400 1500], 'Visible', 'off');
tl = tiledlayout(fig, nc, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
xfin = dur * 1.012;
for k = 1:nc
    i = choix(k, 1);
    ax = nexttile(tl); hold(ax, 'on');
    plot(ax, t, sc(Y(k, :)), '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.35);
    plot(ax, t, sc(Y0(k, :)), '-', 'Color', [0.10 0.45 0.80], 'LineWidth', 1.4);
    cp = find(Y(k, :) > yhi);
    if ~isempty(cp), plot(ax, t(cp), sc(yhi) + 0.12 + zeros(size(cp)), 'v', 'Color', [0.85 0.1 0.1], 'MarkerFaceColor', [0.85 0.1 0.1], 'MarkerSize', 4); end
    plot(ax, [xfin xfin], [sc(0) sc(barre)], 'k-', 'LineWidth', 2);
    text(ax, xfin + 0.004 * dur, sc(0), '0', 'FontSize', 8);
    text(ax, xfin + 0.004 * dur, sc(barre), sprintf('%g dF/F0', barre), 'FontSize', 8);
    p = full(L.n_pa(i, :)); j = find(p > 0); h = min(0.85, 0.3 * p(j));
    plot(ax, [t(j); t(j)], [0.05 + zeros(1, numel(j)); 0.05 + h], '-', 'Color', [0.93 0.60 0.05], 'LineWidth', 1);
    ax.XLim = [0 dur * 1.07]; ax.YLim = [-0.05 4.5]; ax.YTick = 0.3;
    ax.YTickLabel = {sprintf('%.1f ev/min', ev(i))}; ax.FontSize = 9; box(ax, 'off');
    if n >= 6, lab = sprintf('%s, %s', nb{choix(k, 2)}, na{choix(k, 3)}); else, lab = 'all cells'; end
    title(ax, sprintf('ROI %d  -  %s  -  noise %.1f', L.roi(i), lab, br(i)), 'FontWeight', 'normal', 'FontSize', 10);
    if k ~= nc, ax.XTickLabel = {}; else, xlabel(ax, 'Time (s)'); end
end
title(tl, sprintf(['%s  -  %.2f Hz, %s\nSame scale for all traces (%.2f to %.2f dF/F0); blue = F0 v4; ' ...
    'red triangles = clipped; orange ticks = CASCADE spikes'], titre, fs, strrep(L.info.modele, '_high_noise', ''), ylo, yhi), ...
    'FontSize', 12, 'Interpreter', 'none');
img = fullfile(ds, 'diapo_traces.png');
exportgraphics(fig, img, 'Resolution', 100);
close(fig);
% ---------- notes et diapo
notes = 'D:\claude\brainbow project\logs\slide_notes.txt';
fid = fopen(notes, 'w', 'n', 'UTF-8');
fprintf(fid, '%d iscell cells, %.1f min (%d frames, %.2f Hz)\n', n, T / fs / 60, T, fs);
fprintf(fid, 'Model %s, no resampling, F0 v4\n', strrep(L.info.modele, '_high_noise', ' (high noise)'));
fprintf(fid, 'Noise median %.1f (IQR %.1f-%.1f)\n', median(br), prctile(br, 25), prctile(br, 75));
fprintf(fid, 'Events/min median %.2f (IQR %.2f-%.2f)\n', median(ev), prctile(ev, 25), prctile(ev, 75));
fprintf(fid, 'Silent cells: %d without spike, %d below 0.5 ev/min (%.0f%%)\n', sum(ev == 0), sum(ev < 0.5), 100 * mean(ev < 0.5));
fprintf(fid, 'Examples: low / medium / high noise (p20, p40-60, p80), each low and high activity\n');
fclose(fid);
py = 'C:\ProgramData\Anaconda3\python.exe';
scr = 'D:\claude\brainbow project\reports\append_ppt_log.py';
[st, out] = system(sprintf('"%s" "%s" --ppt "%s" --title "CASCADE - %s" --notes "%s" --img "%s"', ...
    py, scr, ppt, titre, notes, img));
if st == 0
    fid = fopen(fullfile(ds, 'diapo_faite.txt'), 'w'); fprintf(fid, '%s\n%s', char(datetime('now')), out); fclose(fid);
    ok = true;
else
    fprintf('  diapo non ajoutée (code %d) : %s\n', st, strtrim(out));
end
end
