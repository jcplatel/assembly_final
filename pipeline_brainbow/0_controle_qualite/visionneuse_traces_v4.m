function fig = visionneuse_traces_v4(session, cellules, visible)
%VISIONNEUSE_TRACES_V4  Fenêtre interactive (zoom, boutons) pour comparer
%   A108 et la nouvelle analyse (F0 v4 + CASCADE calibré) cellule par
%   cellule (1er déc. 2026, demandé par l'utilisateur).
%   Haut   : F (rempli, = F0 v4 · (1 + ΔF/F v4)) avec F0 A108 (orange) et
%            F0 v4 (bleu) -> juger la ligne de base.
%   Milieu : ΔF/F A108 (gris) et v4 (noir) ; traits : bleu findpeaks
%            (F0 A108), orange CASCADE A108, rouge nouvelle détection.
%   Bas    : probabilité de PA CASCADE sur ΔF/F v4, seuil de masse en titre.
%   Les 3 axes sont liés en temps ; zoom à la souris (barre d'outils).
%   Boutons : précédente / suivante, liste, « vue entière ». Le zoom en
%   temps est gardé quand on change de cellule (comparer le même moment).
%   Ex. : visionneuse_traces_v4('443669_220614_plane0_sans_indice', [5 498 629 665 351 707 380])
if nargin < 3, visible = true; end
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
dA = fullfile(r, 'resultats_cascade75_mpd6'); dN = fullfile(r, 'resultats_v4_calibre');
A = load(fullfile(dA, session, 'pretraitement.mat'), 'DFF0', 'Fzero', 'Raster', 'WinRest', 'WinActive', ...
    'sampling_rate', 'opts_utilisees');
N = load(fullfile(dN, session, 'pretraitement.mat'), 'DFF0', 'Fzero', 'Raster', 'diagnostic');
m = N.diagnostic.bouffees.opts.modele;
C = load(fullfile(dN, session, 'cache', 'calibre', 'reel', ['cascade_' m '.mat']), 'spike_prob');
D = load(fullfile(dN, session, 'cache', 'calibre', 'reel', ['cascade_discrets_' m '.mat']), 'n_pa');
CI = load(fullfile(dN, session, 'cache', 'calibre', 'inverse', ['cascade_' m '.mat']), 'spike_prob');
seuil_fixe = 0.7;    % masse minimale de l'événement (0,7 = réglage retenu le 1er déc.)
seuil_pic = 0.25;    % probabilité maximale minimale de l'événement (0,25 retenu)
pa_locaux = false;   % ne garder que les PA placés là où prob >= seuil_pic
fs = A.sampling_rate; nz = size(A.DFF0, 2); t = (0:nz - 1) / fs;
course = false(1, nz); course(A.WinActive) = true;
rep_log = false(1, nz); rep_log(A.WinRest) = true;
ou = A.opts_utilisees;
FP = transient_detection_shot_theta2(sgolayfilt(double(A.DFF0(cellules, :))', 3, ou.SG_window)', ...
    ou.MinPeakDistance, ou.threshold_peak, A.WinRest, A.DFF0(cellules, :), false);
B = N.diagnostic.bouffees;
min_repos = numel(A.WinRest) / fs / 60;
xa_all = double(A.DFF0(cellules, :)); xn_all = double(N.DFF0(cellules, :));
yl_d = [prctile([xa_all(:); xn_all(:)], 0.1), prctile([xa_all(:); xn_all(:)], 99.9)];   % même échelle ΔF/F pour toutes
yl_d(2) = yl_d(2) + 0.25;   % place pour les triangles
noms = arrayfun(@(c) sprintf('c%d', c), cellules, 'UniformOutput', false);

fig = figure('Name', sprintf('%s — A108 contre nouvelle détection', strrep(erase(session, '_sans_indice'), '_', ' ')), ...
    'NumberTitle', 'off', 'Position', [60 60 1500 850], 'Visible', ternaire(visible, 'on', 'off'), 'Color', 'w');
ax(1) = axes(fig, 'Position', [0.06 0.66 0.92 0.22]);
ax(2) = axes(fig, 'Position', [0.06 0.30 0.92 0.33]);
ax(3) = axes(fig, 'Position', [0.06 0.07 0.92 0.19]);
uicontrol(fig, 'Style', 'pushbutton', 'String', '◀ précédente', 'Units', 'normalized', ...
    'Position', [0.06 0.955 0.08 0.035], 'Callback', @(~, ~) changer(-1));
liste = uicontrol(fig, 'Style', 'popupmenu', 'String', noms, 'Units', 'normalized', ...
    'Position', [0.15 0.955 0.07 0.035], 'Callback', @(s, ~) montrer(s.Value, true));
uicontrol(fig, 'Style', 'pushbutton', 'String', 'suivante ▶', 'Units', 'normalized', ...
    'Position', [0.23 0.955 0.08 0.035], 'Callback', @(~, ~) changer(1));
uicontrol(fig, 'Style', 'pushbutton', 'String', 'vue entière', 'Units', 'normalized', ...
    'Position', [0.32 0.955 0.07 0.035], 'Callback', @(~, ~) xlim(ax(1), t([1 end])));
uicontrol(fig, 'Style', 'text', 'String', 'violet, masse ≥', 'Units', 'normalized', ...
    'Position', [0.40 0.95 0.055 0.035], 'BackgroundColor', 'w', 'HorizontalAlignment', 'right', 'FontWeight', 'bold');
curseur = uicontrol(fig, 'Style', 'slider', 'Min', 0, 'Max', 3, 'Value', seuil_fixe, 'SliderStep', [0.05 0.25] / 3, ...
    'Units', 'normalized', 'Position', [0.46 0.958 0.13 0.03]);
case_seuil = uicontrol(fig, 'Style', 'edit', 'String', sprintf('%.2f', seuil_fixe), 'Units', 'normalized', ...
    'Position', [0.595 0.955 0.035 0.035], 'Callback', @(s, ~) changer_seuil(str2double(s.String)));
addlistener(curseur, 'ContinuousValueChange', @(s, ~) changer_seuil(round(s.Value * 20) / 20));   % pas de 0,05, en direct
% 2e ligne : pic de probabilité
uicontrol(fig, 'Style', 'text', 'String', 'violet, pic ≥', 'Units', 'normalized', ...
    'Position', [0.40 0.918 0.055 0.03], 'BackgroundColor', 'w', 'HorizontalAlignment', 'right', 'FontWeight', 'bold');
curseur_pic = uicontrol(fig, 'Style', 'slider', 'Min', 0, 'Max', 1, 'Value', seuil_pic, 'SliderStep', [0.01 0.1], ...
    'Units', 'normalized', 'Position', [0.46 0.921 0.13 0.03]);
case_pic = uicontrol(fig, 'Style', 'edit', 'String', sprintf('%.2f', seuil_pic), 'Units', 'normalized', ...
    'Position', [0.595 0.918 0.035 0.035], 'Callback', @(s, ~) changer_pic(str2double(s.String)));
addlistener(curseur_pic, 'ContinuousValueChange', @(s, ~) changer_pic(round(s.Value * 100) / 100));
uicontrol(fig, 'Style', 'checkbox', 'String', 'PA seulement où prob ≥ pic', 'Value', pa_locaux, 'Units', 'normalized', ...
    'Position', [0.64 0.92 0.14 0.03], 'BackgroundColor', 'w', 'Callback', @(s, ~) basculer_locaux(s.Value));
info_seuil = uicontrol(fig, 'Style', 'text', 'String', '', 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
    'Position', [0.635 0.952 0.36 0.04], 'BackgroundColor', 'w', 'FontSize', 9, 'ForegroundColor', [0.55 0 0.75], ...
    'FontWeight', 'bold');
info = uicontrol(fig, 'Style', 'text', 'String', '', 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
    'Position', [0.20 0.89 0.79 0.025], 'BackgroundColor', 'w', 'FontSize', 8.5);
uicontrol(fig, 'Style', 'checkbox', 'String', 'trace grise (ΔF/F A108)', 'Value', 1, 'Units', 'normalized', ...
    'Position', [0.06 0.89 0.13 0.025], 'BackgroundColor', 'w', 'Callback', @(s, ~) basculer_gris(s.Value));
voir_gris = true; ligne_grise = gobjects(0);
k = 1; traits = gobjects(0); pos = {}; finv = struct();
montrer(1, false);
linkaxes(ax, 'x'); xlim(ax(1), t([1 end]));
addlistener(ax(2), 'YLim', 'PostSet', @placer_traits);

    function changer(d)
        montrer(mod(k - 1 + d, numel(cellules)) + 1, true);
    end

    function montrer(j, garder)
        xl = xlim(ax(1)); k = j; liste.Value = j; c = cellules(j);
        for a = ax, cla(a); hold(a, 'on'); end
        % F et lignes de base
        Fv = double(N.Fzero(c, :)) .* (1 + xn_all(j, :));
        ylF = [prctile(Fv, 0.1), prctile(Fv, 99.9)];
        ombrer(ax(1), ylF + [-1 1] * 0.05 * diff(ylF));
        plot(ax(1), t, Fv, 'Color', [0.25 0.25 0.25], 'LineWidth', 0.5);
        plot(ax(1), t, double(A.Fzero(c, :)), 'Color', [0.95 0.55 0], 'LineWidth', 1.5);
        plot(ax(1), t, double(N.Fzero(c, :)), 'Color', [0 0.35 0.9], 'LineWidth', 1.5);
        ylim(ax(1), ylF + [-1 1] * 0.05 * diff(ylF)); ylabel(ax(1), 'F (u.a.)');
        legend(ax(1), {'F', 'F0 A108 (percentile 10, 120 s)', 'F0 v4 (repos, itératif)'}, 'Location', 'northeast', 'Box', 'off');
        % ΔF/F et détections
        ombrer(ax(2), yl_d);
        ligne_grise = plot(ax(2), t, xa_all(j, :), 'Color', [0.62 0.62 0.62], 'LineWidth', 0.5, ...
            'Visible', ternaire(voir_gris, 'on', 'off'));
        plot(ax(2), t, xn_all(j, :), 'k', 'LineWidth', 0.5); yline(ax(2), 0, 'b:');
        % marques collées à la trace : juste au-dessus du maximum local
        % (±3 images) des deux ΔF/F, décalées de 0,06 ΔF/F par méthode
        L = {FP(j, :), [0 0.45 0.9], 'findpeaks'; A.Raster(c, :), [0.95 0.55 0], 'CASCADE A108'; ...
            N.Raster(c, :), [0.85 0 0], 'nouvelle'; fixe(c), [0.55 0 0.75], 'original v4 filtré'};
        traits = gobjects(1, 4); pos = cell(1, 4);
        for l = 1:4
            pos{l} = find(L{l, 1} > 0);
            traits(l) = plot(ax(2), NaN, NaN, '-', 'Color', L{l, 2}, 'LineWidth', 1.4, 'DisplayName', L{l, 3});
        end
        ylim(ax(2), yl_d); placer_traits(); ylabel(ax(2), 'ΔF/F (même échelle pour toutes)');
        text(ax(2), 0.005, 0.97, 'gris ΔF/F A108, noir ΔF/F v4 ; traits en haut : bleu findpeaks, orange CASCADE A108, rouge nouvelle analyse (pipeline), violet CASCADE original sur v4 filtré par masse et pic (réglables)', ...
            'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 8, 'BackgroundColor', 'w');
        % probabilité CASCADE
        p = double(C.spike_prob(c, :)); p(isnan(p)) = 0;
        ombrer(ax(3), [0 1]);
        area(ax(3), t, p, 'FaceColor', [0.5 0.5 0.85], 'EdgeColor', 'none');
        ylim(ax(3), [0 max(0.2, max(p) * 1.05)]); ylabel(ax(3), 'prob. PA (v4)'); xlabel(ax(3), 'temps (s)');
        for a = ax, box(a, 'on'); end
        info.String = sprintf(['%s (%d/%d) | images avec détection / min de repos : findpeaks %.1f, CASCADE A108 %.1f, ' ...
            'nouvelle calibrée %.1f (seuil %.2f) | bruit %.1f | orange pâle = course'], noms{j}, j, numel(cellules), ...
            sum(FP(j, :) > 0) / min_repos, sum(A.Raster(c, :) > 0) / min_repos, sum(N.Raster(c, :) > 0) / min_repos, ...
            B.seuil_masse(c), B.bruit(c));
        finv = faux_inverse(c); afficher_seuil();
        if garder, xlim(ax(1), xl); end
    end

    function R = fixe(c)
        % PA discrets de CASCADE (inférence originale, ΔF/F v4) gardés dans
        % les événements (prob > 0,04, trous d'une image comblés) de masse
        % >= seuil_fixe, élargis de 2 images ; repos seulement
        p = double(C.spike_prob(c, :)); p(isnan(p)) = 0;
        a = p > 0.04; a(2:end - 1) = a(2:end - 1) | (a(1:end - 2) & a(3:end));
        cc = bwconncomp(a); g = false(1, nz);
        for e = 1:cc.NumObjects
            q = cc.PixelIdxList{e};
            if sum(p(q)) >= seuil_fixe && max(p(q)) >= seuil_pic
                g(max(1, q(1) - 2):min(nz, q(end) + 2)) = true;
            end
        end
        if pa_locaux, g = g & movmax(p, 3) >= seuil_pic; end   % ±1 image autour des images à prob >= pic
        R = double(D.n_pa(c, :)) .* g .* rep_log;
    end

    function basculer_gris(v)
        voir_gris = logical(v);
        if isgraphics(ligne_grise), ligne_grise.Visible = ternaire(voir_gris, 'on', 'off'); end
    end

    function changer_seuil(v)
        % ne redessine que la rangée violette (rapide, en direct)
        if ~isfinite(v), return; end
        seuil_fixe = max(0, v); curseur.Value = min(curseur.Max, seuil_fixe);
        case_seuil.String = sprintf('%.2f', seuil_fixe);
        pos{4} = find(fixe(cellules(k)) > 0); placer_traits(); afficher_seuil();
    end

    function changer_pic(v)
        if ~isfinite(v), return; end
        seuil_pic = min(1, max(0, v)); curseur_pic.Value = seuil_pic;
        case_pic.String = sprintf('%.2f', seuil_pic);
        pos{4} = find(fixe(cellules(k)) > 0); placer_traits(); afficher_seuil();
    end

    function basculer_locaux(v)
        pa_locaux = logical(v);
        pos{4} = find(fixe(cellules(k)) > 0); placer_traits(); afficher_seuil();
    end

    function afficher_seuil()
        f = sum(finv.masses >= seuil_fixe & finv.pics >= seuil_pic) / max(finv.minutes, eps);
        info_seuil.String = sprintf('violet : %.1f images/min | faux (trace inversée) %.2f /min, soit ~%.0f %% des détections', ...
            numel(pos{4}) / min_repos, f, 100 * f / max(numel(pos{4}) / min_repos, eps));
    end

    function S = faux_inverse(c)
        % événements de la trace inversée au repos, hors fins de bouffées
        % (trace lissée 0,5 s > médiane + 2σ), creux (< médiane − 4σ), 2 s avant /
        % 3 s après la course et 0,5 s avant / 3 s après un événement réel de
        % masse >= 2 (mêmes règles que le calibrage)
        x = double(N.DFF0(c, :)); rep = ismember(1:nz, A.WinRest);
        md = median(x(rep), 'omitnan'); dx = diff(x);
        sg = 1.4826 * median(abs(dx - median(dx, 'omitnan')), 'omitnan') / sqrt(2);
        M = dil(movmean(x, max(1, round(0.5 * fs)), 'omitnan') > md + 2 * sg, round(0.5 * fs), round(fs)) ...
            | dil(x < md - 4 * sg, round(fs), round(fs)) | dil(~rep, round(2 * fs), round(3 * fs));
        p1 = double(C.spike_prob(c, :)); p1(isnan(p1)) = 0;
        [q1, m1] = evts(p1);
        for e = find(m1 >= 2), M(max(1, q1{e}(1) - round(0.5 * fs)):min(nz, q1{e}(end) + round(3 * fs))) = true; end
        p2 = double(CI.spike_prob(c, :)); p2(isnan(p2)) = 0;
        [q2, m2] = evts(p2);
        pic = cellfun(@(q) q(find(p2(q) == max(p2(q)), 1)), q2);
        ok = rep(pic) & ~M(pic);
        pk2 = cellfun(@(q) max(p2(q)), q2);
        S = struct('masses', m2(ok), 'pics', pk2(ok), 'minutes', sum(rep & ~M) / fs / 60);
    end

    function [q, mm] = evts(p)
        a = p > 0.04; a(2:end - 1) = a(2:end - 1) | (a(1:end - 2) & a(3:end));
        cc = bwconncomp(a); q = cc.PixelIdxList; mm = cellfun(@(z) sum(p(z)), q);
    end

    function M = dil(Bm, av, ap)
        cs = [0, cumsum(double(Bm))];
        lo = max(1, (1:nz) - ap); hi = min(nz, (1:nz) + av);
        M = (cs(hi + 1) - cs(lo)) > 0;
    end

    function placer_traits(~, ~)
        if isempty(traits) || ~all(isgraphics(traits)), return; end
        yl = ylim(ax(2)); h = diff(yl);
        for l = 1:numel(traits)      % rangées en haut de la fenêtre affichée (recalculées au zoom)
            kk = pos{l}; y = yl(2) - h * (0.10 + 0.06 * (l - 1));
            n = nan(1, numel(kk));
            set(traits(l), 'XData', reshape([t(kk); t(kk); n], 1, []), ...
                'YData', reshape([repmat(y - 0.02 * h, 1, numel(kk)); repmat(y + 0.02 * h, 1, numel(kk)); n], 1, []));
        end
    end

    function ombrer(a, yl)
        cc = bwconncomp(course);
        for i = 1:cc.NumObjects
            s = cc.PixelIdxList{i};
            patch(a, t(s([1 end end 1])), yl([1 1 2 2]), [1 0.88 0.65], 'EdgeColor', 'none', 'FaceAlpha', 0.5, ...
                'HandleVisibility', 'off');
        end
    end
end

function v = ternaire(c, a, b)
if c, v = a; else, v = b; end
end
