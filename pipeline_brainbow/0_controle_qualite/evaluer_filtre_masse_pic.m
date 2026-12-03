function T = evaluer_filtre_masse_pic(session, reglages)
%EVALUER_FILTRE_MASSE_PIC  Effet, sur toute une session, du filtre « masse ≥
%   m et pic ≥ p » appliqué aux PA discrets de l'inférence originale de
%   CASCADE sur ΔF/F v4 (1er déc. 2026, demandé par l'utilisateur).
%   reglages : n x 2, [masse pic] par ligne. Mêmes règles que la visionneuse
%   (événement = prob > 0,04, trous d'une image comblés ; PA gardés dans
%   l'événement ± 2 images ; repos seulement). Faux = événements de la trace
%   inversée passant le même filtre, hors masques (fins de bouffées 2σ,
%   creux 4σ, course −2/+3 s, 0,5 s / 3 s autour des événements de masse ≥ 2).
%   Lecture seule de resultats_v4_calibre et resultats_cascade75_mpd6.
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
dN = fullfile(r, 'resultats_v4_calibre', session);
N = load(fullfile(dN, 'pretraitement.mat'), 'DFF0', 'WinRest', 'sampling_rate', 'diagnostic', 'Raster');
A = load(fullfile(r, 'resultats_cascade75_mpd6', session, 'pretraitement.mat'), 'Raster');
m = N.diagnostic.bouffees.opts.modele;
C = load(fullfile(dN, 'cache', 'calibre', 'reel', ['cascade_' m '.mat']), 'spike_prob');
I = load(fullfile(dN, 'cache', 'calibre', 'inverse', ['cascade_' m '.mat']), 'spike_prob');
D = load(fullfile(dN, 'cache', 'calibre', 'reel', ['cascade_discrets_' m '.mat']), 'n_pa');
fs = N.sampling_rate; [nc, nz] = size(N.DFF0);
rep = false(1, nz); rep(N.WinRest) = true; mr = sum(rep) / fs / 60;
% événements réels et inversés, masques : une fois par cellule
E = cell(nc, 1);
for c = 1:nc
    x = double(N.DFF0(c, :)); md = median(x(rep), 'omitnan'); dx = diff(x);
    sg = 1.4826 * median(abs(dx - median(dx, 'omitnan')), 'omitnan') / sqrt(2);
    M = dil(movmean(x, max(1, round(0.5 * fs)), 'omitnan') > md + 2 * sg, round(0.5 * fs), round(fs)) ...
        | dil(x < md - 4 * sg, round(fs), round(fs)) | dil(~rep, round(2 * fs), round(3 * fs));
    p1 = double(C.spike_prob(c, :)); p1(isnan(p1)) = 0; [q1, m1, k1] = evts(p1);
    for e = find(m1 >= 2), M(max(1, q1{e}(1) - round(0.5 * fs)):min(nz, q1{e}(end) + round(3 * fs))) = true; end
    p2 = double(I.spike_prob(c, :)); p2(isnan(p2)) = 0; [q2, m2, k2] = evts(p2);
    pic2 = cellfun(@(q) q(find(p2(q) == max(p2(q)), 1)), q2);
    ok = rep(pic2) & ~M(pic2);
    E{c} = struct('q1', {q1}, 'm1', m1, 'k1', k1, 'm2', m2(ok), 'k2', k2(ok), 'min_nul', sum(rep & ~M) / fs / 60);
end
tx = @(R) sum((R > 0) & rep, 2) / mr;
lignes = {};
ajouter('A108 (F0 p10, original)', tx(A.Raster), NaN(nc, 1));
ajouter('calibré par cellule (B)', tx(N.Raster), NaN(nc, 1));
for i = 1:size(reglages, 1)
    ms = reglages(i, 1); ps = reglages(i, 2);
    R = zeros(nc, nz); fx = zeros(nc, 1);
    for c = 1:nc
        g = false(1, nz); e = E{c};
        for j = find(e.m1 >= ms & e.k1 >= ps), q = e.q1{j}; g(max(1, q(1) - 2):min(nz, q(end) + 2)) = true; end
        R(c, :) = D.n_pa(c, :) .* g;
        fx(c) = sum(e.m2 >= ms & e.k2 >= ps) / max(e.min_nul, eps);
    end
    ajouter(sprintf('original v4, masse ≥ %.2f, pic ≥ %.2f', ms, ps), tx(R), fx);
end
T = cell2table(lignes, 'VariableNames', {'reglage', 'images_min_mediane', 'images_min_p90', 'faux_min_median', ...
    'faux_min_p90', 'part_faux_session', 'cellules_faux_sup_0_3'});
disp(T);

    function ajouter(nom, t, f)
        v = t > 0;
        lignes(end + 1, :) = {nom, median(t(v)), prctile(t(v), 90), median(f(v), 'omitnan'), prctile(f(v), 90), ...
            sum(f(v), 'omitnan') / sum(t(v)), sum(f(v) > 0.3)};
    end

    function M = dil(Bm, av, ap)
        cs = [0, cumsum(double(Bm))];
        lo = max(1, (1:nz) - ap); hi = min(nz, (1:nz) + av);
        M = (cs(hi + 1) - cs(lo)) > 0;
    end
end

function [q, mm, kk] = evts(p)
a = p > 0.04; a(2:end - 1) = a(2:end - 1) | (a(1:end - 2) & a(3:end));
cc = bwconncomp(a); q = cc.PixelIdxList;
mm = cellfun(@(z) sum(p(z)), q); kk = cellfun(@(z) max(p(z)), q);
end
