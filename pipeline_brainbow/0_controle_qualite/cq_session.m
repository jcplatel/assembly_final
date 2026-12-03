function [m, C] = cq_session(s, o)
%CQ_SESSION  Toutes les mesures de qualité d'une session (une ligne de la table).
%   LECTURE SEULE dans le dossier des données : preprocessing_7 n'est pas
%   appelé, car il écrit badframes.mat dans le dossier suite2p. Les mêmes
%   sous-fonctions sont appelées une par une.
%   m : mesures (struct de scalaires). C : données pour les figures et pour
%   la cohérence des couleurs (petit, gardé dans le cache).
m = struct(); C = struct(); m.erreur = '';
d = avec_separateur(s.dossier_suite2p);
um = s.um_par_px; if ~(um > 0), um = o.um_defaut; end

%% ---------- Lecture ----------
S = load(s.fichier_data, 'data_recording'); rec = S.data_recording; clear S
F = single(rec.F); sr = double(rec.sampling_rate); [NCell, Nz] = size(F);
A = load([d 'Fall.mat'], 'F', 'Fneu', 'ops');
[stat, est] = charger_masques(d);
ic = find(est(:, 1) == 1);
ops = A.ops;
sz = double([ops.Ly ops.Lx]);
m.n_cellules = NCell;
m.n_roi = size(est, 1);
m.pct_gardees = 100 * numel(ic) / size(est, 1);
m.masques_corriges = double(isfile([d 'masques_corriges.mat']));
m.n_iscell = numel(ic);
m.Nz = Nz; m.duree_min = Nz / sr / 60; m.sr = sr; m.um_par_px = um;

%% ---------- 1. Masques ----------
npix = nan(numel(ic), 1); allong = npix; contraste = npix; cx = npix; cy = npix;
X = cell(1, numel(ic)); Y = X; contour_ = X;
mi = double(ops.meanImg);
toutes = false(sz);
for j = 1:numel(ic)
    [x, y] = pixels(stat, ic(j), sz);
    X{j} = x; Y{j} = y;
    npix(j) = numel(x); cx(j) = mean(x); cy(j) = mean(y);
    toutes(sub2ind(sz, y, x)) = true;
end
n_rec = zeros(sz);
for j = 1:numel(ic)
    k = sub2ind(sz, Y{j}, X{j}); n_rec(k) = n_rec(k) + 1;
    y0 = max(1, min(Y{j}) - 6); y1 = min(sz(1), max(Y{j}) + 6);
    x0 = max(1, min(X{j}) - 6); x1 = min(sz(2), max(X{j}) + 6);
    bw = false(y1 - y0 + 1, x1 - x0 + 1);
    bw(sub2ind(size(bw), Y{j} - y0 + 1, X{j} - x0 + 1)) = true;
    p = regionprops(bw, 'Area', 'MajorAxisLength', 'MinorAxisLength');
    [~, g] = max([p.Area]);
    allong(j) = p(g).MajorAxisLength / max(p(g).MinorAxisLength, 1);
    % anneau de 2 à 5 px autour du masque, hors des autres masques
    an = imdilate(bw, strel('disk', 5, 0)) & ~imdilate(bw, strel('disk', 2, 0)) & ~toutes(y0:y1, x0:x1);
    if any(an(:))
        I = mi(y0:y1, x0:x1); contraste(j) = mean(I(bw)) / mean(I(an));
    end
    b = bwboundaries(bw, 'noholes');
    [~, g] = max(cellfun(@(q) size(q, 1), b));
    contour_{j} = single([b{g}(:, 2) + x0 - 1, b{g}(:, 1) + y0 - 1]);
end
m.npix_median = median(npix);
m.diam_um = 2 * sqrt(median(npix) / pi) * um;
m.cv_taille = std(npix) / mean(npix);
m.pct_gros = 100 * mean(npix > 2.5 * median(npix));
m.pct_allonges = 100 * mean(allong > 2.5);
m.contraste_masque = median(contraste, 'omitnan');
m.pct_px_partages = 100 * sum(n_rec(:) > 1) / max(sum(n_rec(:) > 0), 1);
if size(est, 2) > 1, m.proba_cellule = median(est(ic, 2)); else, m.proba_cellule = NaN; end
% F de data_recording = les mêmes cellules, dans le même ordre que Fall ?
m.corr_F_fall = NaN; m.corr_F_neuropile = NaN;
if numel(ic) == NCell && size(A.F, 2) == Nz
    Fa = single(A.F(ic, :)); Fn = single(A.Fneu(ic, :));
    r1 = corr_lignes(F, Fa); r2 = corr_lignes(F, Fa - 0.7 * Fn);
    m.corr_F_fall = max(median(r1, 'omitnan'), median(r2, 'omitnan'));
    m.corr_F_neuropile = median(corr_lignes(Fa, Fn), 'omitnan');
end
A.F = []; A.Fneu = [];

%% ---------- 2. Vitesse et course ----------
v = double(rec.speed(:)');
m.n_vitesse_manquante = max(0, Nz - numel(v)) + sum(isnan(v));
if numel(v) >= Nz, v = v(1:Nz); else, v(end+1:Nz) = NaN; end
vs = smoothdata(v, 'gaussian', 50);
m.pct_course = 100 * mean(vs > 1);                       % même règle que preprocessing_7
m.course_min = sum(vs > 1) / sr / 60;
os = options_sequences(struct());
vc = smoothdata(v, 'gaussian', os.lissage_vitesse);      % même règle que cellules_sequence
ch = diff([0, double(vc > os.seuil_vitesse), 0]);
deb = find(ch == 1) - 1; fin = find(ch == -1) - 1;
m.n_courses = sum(deb >= 1);
m.n_courses_2s = sum(deb >= 1 & (fin - deb) >= 2 * sr);  % au moins 2 s
m.vitesse_moy_course = mean(v(v > 2), 'omitnan');
m.vitesse_max = max(v);
m.distance_m = sum(v(v > 0.5), 'omitnan') / sr / 100;
m.n_tours = NaN; m.position_max = NaN;
if isfield(rec, 'position') && ~isempty(rec.position)
    po = double(rec.position(:)'); m.position_max = max(po);
    % retours à zéro de la position, pendant la course seulement (à l'arrêt,
    % la position tremble autour de zéro et compte de faux tours)
    pc = po(1:min(numel(po), Nz)); pc = pc(vc(1:numel(pc)) > os.seuil_vitesse);
    m.n_tours = sum(diff(pc) < -0.5 * max(po));
end

%% ---------- 3. Activité ----------
[Tr, bad] = motion_correction_substraction2(F, d, v, false);   % n'écrit rien
if numel(bad) ~= Nz, bad = false(1, Nz); end
bad = logical(bad(:)');
m.pct_bad = 100 * mean(bad);
m.rejet_manuel_s = 0;
if isfile([d 'images_rejetees_manuelles.mat'])
    M = load([d 'images_rejetees_manuelles.mat'], 'intervalles_s'); t = (0:Nz-1) / sr;
    for k = 1:size(M.intervalles_s, 1)
        bad = bad | (t >= M.intervalles_s(k, 1) & t <= M.intervalles_s(k, 2));
    end
    m.rejet_manuel_s = sum(diff(M.intervalles_s, 1, 2));
end
m.mouvement_px = NaN; m.mouvement_max_px = NaN;
if isfield(ops, 'xoff')
    h = hypot(double(ops.xoff(:)) - median(double(ops.xoff(:))), double(ops.yoff(:)) - median(double(ops.yoff(:))));
    m.mouvement_px = median(h); m.mouvement_max_px = max(h);
end
% marche de luminosité (artefact du champ) et dérive, sur la moyenne des cellules
pop = double(mean(Tr, 1)); w = round(5 * sr);
av = movmedian(pop, [w 0]); ap = movmedian(pop, [0 w]);
[m.saut_F_pct, i] = max(100 * abs(ap(w+1:end-w) - av(w+1:end-w)) / median(pop));
m.saut_F_t_s = (i + w) / sr;
q = floor(Nz / 10);
m.derive_F_pct = 100 * abs(median(pop(end-q+1:end)) - median(pop(1:q))) / median(pop);
[DFF0, F0] = baseline_calculation_glissante2(double(Tr), bad, sr);
m.pct_F0_negatif = 100 * mean(any(F0 <= 0, 2)); clear F0
Tr1b = sgolayfilt(DFF0', 3, o.pre.SG_window)';
demi = (o.pre.SG_window - 1) / 2;
bad_e = logical(movmax(double(bad), [demi demi]));
actif = logical(movmax(double(vs > 1), [3 3]));
rep = bwareaopen(~actif & vs > -0.1 & ~bad_e, floor(sr * 3));
WinRest = find(rep);
m.repos_min = numel(WinRest) / sr / 60;
m.trans_cell_min = NaN; m.pct_actives = NaN; m.amp_bruit = NaN; m.grands_cell_min = NaN; m.pct_cell_grands = NaN;
m.pct_doublons = NaN; m.n_SCE = NaN; m.SCE_hasard = NaN; m.part_SCE_hasard = NaN; m.SCE_seuil = NaN;
m.SCE_min = NaN; m.SCE_cellules = NaN; m.SCE_cellules_pct = NaN; m.n_images_artefact = NaN; m.pct_dans_SCE = NaN;
TRace = []; SumAct = zeros(1, Nz);
m.bruit_nu = median(100 * median(abs(diff(DFF0, 1, 2)), 2) / sqrt(sr), 'omitnan');  % Rupprecht 2021, %/sqrt(Hz)
m.asymetrie = median(skewness(DFF0(:, ~bad), 1, 2), 'omitnan');
if numel(WinRest) > 10 * sr
    [Ra, Act, th, Prom] = transient_detection_shot_theta2(Tr1b, o.pre.MinPeakDistance, ...
        o.pre.threshold_peak, WinRest, DFF0, false);
    n = cellfun(@numel, Act); n = n(:);
    m.pct_actives = 100 * mean(n > 0);
    m.trans_cell_min = median(n) / m.repos_min;
    bruit = th(:) / o.pre.threshold_peak; amp = nan(NCell, 1);
    for i = 1:NCell
        if n(i) > 0 && bruit(i) > 0, amp(i) = median(double(Prom{i})) / bruit(i); end
    end
    m.amp_bruit = median(amp, 'omitnan');
    % grands transients (> 6 x bruit) : au seuil de 3,09, une cellule sans
    % signal a déjà des pics de bruit ; amp_bruit et pct_actives ne trient rien
    ng = zeros(NCell, 1);
    for i = 1:NCell
        if bruit(i) > 0, ng(i) = sum(double(Prom{i}) > 6 * bruit(i)); end
    end
    m.grands_cell_min = mean(ng) / m.repos_min;
    m.pct_cell_grands = 100 * mean(ng >= 3);
    if numel(ic) == NCell
        D = detecter_doublons(Tr1b, WinRest, X, Y, 0.7);
        m.pct_doublons = 100 * numel(D.retirees) / NCell;
        Ra(D.retirees, :) = 0;
    end
    po = o.pre; po.sampling_rate = sr;
    [Race, SumAct, ~, NRace, ~, TRace, ~, ~, ~, di] = SCE_detection5(Ra, po, bad_e, s.graine, rep);
    m.n_SCE = NRace; m.SCE_hasard = di.n_SCE_hasard; m.part_SCE_hasard = di.n_SCE_hasard / max(NRace, 1);
    m.SCE_seuil = di.seuil_SCE; m.SCE_min = NRace / m.repos_min; m.n_images_artefact = di.n_trames_artefact;
    if NRace > 0
        m.SCE_cellules = median(sum(Race, 1));
        m.SCE_cellules_pct = 100 * m.SCE_cellules / NCell;
        m.pct_dans_SCE = 100 * mean(sum(Race, 2) > 0);
    end
end
% CASCADE (analyse de référence), si elle existe
m.casc_n_SCE = NaN; m.casc_SCE_min = NaN; m.casc_part_hasard = NaN; m.casc_PA_cell_min = NaN; m.casc_seuil = NaN;
for k = 1:numel(o.dossiers_cascade)
    f = fullfile(o.dossiers_cascade{k}, s.nom, 'pretraitement.mat');
    if isfile(f)
        Q = load(f, 'diagnostic'); Q = Q.diagnostic; rm = Q.duree_repos_s / 60;
        m.casc_n_SCE = Q.NRace; m.casc_SCE_min = Q.NRace / rm; m.casc_seuil = Q.seuil_SCE;
        m.casc_part_hasard = Q.n_SCE_hasard / max(Q.NRace, 1);
        m.casc_PA_cell_min = median(double(Q.transients_percell)) / rm;
        break
    end
end

%% ---------- 4. Images Brainbow ----------
noms = {'red', 'green', 'blue'}; L = 'RVB';
m.satur_max_pct = 0; brut = cell(1, 3);
for c = 1:3
    m.(['snr_' L(c)]) = NaN; m.(['p99_' L(c)]) = NaN;
    f = [d noms{c} '.tif'];
    if ~isfile(f), continue; end
    I = double(imread(f)); if ndims(I) == 3, I = sum(I, 3); end
    brut{c} = single(I);
    m.satur_max_pct = max(m.satur_max_pct, 100 * mean(I(:) == max(I(:)) & max(I(:)) > 0));
    % contraste à l'échelle des cellules (2 à 8 px) / bruit des pixels
    bp = imgaussfilt(I, 2) - imgaussfilt(I, 8); br = I - imgaussfilt(I, 1);
    m.(['snr_' L(c)]) = prctile(bp(:), 99.5) / (1.4826 * mad(br(:), 1) / sqrt(8) + eps);
    m.(['p99_' L(c)]) = prctile(I(:), 99) / max(median(I(:)), eps);
end
fc = [d 'compositecalcium_V2.tif']; if ~isfile(fc), fc = [d 'compositecalcium.tif']; end
m.composite_V2 = double(endsWith(fc, '_V2.tif'));
m.decal_gcamp_px = NaN; m.decal_canal_px = NaN; m.gain_canal_pct = NaN; m.canal_decale = '';
m.corr_RV = NaN; m.corr_VB = NaN; m.corr_RB = NaN; m.corr_V_gcamp = NaN;
for c = 1:3, m.(['contraste_' L(c)]) = NaN; end
comp = [];
if isfile(fc) && numel(imfinfo(fc)) >= 4
    I = cell(1, 4); for k = 1:4, I{k} = double(imread(fc, k)); end
    if isequal(size(I{4}), size(mi))
        m.decal_gcamp_px = norm(cq_decalage(I{4}, mi));
        meilleur = 0; pire = 0;
        for c = 1:3
            [dec, g] = decalage_masques(I{c}, toutes);
            m.(['contraste_' L(c)]) = mean(I{c}(toutes)) / max(mean(I{c}(~toutes)), eps);
            if g > 0.03 && norm(dec) > pire
                pire = norm(dec); meilleur = 100 * g; m.canal_decale = L(c);
            end
        end
        m.decal_canal_px = pire; m.gain_canal_pct = meilleur;
        z = @(a, b) corr(a(toutes), b(toutes));
        m.corr_RV = z(I{1}, I{2}); m.corr_VB = z(I{2}, I{3}); m.corr_RB = z(I{1}, I{3}); m.corr_V_gcamp = z(I{2}, I{4});
    end
    comp = zeros([size(I{1}) 3], 'uint8');
    for c = 1:3
        lo = prctile(I{c}(:), 5); hi = prctile(I{c}(:), 99.7);
        comp(:, :, c) = uint8(255 * min(1, max(0, (I{c} - lo) / max(hi - lo, eps))));
    end
end
m.corr_rouges_recalage = NaN; m.corr_calcium_recalage = NaN;
if isfile([d 'recalage_V2.mat'])
    Rr = load([d 'recalage_V2.mat'], 'corr_rouges_apres', 'corr_calcium_apres');
    m.corr_rouges_recalage = Rr.corr_rouges_apres; m.corr_calcium_recalage = Rr.corr_calcium_apres;
end

%% ---------- 5. Couleurs (même fichier que le pipeline) ----------
coul = nan(NCell, 1); m.source_couleur = '';
try
    [coul, pc, src] = charger_couleurs(d, s.fichier_colorcell);
    [~, pc] = fileparts(pc); m.source_couleur = [src ':' pc];
catch err
    m.erreur = [m.erreur ' couleurs: ' err.message];
end
m.couleur_taille_ok = double(numel(coul) == NCell);
nc = arrayfun(@(k) sum(coul == k), 1:8);
m.n_colorees = sum(nc(1:6)); m.pct_colorees = 100 * m.n_colorees / NCell;
m.pct_noires = 100 * nc(8) / NCell; m.pct_blanches = 100 * nc(7) / NCell;
nmc = {'R', 'V', 'B', 'RV', 'RB', 'VB'};
for k = 1:6, m.(['pct_' nmc{k}]) = 100 * nc(k) / max(m.n_colorees, 1); end
m.min_couleur_pct = 100 * min(nc(1:6)) / max(m.n_colorees, 1);
m.max_couleur_pct = 100 * max(nc(1:6)) / max(m.n_colorees, 1);
m.pct_rejet_faible = NaN; m.k_fuite_V = NaN; m.marge_med = NaN; m.roi_R = NaN; m.roi_V = NaN; m.roi_B = NaN;
if isfile([d 'couleurs_details_Auto.mat'])
    E_ = load([d 'couleurs_details_Auto.mat'], 'id_low_intensity', 'params_fuite', 'marge', 'roi_red', 'roi_green', 'roi_blue');
    m.pct_rejet_faible = 100 * numel(E_.id_low_intensity) / NCell;
    m.k_fuite_V = E_.params_fuite.k(1); m.marge_med = median(E_.marge, 'omitnan');
    m.roi_R = prctile(E_.roi_red, 75); m.roi_V = prctile(E_.roi_green, 75); m.roi_B = prctile(E_.roi_blue, 75);
end

%% ---------- Données gardées ----------
C.coul = coul; C.cx = cx; C.cy = cy; C.contour = contour_; C.npix = npix;
C.meanImg = single(mi); C.rouge = brut{1}; C.comp = comp;
C.v = single(v); C.SumAct = single(SumAct); C.TRace = TRace; C.sr = sr; C.rep = rep; C.bad = bad; C.pop = single(pop);
[~, or] = sort(std(DFF0, 0, 2), 'descend'); or = or(1:min(15, NCell));
C.traces = single(DFF0(or, :));
end


function [x, y] = pixels(stat, n, sz)
if iscell(stat), st = stat{n}; else, st = stat(n); end
x = double(st.xpix(:)) + 1; y = double(st.ypix(:)) + 1;
ok = x >= 1 & x <= sz(2) & y >= 1 & y <= sz(1); x = x(ok); y = y(ok);
end


function r = corr_lignes(a, b)
a = a - mean(a, 2); b = b - mean(b, 2);
r = sum(a .* b, 2) ./ sqrt(sum(a .^ 2, 2) .* sum(b .^ 2, 2));
end


function [dec, gain] = decalage_masques(I, M)
% décalage entier (+/- 6 px) qui maximise le contraste dans/hors masques
% (comme controle_recalage_composites)
c0 = mean(I(M)) / mean(I(~M)); best = c0; dec = [0 0]; [h, w] = size(I);
for dx = -6:6
    for dy = -6:6
        J = zeros(h, w); xs = max(1, 1 - dx):min(w, w - dx); ys = max(1, 1 - dy):min(h, h - dy);
        J(ys + dy, xs + dx) = I(ys, xs);
        val = mean(J(M)) / mean(J(~M));
        if val > best, best = val; dec = [dx dy]; end
    end
end
gain = best / c0 - 1;
end
