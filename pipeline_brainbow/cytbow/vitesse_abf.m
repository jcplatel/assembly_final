function [speed, info] = vitesse_abf(fichier_abf, plan, n_plans, n_trames, longueur_ceinture_cm)
%VITESSE_ABF  Vitesse de course (cm/s) par trame d'imagerie, lue dans l'ABF.
%   Canaux (YAML nwb_abf_*.yaml) : 1 = trames d'imagerie (TTL, tous plans
%   alternés), 2-3 = encodeur en quadrature (tapis_ch2 / tapis_ch3),
%   4 = top tour. Calibration cm/pas : longueur_ceinture_cm / médiane des
%   pas nets entre deux tops tour (sinon NaN, signalé dans info).
%   plan : 0 ou 1 ; n_plans : 2 ; n_trames : nb de trames du plan (Fall.F).
%   Sortie : speed (1 x n_trames, cm/s, signée), info (calibration, contrôles).
%   Lecture seule. 26 nov. 2026.
if nargin < 5 || isempty(longueur_ceinture_cm), longueur_ceinture_cm = 192; end
[d, si] = abfload(fichier_abf);           % si en µs
fs = 1e6 / si;
seuil = 2.5;

% trames du plan
tr = find(diff(d(:, 1) > seuil) == 1) + 1;
tr_plan = tr(plan + 1 : n_plans : end);
info.n_tops_trames = numel(tr);
info.n_trames_plan_abf = numel(tr_plan);
if numel(tr_plan) < n_trames
    warning('vitesse_abf:trames', '%d trames dans l''ABF pour ce plan, %d attendues', numel(tr_plan), n_trames);
end

% encodeur en quadrature : sens = niveau de B au front montant de A
A = d(:, 2) > seuil; B = d(:, 3) > seuil;
fa = find(diff(A) == 1) + 1;
pas = ones(numel(fa), 1); pas(B(fa)) = -1;
pos = zeros(size(A, 1), 1); pos(fa) = pas; pos = cumsum(pos);    % pas nets cumulés
if mean(pas) < 0, pos = -pos; pas = -pas; end                    % sens majoritaire = avant

% calibration par les tops tour
lap = find(diff(d(:, 4) > seuil) == 1) + 1;
info.n_tours = numel(lap);
if numel(lap) >= 3
    pas_tour = diff(pos(lap));
    info.pas_par_tour = median(pas_tour);
    info.cv_pas_par_tour = std(pas_tour) / mean(pas_tour);
    cm_par_pas = longueur_ceinture_cm / info.pas_par_tour;
else
    info.pas_par_tour = NaN; info.cv_pas_par_tour = NaN;
    cm_par_pas = NaN;
end
info.cm_par_pas = cm_par_pas;

% vitesse par trame : déplacement entre trames consécutives du plan
n = min(n_trames, numel(tr_plan));
t = tr_plan(1:n);
dx = [0; diff(pos(t))] * cm_par_pas;
dt = [median(diff(t)); diff(t)] / fs;
speed = nan(1, n_trames);
speed(1:n) = dx ./ dt;
info.fs_imagerie = fs / median(diff(t));
info.fraction_pas_arriere = mean(pas < 0);
end
