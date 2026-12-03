function [speed, info] = vitesse_nwb(animal, date_aammjj, champ, n_trames, racine_nwb)
%VITESSE_NWB  Vitesse par trame (running_speed_by_frame) lue dans le NWB de
%   la session, en HDF5 direct (pas de matnwb). Cherche
%   <racine_nwb>\<animal>\P2M_<animal>_<date>_<champ>_*.nwb et garde le
%   premier dont la vitesse a n_trames trames (sinon le premier lisible,
%   coupé / complété par NaN). Même source que les data_recording d'A108.
%   info : fichier, n_trames_nwb, fs_imagerie (trames / dernier temps).
%   Lecture seule. 26 nov. 2026.
if nargin < 5 || isempty(racine_nwb)
    racine_nwb = '\\CossartLab\CossartNAS\Aurelie\data_hne\nwb_files';
end
l = dir(fullfile(racine_nwb, animal, sprintf('P2M_%s_%s_%s_*.nwb', animal, date_aammjj, champ)));
l = l(~startsWith({l.name}, '._'));
if isempty(l), error('vitesse_nwb:absent', 'pas de NWB pour %s %s %s', animal, date_aammjj, champ); end
cle_v = '/processing/behavior/BehavioralTimeSeries/running_speed_by_frame/data';
cle_t = '/processing/ophys/fluorescence_all_cells/f_raw_suite2p/timestamps';
choix = []; v = []; t = [];
for k = 1:numel(l)
    f = fullfile(l(k).folder, l(k).name);
    try
        vk = h5read(f, cle_v);
    catch
        continue
    end
    if isempty(choix) || numel(vk) == n_trames
        choix = f; v = vk;
        try, t = h5read(f, cle_t); catch, t = []; end
    end
    if numel(vk) == n_trames, break, end
end
if isempty(choix), error('vitesse_nwb:lecture', 'vitesse illisible dans les NWB de %s %s %s', animal, date_aammjj, champ); end
info.fichier = choix;
info.n_trames_nwb = numel(v);
info.fs_imagerie = NaN;
if ~isempty(t), info.fs_imagerie = numel(t) / t(end); end
speed = nan(1, n_trames);
n = min(n_trames, numel(v));
speed(1:n) = double(v(1:n));
if numel(v) ~= n_trames
    warning('vitesse_nwb:trames', '%s : %d trames dans le NWB, %d dans F', choix, numel(v), n_trames);
end
end
