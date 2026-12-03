function info = brancher_suite2p_refait(session, sous_dossier)
%BRANCHER_SUITE2P_REFAIT  Couleurs et data_recording pour un suite2p refait
%   (26 nov. 2026, demandé par l'utilisateur ; suite2p_reglageA.py).
%   session      : dossier de la session (images Brainbow, data_recording.mat)
%   sous_dossier : défaut 'suite2p_20261126\plane0' (nouveau Fall.mat)
%   Écrit dans le NOUVEAU dossier seulement (rien d'existant n'est modifié) :
%     blue/red/red890/green/calcium.tif  copiés de la session
%     colorcell_MaxwellAuto.mat, couleurs_details_Auto.mat  (colorcell_maxwellauto)
%     data_recording.mat  = ancien data_recording (vitesse, position, fréquence)
%                           avec F = F brut des nouvelles cellules (iscell = 1)
%   Ce dossier s'utilise ensuite comme dossier_suite2p de la table, avec
%   fichier_data = <dossier>\data_recording.mat et
%   fichier_colorcell = <dossier>\colorcell_MaxwellAuto.mat.
if nargin < 2 || isempty(sous_dossier), sous_dossier = fullfile('suite2p_20261126', 'plane0'); end
session = regexprep(char(session), '[\\/]+$', '');
nd = fullfile(session, sous_dossier);
info = struct('session', session, 'dossier', nd, 'n_cellules', NaN, 'n_images', NaN, 'pct_colorees', NaN, 'erreur', '');
F = load(fullfile(nd, 'Fall.mat'), 'F', 'iscell');
ic = F.iscell(:, 1) == 1;
A = load(fullfile(session, 'data_recording.mat')); r = A.data_recording;
if size(F.F, 2) ~= size(r.F, 2)
    info.erreur = sprintf('nombre d''images différent : nouveau %d, data_recording %d', size(F.F, 2), size(r.F, 2));
    warning('%s : %s', session, info.erreur); return
end
% images Brainbow
for c = {'blue.tif', 'red.tif', 'red890.tif', 'green.tif', 'calcium.tif'}
    if ~isfile(fullfile(nd, c{1})), copyfile(fullfile(session, c{1}), fullfile(nd, c{1})); end
end
% couleurs
if ~isfile(fullfile(nd, 'colorcell_MaxwellAuto.mat'))
    cc = colorcell_maxwellauto(nd, true);
else
    S = load(fullfile(nd, 'colorcell_MaxwellAuto.mat'), 'colorcell'); cc = S.colorcell;
end
% data_recording
fd = fullfile(nd, 'data_recording.mat');
if ~isfile(fd)
    r.F = double(F.F(ic, :));
    r.path = string(nd);
    % 29 nov. : réglages lus dans le dossier (le texte fixait la date et max_overlap 0,75)
    r.F_source = sprintf(['suite2p 1.1.0 refait (%s, suite2p_reglageA.py, échelle 6 px, seuil 1 ; ' ...
        'max_overlap : voir settings.npy du dossier), film MotCorr ; F brut des cellules iscell = 1 ; ' ...
        'vitesse et position copiées de %s'], sous_dossier, fullfile(session, 'data_recording.mat'));
    data_recording = r; %#ok<NASGU>
    save(fd, 'data_recording');
end
info.n_cellules = sum(ic); info.n_images = size(F.F, 2);
info.pct_colorees = 100 * mean(cc(:) >= 1 & cc(:) <= 7);
end
