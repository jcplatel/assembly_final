%% LANCER_CONTROLE_INVERSE_LEO (30 nov. 2026, demandé par l'utilisateur)
%  Contrôle « trace inversée » de CASCADE sur les données de Léo
%  (D:\leo\08-04-2026, iscell, F brut, F0 percentile 10 glissant comme le
%  pipeline, toutes les images = repos). Modèles 7,5 Hz (rééchantillonnage à 7,5 Hz).
%  Sortie : <dossier>\comparaison_cascade_findpeaks\controle_inverse\<modele>\cellules.csv
addpath(fileparts(mfilename('fullpath')));
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '1_fonctionnel'));
if ~exist('modeles', 'var')
    modeles = {'GC8m_EXC_7.5Hz_smoothing100ms_high_noise', 'GC8m_EXC_7.5Hz_smoothing200ms_high_noise'};
end
dossier = 'D:\leo\08-04-2026';
S = load(fullfile(dossier, 'Fall.mat'), 'F', 'iscell', 'ops');
fs = double(S.ops.fs);
garde = find(S.iscell(:, 1) == 1);
DFF0 = baseline_calculation_glissante2(double(S.F(garde, :)), [], fs);
T = size(DFF0, 2);
for m = 1:numel(modeles)
    d = fullfile(dossier, 'comparaison_cascade_findpeaks', 'controle_inverse', modeles{m});
    t = tic;
    R = controle_trace_inversee(DFF0, 1:T, fs, modeles{m}, 7.5, d);
    R.roi_suite2p = garde - 1;
    writetable(R, fullfile(d, 'cellules.csv'));
    fprintf('%s : %.1f min\n', modeles{m}, toc(t) / 60);
end
