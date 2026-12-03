%% LANCER_CONTROLE_INVERSE_A108 (30 nov. 2026, demandé par l'utilisateur)
%  Contrôle « trace inversée » de CASCADE sur les sessions CA1 sans indice
%  de l'analyse de référence A108 (resultats_cascade75_mpd6), même DFF0
%  (pretraitement.mat), même modèle (GC8 10 Hz 75 ms), au repos (WinRest).
%  Animaux exclus : 444112, 444118 (hétérozygotes), 444113 (exclu d'A108).
%  Rien n'est écrit dans les données brutes : caches dans
%  nocues\controle_trace_inversee\<session>\{reel,inverse}.
addpath(fileparts(mfilename('fullpath')));
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '1_fonctionnel'));
d1 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
sortie = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\controle_trace_inversee';
modele = 'GC8_EXC_10Hz_smoothing75ms_high_noise';
exclus = {'444112', '444118', '444113'};
L = dir(d1); L = L([L.isdir] & ~startsWith({L.name}, '.'));
L = L(arrayfun(@(x) isfile(fullfile(d1, x.name, 'pretraitement.mat')), L));
L = L(~startsWith({L.name}, exclus));
fprintf('%d sessions\n', numel(L));
for s = 1:numel(L)
    f = fullfile(sortie, L(s).name, 'cellules.csv');
    if isfile(f), continue; end
    t = tic;
    P = load(fullfile(d1, L(s).name, 'pretraitement.mat'), 'DFF0', 'WinRest', 'sampling_rate');
    R = controle_trace_inversee(double(P.DFF0), P.WinRest, P.sampling_rate, modele, [], fullfile(sortie, L(s).name));
    R.session = repmat(string(L(s).name), height(R), 1);
    writetable(R, f);
    fprintf('%d/%d %s : %d cellules, %.1f min\n', s, numel(L), L(s).name, height(R), toc(t) / 60);
end
