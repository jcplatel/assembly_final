function T = comparer_A108_suite2pA(sessions)
%COMPARER_A108_SUITE2PA  A108 (resultats_cascade75_mpd6, consensus_K8-14)
%   contre la même analyse sur suite2p refait (…_suite2pA). Par session :
%   cellules, seuil et nombre de SCE, K (4-14) avec au moins une assemblée
%   v1, assemblées de consensus (nombre, tailles). 26 nov. 2026.
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\';
D = {[r 'resultats_cascade75_mpd6'], [r 'resultats_cascade75_mpd6_suite2pA']};
V = {'A108', 'suite2pA'};
T = table();
for s = 1:numel(sessions)
    for v = 1:2
        d = fullfile(D{v}, sessions{s});
        L = table(string(sessions{s}), string(V{v}), NaN, NaN, NaN, NaN, NaN, "", ...
            'VariableNames', {'session', 'version', 'n_cell', 'seuil_SCE', 'n_SCE', 'n_K_avec_asm', 'n_asm_consensus', 'tailles'});
        f = fullfile(d, 'pretraitement.mat');
        if isfile(f)
            P = load(f, 'Raster', 'TRace', 'opts');
            L.n_cell = size(P.Raster, 1); L.n_SCE = numel(P.TRace);
            if isfield(P.opts, 'sce_n_cells_threshold_calcule'), L.seuil_SCE = P.opts.sce_n_cells_threshold_calcule; end
            nk = 0;
            for K = 4:14
                fa = fullfile(d, sprintf('k%d', K), 'assemblees.mat');
                if isfile(fa)
                    A = load(fa, 'assemblyortho');
                    if isfield(A, 'assemblyortho') && ~isempty(A.assemblyortho), nk = nk + 1; end
                end
            end
            L.n_K_avec_asm = nk;
        end
        fc = fullfile(D{v}, 'analyses', 'consensus_K8-14', sessions{s}, 'consensus', 'assemblees.mat');
        if isfile(fc)
            C = load(fc); f1 = fieldnames(C);
            a = C.(f1{find(cellfun(@(x) iscell(C.(x)), f1), 1)});
            L.n_asm_consensus = numel(a);
            L.tailles = string(strjoin(arrayfun(@(i) sprintf('%d', numel(a{i})), 1:numel(a), 'UniformOutput', false), ' '));
        else
            L.n_asm_consensus = 0;
        end
        T = [T; L]; %#ok<AGROW>
    end
end
T.session = erase(T.session, "_sans_indice");
disp(T)
writetable(T, fullfile(D{2}, 'comparaison_A108.csv'));
end
