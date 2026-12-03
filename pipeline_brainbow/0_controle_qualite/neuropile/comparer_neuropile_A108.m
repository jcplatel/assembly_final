function T = comparer_neuropile_A108(dossier_test, session)
%COMPARER_NEUROPILE_A108  Compare A108 (F brut) et le même pipeline sur
%   F - r (Fneu - Fneu0) : événements CASCADE, SCE, Race, assemblées
%   (28 nov. 2026, demandé par l'utilisateur).
if nargin < 1
    dossier_test = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6_neuropile_r50_test';
end
if nargin < 2, session = '443669_220614_plane0_sans_indice'; end
r1 = 'E:\Data\Aurelie\analysis\Final\assembly\nocues\resultats_cascade75_mpd6';
[P1, A1, K1] = charger(r1, session); [P2, A2, K2] = charger(dossier_test, session);

%% Événements CASCADE (raster après retraits)
n1 = sum(P1.Raster > 0, 2); n2 = sum(P2.Raster > 0, 2);
fprintf('Événements : A108 %d, corrigé %d (%.1f %%) ; corrélation des comptes par cellule %.3f\n', ...
    sum(n1), sum(n2), 100 * (sum(n2) / sum(n1) - 1), corr(n1, n2));
fprintf('  images avec événement communes : %.1f %% (Jaccard global)\n', ...
    100 * nnz(P1.Raster > 0 & P2.Raster > 0) / nnz(P1.Raster > 0 | P2.Raster > 0));

%% SCE : appariées à +/- 1 image
t1 = P1.TRace(:); t2 = P2.TRace(:);
D = abs(t1 - t2'); [dm, j] = min(D, [], 2); ok = dm <= 1;
fprintf('SCE : A108 %d, corrigé %d, communes (+/- 1 image) %d\n', numel(t1), numel(t2), sum(ok));
R1 = P1.Race(:, ok) > 0; R2 = P2.Race(:, j(ok)) > 0;
fprintf('  Race des SCE communes : cellules par SCE %.1f contre %.1f ; Jaccard %.3f\n', ...
    mean(sum(R1)), mean(sum(R2)), nnz(R1 & R2) / nnz(R1 | R2));

%% Assemblées : meilleur appariement (Jaccard des membres)
fprintf('K retenu : A108 %d, corrigé %d ; assemblées %d contre %d\n', K1, K2, numel(A1.assemblyortho), numel(A2.assemblyortho));
nA = numel(A1.assemblyortho); lignes = cell(nA, 5);
for a = 1:nA
    m1 = A1.assemblyortho{a};
    J = cellfun(@(m2) numel(intersect(m1, m2)) / numel(union(m1, m2)), A2.assemblyortho);
    [jb, b] = max(J);
    lignes(a, :) = {a, numel(m1), b, numel(A2.assemblyortho{b}), jb};
end
T = cell2table(lignes, 'VariableNames', {'asm_A108', 'n_membres_A108', 'asm_corrige', 'n_membres_corrige', 'jaccard'});
disp(T)
end

function [P, A, K] = charger(racine, session)
% étape 1 dans <racine>\<session>, assemblées de l'analyse consensus_K8-14
P = load(fullfile(racine, session, 'pretraitement.mat'), 'Raster', 'Race', 'TRace');
d = fullfile(racine, 'analyses', 'consensus_K8-14', session);
c = load(fullfile(d, 'choix_K.mat'), 'best_K'); K = c.best_K;
if K == 0, fa = fullfile(d, 'consensus', 'assemblees.mat'); else, fa = fullfile(racine, session, sprintf('k%d', K), 'assemblees.mat'); end
A = load(fa, 'assemblyortho');
A.assemblyortho = cellfun(@(x) double(x(:)), A.assemblyortho, 'uni', 0);
end
