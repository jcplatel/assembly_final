function T = trouver_dossiers_suite2p(racine, entrees, profondeur_max)
%TROUVER_DOSSIERS_SUITE2P  (2 déc. 2026, demandé par l'utilisateur)
%   Trouve les dossiers suite2p* (suite2p, suite2p_new, ...) sous chaque
%   entrée (chemin relatif à racine : date, TSeries ou sous-dossier
%   « before »). Ne descend pas dans un dossier suite2p trouvé.
%   Une entrée introuvable est réessayée sans espaces autour des « \ ».
%   T : une ligne par dossier suite2p : entree, tseries, suite2p (chemin
%   complet), relatif (chemin relatif à racine), a_combined, n_fall,
%   go_sans_tif (taille sans .tif/.tiff/.bin), statut.
%   Exemple :
%     T = trouver_dossiers_suite2p('\\Crepel-7960\d\Imaging\FCD', liste);
if nargin < 3 || isempty(profondeur_max), profondeur_max = 4; end
lignes = {};
for k = 1:numel(entrees)
    e = strtrim(entrees{k});
    d = fullfile(racine, e);
    if ~isfolder(d)
        e2 = regexprep(e, '\s*\\\s*', '\\');
        if isfolder(fullfile(racine, e2)), d = fullfile(racine, e2); else
            lignes(end + 1, :) = {e, '', '', '', false, 0, 0, 0, 'entrée introuvable'}; %#ok<AGROW>
            continue
        end
    end
    trouves = chercher(d, profondeur_max);
    if isempty(trouves)
        lignes(end + 1, :) = {e, '', '', '', false, 0, 0, 0, 'aucun dossier suite2p'}; %#ok<AGROW>
        continue
    end
    for j = 1:numel(trouves)
        s = trouves{j};
        [ts, ~] = fileparts(s); [~, ts] = fileparts(ts);
        f = dir(fullfile(s, '**', '*'));
        f = f(~[f.isdir]);
        [~, ~, ext] = cellfun(@fileparts, {f.name}, 'UniformOutput', false);
        img = ismember(lower(ext), {'.tif', '.tiff', '.bin'});
        lignes(end + 1, :) = {e, ts, s, strrep(s, [racine filesep], ''), ...
            isfolder(fullfile(s, 'combined')), sum(strcmp({f.name}, 'Fall.mat')), ...
            sum(startsWith({f.name}, 'results_') & endsWith({f.name}, '.mat')), ...
            sum([f(~img).bytes]) / 1e9, 'ok'}; %#ok<AGROW>
    end
end
T = cell2table(lignes, 'VariableNames', {'entree', 'tseries', 'suite2p', 'relatif', ...
    'a_combined', 'n_fall', 'n_results', 'go_sans_tif', 'statut'});
end

function L = chercher(d, prof)
L = {};
if prof < 0, return; end
s = dir(d);
s = s([s.isdir] & ~ismember({s.name}, {'.', '..'}));
for i = 1:numel(s)
    p = fullfile(d, s(i).name);
    if startsWith(lower(s(i).name), 'suite2p')
        L{end + 1} = p; %#ok<AGROW>
    else
        L = [L, chercher(p, prof - 1)]; %#ok<AGROW>
    end
end
end
