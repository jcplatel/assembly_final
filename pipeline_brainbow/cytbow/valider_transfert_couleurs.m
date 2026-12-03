function V = valider_transfert_couleurs(animaux, n_coeurs)
%VALIDER_TRANSFERT_COULEURS  Test de transferer_couleurs sur des sessions
%   déjà colorées : les couleurs d'une session (cible) sont refaites avec
%   le Brainbow d'une autre session colorée du même animal (référence), puis
%   comparées à ses couleurs d'origine (colorcell_MaxwellAuto.mat).
%   Paires : même plan (test), et plan différent le même jour (témoin
%   négatif, pour calibrer corr_champ). Rien n'est écrit dans les données :
%   sorties dans ...\assembly\cytbow\couleurs_validation\.
%   V -> D:\claude\brainbow project\reports\validation_transfert_couleurs.csv
%   30 nov. 2026.
if nargin < 1 || isempty(animaux), animaux = {'443669', '444113', '444119', '411598', '411582'}; end
if nargin < 2 || isempty(n_coeurs), n_coeurs = 10; end
ici = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(ici)));
addpath(fullfile(fileparts(fileparts(ici)), 'color_maxwellV2'));
racine_sortie = 'E:\Data\Aurelie\analysis\Final\assembly\cytbow\couleurs_validation';
C = sessions_colorees(animaux);
% paires : pour chaque animal et plan, chaque session cible avec la référence
% la plus proche en date dont le red.tif diffère ; témoin : autre plan, même jour
P = table();
for a = unique(C.animal)'
    for pl = unique(C.plan(strcmp(C.animal, a{1})))'
        k = find(strcmp(C.animal, a{1}) & strcmp(C.plan, pl{1}));
        for i = k'
            j = setdiff(k, i);
            j = j(~strcmp(C.md5_red(j), C.md5_red{i}));
            if isempty(j), continue, end
            [~, m] = min(abs(datenum(C.date(j), 'yymmdd') - datenum(C.date{i}, 'yymmdd')));
            P = [P; table(a, C.dossier(i), C.dossier(j(m)), {'meme_plan'}, ...
                'VariableNames', {'animal', 'cible', 'reference', 'type'})]; %#ok<AGROW>
        end
        autre = find(strcmp(C.animal, a{1}) & ~strcmp(C.plan, pl{1}) & strcmp(C.date, C.date{k(1)}));
        if ~isempty(autre)
            P = [P; table(a, C.dossier(k(1)), C.dossier(autre(1)), {'autre_plan'}, ...
                'VariableNames', {'animal', 'cible', 'reference', 'type'})]; %#ok<AGROW>
        end
    end
end
fprintf('%d paires (%d même plan, %d témoins)\n', height(P), sum(strcmp(P.type, 'meme_plan')), sum(strcmp(P.type, 'autre_plan')));
n = height(P);
[~, nc] = cellfun(@fileparts, P.cible, 'UniformOutput', false);
[~, nr] = cellfun(@fileparts, P.reference, 'UniformOutput', false);
sortie = fullfile(racine_sortie, strcat(P.animal, '_', nc, '__ref_', nr));
p = gcp('nocreate');
if isempty(p), parpool('Processes', n_coeurs); end
corr_champ = nan(n, 1); corr_ca = nan(n, 1); pct_col = nan(n, 1); accord = nan(n, 1); hasard = nan(n, 1);
n_comp = nan(n, 1); erreur = repmat({''}, n, 1);
cib = P.cible; ref = P.reference;
parfor i = 1:n
    try
        I = transferer_couleurs(cib{i}, ref{i}, sortie{i});
        corr_champ(i) = I.corr_champ; corr_ca(i) = I.corr_calcium_apres; pct_col(i) = I.pct_colorees;
        S = load(fullfile(cib{i}, 'colorcell_MaxwellAuto.mat'), 'colorcell'); c0 = S.colorcell(:); c1 = I.colorcell;
        if numel(c0) ~= numel(c1), error('%d cellules d''origine, %d transférées', numel(c0), numel(c1)); end
        ok = c0 <= 6 & c1 <= 6;
        n_comp(i) = sum(ok);
        accord(i) = 100 * mean(c0(ok) == c1(ok));
        p0 = histcounts(c0(ok), 0.5:1:6.5) / sum(ok); p1 = histcounts(c1(ok), 0.5:1:6.5) / sum(ok);
        hasard(i) = 100 * sum(p0 .* p1);
    catch e
        erreur{i} = e.message;
    end
end
V = [P, table(round(corr_champ, 3), round(corr_ca, 3), round(pct_col), n_comp, round(accord), round(hasard), erreur, ...
    'VariableNames', {'corr_champ', 'corr_calcium_apres', 'pct_colorees', 'n_comparees', 'accord_pct', 'hasard_pct', 'erreur'})];
writetable(V, 'D:\claude\brainbow project\reports\validation_transfert_couleurs.csv');
end


function C = sessions_colorees(animaux)
% sessions de E:\Data\Aurelie\data\*\<animal>\<aammjj>_planeN avec couleurs et Brainbow
C = table();
for a = animaux(:)'
    l = dir(fullfile('E:\Data\Aurelie\data', '*', a{1}, '*_plane*'));
    l = l([l.isdir] & ~cellfun(@isempty, regexp({l.name}, '^\d{6}_plane\d$', 'once')));
    for k = 1:numel(l)
        d = fullfile(l(k).folder, l(k).name);
        if ~all(cellfun(@(f) isfile(fullfile(d, f)), {'colorcell_MaxwellAuto.mat', 'red.tif', 'green.tif', ...
                'blue.tif', 'red890.tif', 'calcium.tif', 'Fall.mat'})), continue, end
        t = strsplit(l(k).name, '_');
        C = [C; table(a, t(1), t(2), {d}, {md5_fichier(fullfile(d, 'red.tif'))}, ...
            'VariableNames', {'animal', 'date', 'plan', 'dossier', 'md5_red'})]; %#ok<AGROW>
    end
end
end

function h = md5_fichier(f)
md = java.security.MessageDigest.getInstance('MD5');
fid = fopen(f, 'r'); b = fread(fid, inf, '*uint8'); fclose(fid);
h = sprintf('%02x', typecast(md.digest(b), 'uint8'));
end
