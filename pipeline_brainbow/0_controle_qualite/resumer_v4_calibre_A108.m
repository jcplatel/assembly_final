function T = resumer_v4_calibre_A108(fichier_csv)
%RESUMER_V4_CALIBRE_A108  Compare toutes les sessions de resultats_v4_calibre
%   à A108 (comparer_v4_calibre_A108 sur chaque session ayant des
%   assemblées dans les deux analyses) et écrit une table résumée.
%   2 déc. 2026, demandé par l'utilisateur. Lecture seule des deux analyses.
%   biaisées = assemblées testables à p_minp < 0,05 (champ_globale) ;
%   retrouvées = assemblées d'A108 dont la meilleure correspondance v4 a un
%   Jaccard >= 0,5.
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
d = fullfile(r, 'resultats_v4_calibre', 'analyses', 'consensus_K8-14');
s = dir(fullfile(r, 'resultats_v4_calibre', '*_sans_indice'));
T = table(); manque = {};
for i = 1:numel(s)
    f = @(k) fullfile(r, k, 'analyses', 'consensus_K8-14', s(i).name, 'clonal', 'stats_clonales.mat');
    if ~isfile(f('resultats_v4_calibre')) || ~isfile(f('resultats_cascade75_mpd6'))
        manque{end+1} = erase(s(i).name, '_sans_indice'); %#ok<AGROW>
        continue
    end
    try
        T = [T; comparer_v4_calibre_A108(s(i).name)]; %#ok<AGROW>
    catch e
        manque{end+1} = sprintf('%s (%s)', erase(s(i).name, '_sans_indice'), e.message); %#ok<AGROW>
    end
end
writetable(T, fichier_csv);
fprintf('sessions comparées : %d ; sans assemblées dans l''une des deux analyses : %s\n', height(T), strjoin(manque, ', '));
fprintf('médianes : img/min A108 %.1f, v4 %.1f ; faux/min v4 %.2f ; SCE A108 %.0f, v4 %.0f\n', ...
    median(T.img_min_A108), median(T.img_min_v4), median(T.faux_min_v4, 'omitnan'), median(T.SCE_A108), median(T.SCE_v4));
fprintf('totaux : assemblées A108 %d, v4 %d, A108 retrouvées %d ; biaisées A108 %d, v4 %d\n', ...
    sum(T.asm_A108), sum(T.asm_v4), sum(T.asm_A108_retrouvees_J05), sum(T.biaisees_A108), sum(T.biaisees_v4));
end
