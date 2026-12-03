function T = inspecter_recalage_suite2p(fichier_csv)
%INSPECTER_RECALAGE_SUITE2P  Réglages et résultats du recalage suite2p par
%   session (ops : do_registration, nonrigid, maxregshift, Ly/Lx,
%   yrange/xrange, décalages xoff/yoff) et cellules (iscell) dont le masque
%   touche la bande de bord correspondant au décalage maximal.
%   3 déc. 2026, demandé par l'utilisateur. Lecture seule.
r = 'E:\Data\Aurelie\analysis\Final\assembly\nocues';
f_table = fullfile(r, 'resultats_v4_calibre', 'sessions_v4_calibre.xlsx');
q = detectImportOptions(f_table);
q = setvartype(q, intersect({'id_animal', 'id_champ', 'id_session', 'id_condition', 'fichier_data', ...
    'dossier_suite2p', 'fichier_colorcell'}, q.VariableNames), 'char');
S = readtable(f_table, q); S = S(S.inclure == 1, :);
T = table();
for i = 1:height(S)
    nom = [S.id_animal{i} '_' S.id_session{i} '_' S.id_champ{i} '_' S.id_condition{i}];
    if ~isfile(fullfile(r, 'resultats_cascade75_mpd6', nom, 'pretraitement.mat')), continue; end
    d = S.dossier_suite2p{i}; if ~any(d(end) == '\/'), d = [d filesep]; end
    X = lire_suite2p(d, {'ops', 'stat', 'iscell'}); o = X.ops;
    v = @(f) lire(o, f);
    xo = v('xoff'); yo = v('yoff');
    if isempty(xo), xo = 0; yo = 0; end
    mx = max(abs(double(xo(:)))); my = max(abs(double(yo(:))));
    Ly = double(v('Ly')); Lx = double(v('Lx'));
    yr = v('yrange'); xr = v('xrange');
    % cellules gardées dont un pixel est à moins de (décalage max) du bord
    ic = find(X.iscell(:, 1) == 1);
    n_bord = 0; n_bord5 = 0;
    for c = ic(:)'
        st = X.stat{c};
        yp = double(st.ypix(:)); xp = double(st.xpix(:));      % indices 0-based suite2p
        dmin_y = min([yp; Ly - 1 - yp]); dmin_x = min([xp; Lx - 1 - xp]);
        if min(yp) < my || max(yp) > Ly - 1 - my || min(xp) < mx || max(xp) > Lx - 1 - mx
            n_bord = n_bord + 1;
        end
        if min(dmin_y, dmin_x) < 5, n_bord5 = n_bord5 + 1; end
    end
    T = [T; table(string(erase(nom, '_sans_indice')), double(v('do_registration')), double(v('nonrigid')), ...
        double(v('maxregshift')), Ly, Lx, string(mat2str(double(yr))), string(mat2str(double(xr))), ...
        mx, my, numel(ic), n_bord, n_bord5, ...
        'VariableNames', {'session', 'do_registration', 'nonrigid', 'maxregshift', 'Ly', 'Lx', 'yrange', ...
        'xrange', 'xoff_max', 'yoff_max', 'n_iscell', 'iscell_dans_bande_decalage', 'iscell_a_moins_5px'})]; %#ok<AGROW>
end
writetable(T, fichier_csv);
end

function x = lire(o, f)
if isfield(o, f), x = o.(f); else, x = NaN; end
if iscell(x), x = x{1}; end
end
