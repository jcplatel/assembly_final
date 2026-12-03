function T = verifier_suite2p_recale(dossier_nouveau, sessions_anciennes)
%VERIFIER_SUITE2P_RECALE  Contrôle d'un suite2p refait avec recalage
%   (3 déc. 2026) : pour chaque plan du nouveau dossier, images, ROI, iscell,
%   décalages, rognage (yrange/xrange), cellules iscell à < 5 px et < 15 px
%   du bord ; corrélation de sa meanImg avec celle de chaque ancien plan
%   (sessions_anciennes : dossiers des anciens suite2p) pour apparier les plans.
T = table();
for p = 0:9
    d = fullfile(dossier_nouveau, sprintf('plane%d', p));
    if ~isfolder(d), break; end
    S = load(fullfile(d, 'Fall.mat'), 'ops', 'iscell', 'stat');
    o = S.ops; ic = find(S.iscell(:, 1) == 1);
    Ly = double(o.Ly); Lx = double(o.Lx);
    db = zeros(numel(ic), 1);
    for k = 1:numel(ic)
        st = S.stat{ic(k)}; yp = double(st.ypix(:)); xp = double(st.xpix(:));
        db(k) = min([yp; Ly - 1 - yp; xp; Lx - 1 - xp]);
    end
    r = nan(1, numel(sessions_anciennes));
    for a = 1:numel(sessions_anciennes)
        A = load(fullfile(sessions_anciennes{a}, 'Fall.mat'), 'ops');
        m1 = double(o.meanImg); m2 = double(A.ops.meanImg);
        X = fft2(m1 - mean(m1(:))) .* conj(fft2(m2 - mean(m2(:))));
        c = real(ifft2(X ./ max(abs(X), eps)));
        [~, kk] = max(c(:)); [iy, ix] = ind2sub(size(c), kk);
        s = circshift(m2, [iy - 1, ix - 1]);
        r(a) = corr(s(:), m1(:));
    end
    bf = 0; if isfield(o, 'badframes'), bf = sum(o.badframes(:)); end
    T = [T; table(p, double(o.nframes), numel(S.stat), numel(ic), max(abs(double(o.yoff(:)))), max(abs(double(o.xoff(:)))), ...
        string(mat2str(double(o.yrange))), string(mat2str(double(o.xrange))), bf, sum(db < 5), sum(db < 15), string(mat2str(r, 3)), ...
        'VariableNames', {'plan', 'images', 'roi', 'iscell', 'yoff_max', 'xoff_max', 'yrange', 'xrange', 'badframes_s2p', ...
        'iscell_bord_5px', 'iscell_bord_15px', 'r_meanImg_anciens'})]; %#ok<AGROW>
end
end
