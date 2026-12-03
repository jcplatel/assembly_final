function Fneu = neuropile_suite2p(path, F)
%NEUROPILE_SUITE2P  Neuropile suite2p (Fall.Fneu) des cellules de F, dans
%   l'ordre de F (28 nov. 2026, demandé par l'utilisateur). F = data_recording.F
%   (cellules x images). Lecture seule de Fall.mat. Si F n'est pas
%   Fall.F(iscell) dans l'ordre, les lignes sont appariées par corrélation
%   (r > 0,999 exigé, sinon erreur).
S = load(fullfile(path, 'Fall.mat'), 'F', 'Fneu', 'iscell');
F = double(F);
ic = find(S.iscell(:, 1) == 1);
if ~(isequal(size(F), [numel(ic), size(S.F, 2)]) && max(abs(F(:) - reshape(double(S.F(ic, :)), [], 1))) < 1e-3)
    assert(size(F, 2) == size(S.F, 2), 'neuropile_suite2p : F et Fall.F n''ont pas le même nombre d''images');
    R = corr(F', double(S.F)');
    [rmax, ic] = max(R, [], 2);
    assert(min(rmax) > 0.999 && numel(unique(ic)) == numel(ic), ...
        'neuropile_suite2p : F et Fall.F non appariables (r min %.4f)', min(rmax));
    fprintf('Neuropile : appariement F -> Fall par corrélation (r min %.5f)\n', min(rmax));
end
Fneu = double(S.Fneu(ic, :));
end
