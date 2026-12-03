function src = dossier_npy_suite2p(path)
%DOSSIER_NPY_SUITE2P  Dossier contenant les .npy suite2p (F, iscell, stat,
%   ops) pour path : path lui-même, sinon le dossier écrit dans
%   <path>\source_suite2p.txt ; '' si aucun. 26 nov. 2026.
src = '';
cands = {path};
fs = fullfile(path, 'source_suite2p.txt');
if isfile(fs), cands{end+1} = strtrim(fileread(fs)); end
for k = 1:numel(cands)
    if all(cellfun(@(x) isfile(fullfile(cands{k}, x)), {'F.npy', 'iscell.npy', 'stat.npy', 'ops.npy'}))
        src = cands{k};
        return
    end
end
end
