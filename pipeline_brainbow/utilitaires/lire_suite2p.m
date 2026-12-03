function S = lire_suite2p(path, noms)
%LIRE_SUITE2P  Variables suite2p (F, iscell, stat, ops) d'un dossier.
%   S = lire_suite2p(path, {'stat', 'iscell'})
%   Ordre : 1) <path>\Fall.mat ; 2) .npy de <path> ; 3) .npy du dossier
%   écrit dans <path>\source_suite2p.txt (dossier source en lecture seule,
%   ex. NAS). Les .npy sont lus par Python (lire_npy_suite2p.py, Anaconda) :
%   stat est une cellule de structures et ops une structure réduite (corrXY,
%   Ly, Lx, xrange, yrange, meanImg, ...), comme dans Fall.mat.
%   Erreur si aucune source. Voir aussi suite2p_dispo. 26 nov. 2026.
noms = cellstr(noms);
fall = fullfile(path, 'Fall.mat');
if isfile(fall)
    S = load(fall, noms{:});
    return
end
src = dossier_npy_suite2p(path);
fs = fullfile(path, 'source_suite2p.txt');           % 30 nov. : la source peut aussi n'avoir qu'un Fall.mat
if isempty(src) && isfile(fs) && isfile(fullfile(strtrim(fileread(fs)), 'Fall.mat'))
    S = load(fullfile(strtrim(fileread(fs)), 'Fall.mat'), noms{:});
    return
end
if isempty(src)
    error('lire_suite2p:absent', 'Ni Fall.mat ni .npy suite2p pour %s', path);
end
tmp = [tempname '.mat'];
nettoyage = onCleanup(@() supprimer_si(tmp));
py_exe = 'C:\ProgramData\Anaconda3\python.exe';
py_lib = 'C:\ProgramData\Anaconda3\Library\bin';
script = fullfile(fileparts(mfilename('fullpath')), 'lire_npy_suite2p.py');
cmd = sprintf('set "PATH=%s;%%PATH%%" && "%s" "%s" "%s" "%s" %s', py_lib, py_exe, script, ...
    regexprep(src, '[\\/]+$', ''), tmp, strjoin(noms, ' '));
[st, msg] = system(cmd);
if st ~= 0 || ~isfile(tmp)
    error('lire_suite2p:python', 'Lecture des .npy de %s impossible (%d) : %s', src, st, strtrim(msg));
end
S = load(tmp, noms{:});
end

function supprimer_si(f)
if isfile(f), delete(f); end
end
