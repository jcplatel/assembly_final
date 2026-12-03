function A = lire_npy(f)
%LIRE_NPY  (2 déc. 2026) Lit un .npy numérique simple (pas de pickle) :
%   dtype <f4, <f8, <i4, <i8, |b1, |u1 ; ordre C ou Fortran.
fid = fopen(f, 'r', 'l'); if fid < 0, error('lire_npy : %s introuvable', f); end
c = onCleanup(@() fclose(fid));
magic = fread(fid, 6, 'uint8=>char')';
if ~strcmp(magic(2:end), 'NUMPY'), error('lire_npy : %s n''est pas un .npy', f); end
v = fread(fid, 2, 'uint8');
if v(1) == 1, n = fread(fid, 1, 'uint16'); else, n = fread(fid, 1, 'uint32'); end
h = fread(fid, n, 'uint8=>char')';
d = regexp(h, '''descr''\s*:\s*''([^'']+)''', 'tokens', 'once'); d = d{1};
fo = ~isempty(regexp(h, '''fortran_order''\s*:\s*True', 'once'));
s = regexp(h, '''shape''\s*:\s*\(([^)]*)\)', 'tokens', 'once');
s = str2double(strsplit(strtrim(s{1}), ',')); s = s(~isnan(s));
if isempty(s), s = 1; end
types = {'<f4', 'single'; '<f8', 'double'; '<i4', 'int32'; '<i8', 'int64'; '|b1', 'uint8'; '|u1', 'uint8'};
k = find(strcmp(types(:, 1), d), 1);
if isempty(k), error('lire_npy : dtype %s non géré (%s)', d, f); end
A = fread(fid, prod(s), ['*' types{k, 2}]);
if numel(A) ~= prod(s), error('lire_npy : fichier tronqué (%s)', f); end
if numel(s) == 1
    A = A(:);
elseif fo
    A = reshape(A, s);
else
    A = permute(reshape(A, fliplr(s)), numel(s):-1:1);
end
end
