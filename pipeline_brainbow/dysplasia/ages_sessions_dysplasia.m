function T = ages_sessions_dysplasia(sortie)
%AGES_SESSIONS_DYSPLASIA  (3 déc. 2026) Sessions de resume_sessions.csv avec
%   leur âge (jours) = date d'enregistrement - date de naissance de la portée
%   (lignée), lue dans \\Crepel-7960\d\Imaging\{FCD,SHAM}\animal_date_list.mat
%   (col. 2 = lignée, col. 7 = naissance dd/MM/yyyy).
%   Date : dossier date (10 premiers caractères) ; si elle diffère de > 30 j
%   de la date du nom de TSeries (ex. 23-06-2029), la date TSeries est prise.
%   Ajoute T.age, T.date_utilisee, T.cle_animal (lignée_animal), T.dossier ;
%   écrit age\ages_sessions.csv.
if nargin < 1 || isempty(sortie), sortie = 'E:\Data\project dysplasia\analysis\cascade'; end
T = readtable(fullfile(sortie, 'resume_sessions.csv'), 'Delimiter', ';', 'TextType', 'string');
T.animal = string(T.animal);
nais = containers.Map();
for g = ["FCD", "SHAM"]
    S = load(fullfile('\\Crepel-7960\d\Imaging', g, 'animal_date_list.mat'), 'existing_data');
    E = S.existing_data;
    for k = 1:size(E, 1)
        b = E{k, 7};
        if (ischar(b) || isstring(b)) && strlength(string(b)) >= 8 && ~isKey(nais, lower(char(E{k, 2})))
            nais(lower(char(E{k, 2}))) = datetime(char(b), 'InputFormat', 'dd/MM/yyyy');
        end
    end
end
n = height(T); T.age = nan(n, 1); T.date_utilisee = NaT(n, 1);
for s = 1:n
    d = datetime(extractBefore(T.date(s) + "          ", 11), 'InputFormat', 'dd-MM-yyyy');
    tk = regexp(T.tseries(s), 'TSeries-(\d{8})', 'tokens', 'once');
    if ~isempty(tk)
        dt = datetime(tk{1}, 'InputFormat', 'MMddyyyy');
        if abs(days(d - dt)) > 30, d = dt; end
    end
    T.date_utilisee(s) = d;
    l = lower(char(T.lignee(s)));
    if isKey(nais, l), T.age(s) = days(d - nais(l)); end
end
T.cle_animal = T.lignee + "_" + T.animal;
T.dossier = fullfile(sortie, T.groupe + "_" + T.lignee + "_" + T.animal + "_" + T.date + "_" + T.tseries);
dage = fullfile(sortie, 'age'); if ~isfolder(dage), mkdir(dage); end
writetable(T(:, {'groupe', 'lignee', 'animal', 'date', 'tseries', 'date_utilisee', 'age', 'fs', 'n_iscell'}), ...
    fullfile(dage, 'ages_sessions.csv'), 'Delimiter', ';');
if any(isnan(T.age)), warning('%d sessions sans âge (lignée sans date de naissance)', sum(isnan(T.age))); end
end
