function exporter_pour_ants(d, sortie)
%EXPORTER_POUR_ANTS  Écrit en float32 brut (fichier .f32 + taille dans
%   taille.txt) les images Brainbow normalisées AVANT recalage (red1040,
%   green, red890, blue), le GCaMP (calcium) et les versions recalées
%   actuelles (translation), pour tester ANTsPy. Rien n'est écrit dans d.
d = [regexprep(d, '[\/]+$', '') filesep];
if ~isfolder(sortie), mkdir(sortie); end
[red, red890, green, blue, calcium] = brainbow_image_read(d);
In = brainbow_image_processing(d, red, red890, green, blue, calcium);
[ar, ag, ab] = image_alignment_multimodal(In);
X = struct('red1040', In.red1040, 'green', In.green, 'red890', In.red890, 'blue', In.blue, ...
    'calcium', In.calcium, 'T_red', ar, 'T_green', ag, 'T_blue', ab);
for f = fieldnames(X)'
    x = single(X.(f{1}));
    fid = fopen(fullfile(sortie, [f{1} '.f32']), 'w'); fwrite(fid, x', 'float32'); fclose(fid);   % ligne par ligne
end
writematrix(size(In.calcium), fullfile(sortie, 'taille.txt'));
end
