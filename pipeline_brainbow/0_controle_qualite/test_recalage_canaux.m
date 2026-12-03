function [T, I] = test_recalage_canaux(d)
%TEST_RECALAGE_CANAUX  Compare trois recalages des images Brainbow sur le
%   GCaMP (rien n'est écrit dans le dossier de la session) :
%     translation  actuel (image_alignment_multimodal)
%     affine       rouge 1040 -> calcium affine (départ = translation) ;
%                  vert -> calcium affine (le vert contient la fuite du GCaMP) ;
%                  rouge 890 -> rouge 1040 recalé affine, appliqué au bleu
%     non_lineaire affine, puis rouge 890 -> rouge 1040 recalé par
%                  imregdemons (même fluorophore), champ appliqué au bleu ;
%                  vert -> calcium par imregdemons après l'affine
%   Mesures : cq_ajustement_brainbow (images en mémoire) et contraste
%   « dans les masques / hors masques » de chaque canal. 26 nov. 2026.
d = [regexprep(d, '[\\/]+$', '') filesep];
[red, red890, green, blue, calcium] = brainbow_image_read(d);
In = brainbow_image_processing(d, red, red890, green, blue, calcium);
[ar, ag, ab, ~, ar890] = image_alignment_multimodal(In);
ref = imref2d(size(In.calcium));
[opt, met] = imregconfig('multimodal');
opt.InitialRadius = opt.InitialRadius / 5; opt.MaximumIterations = 300;

% affine
t0 = imregtform(In.red1040, In.calcium, 'translation', opt, met);
tR = imregtform(In.red1040, In.calcium, 'affine', opt, met, 'InitialTransformation', t0);
rA = imwarp(In.red1040, tR, 'OutputView', ref);
tG = imregtform(In.green, In.calcium, 'affine', opt, met, 'InitialTransformation', t0);
gA = imwarp(In.green, tG, 'OutputView', ref);
t8 = imregtform(In.red890, rA, 'translation', opt, met);
t8 = imregtform(In.red890, rA, 'affine', opt, met, 'InitialTransformation', t8);
r8A = imwarp(In.red890, t8, 'OutputView', ref); bA = imwarp(In.blue, t8, 'OutputView', ref);

% non linéaire (après l'affine)
nz = @(x) (x - prctile(x(:), 1)) / max(prctile(x(:), 99.5) - prctile(x(:), 1), eps);
[D8, ~] = imregdemons(nz(r8A), nz(rA), [200 100 50], 'AccumulatedFieldSmoothing', 3, 'DisplayWaitbar', false);
bN = imwarp(bA, D8);
[DG, ~] = imregdemons(nz(gA), nz(In.calcium), [200 100 50], 'AccumulatedFieldSmoothing', 3, 'DisplayWaitbar', false);
gN = imwarp(gA, DG);

I = struct('translation', {{ar, ag, ab}}, 'affine', {{rA, gA, bA}}, 'non_lineaire', {{rA, gN, bN}});
[stat, est] = charger_masques(d); sz = size(ar); M = false(sz);
for m = find(est(:, 1) == 1)'
    if iscell(stat), st = stat{m}; else, st = stat(m); end
    x = double(st.xpix(:)) + 1; y = double(st.ypix(:)) + 1;
    ok = x >= 1 & x <= sz(2) & y >= 1 & y <= sz(1); M(sub2ind(sz, y(ok), x(ok))) = true;
end
v = fieldnames(I); T = table();
for k = 1:numel(v)
    J = I.(v{k}); a = cq_ajustement_brainbow(d, J);
    c = cellfun(@(x) mean(x(M)) / mean(x(~M)), J);
    T = [T; table(string(v{k}), round(c(1), 3), round(c(2), 3), round(c(3), 3), round(a.pct_colle, 1), ...
        round(a.decal_med_px, 2), round(a.recouvr_med, 2), round(a.homog_med, 2), ...
        'VariableNames', {'recalage', 'contraste_R', 'contraste_V', 'contraste_B', 'pct_colle', 'decal_px', 'recouvr', 'homog'})]; %#ok<AGROW>
end
fprintf('corr rouge890 / rouge1040 : translation %.3f, affine %.3f\n', corr2(ar890, ar), corr2(r8A, rA));
disp(T)
end
