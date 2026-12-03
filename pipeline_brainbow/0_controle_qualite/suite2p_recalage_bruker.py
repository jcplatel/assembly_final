"""Refait suite2p (version 1.1, environnement conda suite2pnew) AVEC recalage sur
le film d'origine Bruker (TSeries, un .ome.tif par image, plans entrelacés),
réglage A des animaux 2022-2023 (échelle 6 px, seuil 1, max_overlap 0,75).
3 déc. 2026, demandé par l'utilisateur (443669 220614 : le film NWB, déjà
recalé en amont, a fait garder à l'ancien suite2p des cellules de bord qui
sortent du champ quand le tissu bouge ; le recalage de suite2p mesure les
décalages et rogne le champ en conséquence).

    python suite2p_recalage_bruker.py <dossier_TSeries> <dossier_sortie> [nplanes] [fs] [--recalage-seul]

Écrit <dossier_sortie>\\plane0, plane1, ... (le dossier ne doit pas exister).
Le film recalé est TOUJOURS gardé en .tif (<sortie>\\planeK\\reg_tif, demandé
par l'utilisateur le 3 déc. 2026, ouvrable dans Fiji) ; le binaire temporaire
va sur D: puis est effacé. --recalage-seul : pas de détection ni d'extraction.
"""
import os, sys, shutil
from suite2p import run_s2p, default_settings, default_db

recal_seul = '--recalage-seul' in sys.argv
args = [a for a in sys.argv[1:] if a != '--recalage-seul']
film, sortie = args[0], args[1]
nplanes = int(args[2]) if len(args) > 2 else 2
fs = float(args[3]) if len(args) > 3 else 10.26
if os.path.exists(sortie):
    sys.exit(f'{sortie} existe déjà : rien fait')
tmp = os.path.join(r'D:\claude\brainbow project\suite2p_tmp', 'bin_' + os.path.basename(os.path.normpath(sortie)))

s = default_settings()
s['torch_device'] = 'cuda'
s['fs'] = fs                         # fréquence par plan
s['tau'] = 0.1                       # réglage A
s['run']['do_registration'] = 1      # film brut : recalage par suite2p
s['run']['do_regmetrics'] = False
s['run']['do_deconvolution'] = True
r = s['registration']
r['nonrigid'] = True
r['maxregshift'] = 0.1
r['two_step_registration'] = False
r['reg_tif'] = True                  # garder le film recalé
if recal_seul:
    s['run']['do_detection'] = False
    s['run']['do_deconvolution'] = False
d = s['detection']
d['algorithm'] = 'sparsery'
d['denoise'] = False
d['threshold_scaling'] = 1.0
d['max_overlap'] = 0.75
d['sparsery_settings']['max_ROIs'] = 5000
d['nbins'] = 5000
d['highpass_time'] = 100
d['soma_crop'] = True
d['sparsery_settings']['spatial_scale'] = 1
d['sparsery_settings']['highpass_neuropil'] = 25
d['sourcery_settings']['connected'] = True
e = s['extraction']
e['neuropil_coefficient'] = 0.7
e['inner_neuropil_radius'] = 2
e['min_neuropil_pixels'] = 350
e['allow_overlap'] = True
s['io']['save_mat'] = not recal_seul   # sans détection, save_mat plante (stat = None)
s['io']['delete_bin'] = True
print('recalage non rigide, maxregshift 0,1 | nplanes', nplanes, '| fs', fs, flush=True)

db = default_db()
db['data_path'] = [film]
db['input_format'] = 'bruker'
db['nplanes'] = nplanes
db['nchannels'] = 1
db['functional_chan'] = 2           # fichiers Bruker « _Ch2_ » (GCaMP sur le canal 2)
db['save_path0'] = os.path.dirname(os.path.normpath(sortie))
db['save_folder'] = os.path.basename(os.path.normpath(sortie))
db['fast_disk'] = tmp

run_s2p(db=db, settings=s)
shutil.rmtree(tmp, ignore_errors=True)
print('FINI', sortie)
