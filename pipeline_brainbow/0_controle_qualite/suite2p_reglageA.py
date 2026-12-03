"""Refait suite2p (version 1.1, environnement conda suite2pnew) avec le réglage A
des animaux 2022-2023 (échelle 6 px, seuil 1, max_overlap 0,75), sur un film
déjà corrigé du mouvement (MotCorr.ome.tif). 26 nov. 2026, demandé par l'utilisateur.

    python suite2p_reglageA.py <film.tif> <dossier_session>

Écrit <dossier_session>\\suite2p_20261126\\plane0\\ (nouveau dossier ; rien
d'existant n'est modifié). Le binaire temporaire va sur D: puis est effacé.
"""
import os, sys, shutil
import numpy as np
from suite2p import run_s2p, default_settings, default_db

film, session = sys.argv[1], sys.argv[2]
# 3e argument facultatif : nom du dossier de sortie (26 nov. : film 444178 corrigé)
dossier = sys.argv[3] if len(sys.argv) > 3 else 'suite2p_20261126'
# 4e argument facultatif : max_overlap (29 nov., 411582 230320 : 0,5 demandé par l'utilisateur)
max_overlap = float(sys.argv[4]) if len(sys.argv) > 4 else 0.75
# 5e argument facultatif : threshold_scaling (2 déc. 2026 : détection plus sensible, demandé par l'utilisateur)
seuil_detection = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
# 6e-8e arguments facultatifs (3 déc. 2026, demandé par l'utilisateur) :
# spatial_scale (1 = 6 px, 2 = 12 px), max_ROIs, denoise (0/1)
echelle = int(sys.argv[6]) if len(sys.argv) > 6 else 1
max_rois = int(sys.argv[7]) if len(sys.argv) > 7 else 5000
debruitage = bool(int(sys.argv[8])) if len(sys.argv) > 8 else False
sortie = os.path.join(session, dossier)
if os.path.exists(sortie):
    sys.exit(f'{sortie} existe déjà : rien fait')
nom = os.path.basename(os.path.normpath(session))
tmp = os.path.join(r'D:\claude\brainbow project\suite2p_tmp', nom)

s = default_settings()
s['torch_device'] = 'cuda'
s['fs'] = 10.4
s['tau'] = 0.1                      # réglage A (bin de détection = 2 trames)
s['run']['do_registration'] = 0     # film déjà recalé
s['run']['do_regmetrics'] = False
s['run']['do_deconvolution'] = True
d = s['detection']
d['algorithm'] = 'sparsery'
d['denoise'] = debruitage
d['threshold_scaling'] = seuil_detection
d['max_overlap'] = max_overlap
d['sparsery_settings']['max_ROIs'] = max_rois
print('max_overlap =', max_overlap, '| threshold_scaling =', seuil_detection,
      '| spatial_scale =', echelle, '| max_ROIs =', max_rois, '| denoise =', debruitage, flush=True)
d['nbins'] = 5000
d['highpass_time'] = 100
d['soma_crop'] = True
d['sparsery_settings']['spatial_scale'] = echelle   # 1 = 6 px (défaut), 2 = 12 px
d['sparsery_settings']['highpass_neuropil'] = 25
d['sourcery_settings']['connected'] = True
e = s['extraction']
e['neuropil_coefficient'] = 0.7
e['inner_neuropil_radius'] = 2
e['min_neuropil_pixels'] = 350
e['allow_overlap'] = True
s['io']['save_mat'] = True
s['io']['delete_bin'] = True

db = default_db()
db['data_path'] = [os.path.dirname(film)]
db['file_list'] = [os.path.basename(film)]
db['input_format'] = 'tif'
db['force_sktiff'] = True
db['nplanes'] = 1
db['nchannels'] = 1
db['save_path0'] = session
db['save_folder'] = dossier
db['fast_disk'] = tmp

run_s2p(db=db, settings=s)
shutil.rmtree(tmp, ignore_errors=True)
print('FINI', sortie)
