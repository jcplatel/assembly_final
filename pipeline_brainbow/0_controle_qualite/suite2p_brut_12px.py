"""Refait suite2p (1.1, environnement conda suite2pnew) depuis le film BRUT
Bruker (1 fichier ome.tif par cycle, 2 pages = plane0 / plane1), avec recalage
en 2 passes, puis détection sparsery 12 px, seuil 0,5, denoise, max_ROIs 10000.
3 déc. 2026, demandé par l'utilisateur (cellules de bord qui sortent du champ).

    python suite2p_brut_12px.py <dossier_TSeries_local> <session_plane0> <session_plane1>

Sorties : <session_plane0>\\suite2p_20261203_brut_12px\\plane0 et
<session_plane1>\\suite2p_20261203_brut_12px\\plane0 (le plan 1 calculé est
déplacé dans le dossier de session du plane1).

Correctif : en recalage 2 passes, suite2p ne calcule la zone sûre (yrange /
xrange) qu'à partir des décalages de la 2e passe (quasi nuls) et garde donc
toute l'image. On garde ici la zone la plus étroite des 2 passes, pour que la
détection évite les bords qui sortent du champ.
Rien d'existant n'est modifié ; le binaire temporaire va sur D: puis est effacé.
"""
import os, sys, shutil
import numpy as np
from suite2p import run_s2p, default_settings, default_db
from suite2p.registration import register

brut, sortie, sortie_p1 = sys.argv[1], sys.argv[2], sys.argv[3]
dossier = 'suite2p_20261203_brut_12px'
for x in (sortie, sortie_p1):
    if os.path.exists(os.path.join(x, dossier)):
        sys.exit(f'{os.path.join(x, dossier)} existe déjà : rien fait')
tmp = os.path.join(r'D:\claude\brainbow project\suite2p_tmp', os.path.basename(os.path.normpath(sortie)))

# zone sûre = la plus étroite des passes de recalage (réinitialisée à chaque plan)
_crop_orig = register.compute_crop
_zone = {}
def compute_crop_union(*args, **kwargs):
    badframes, yrange, xrange = _crop_orig(*args, **kwargs)
    Ly, Lx = kwargs['Ly'], kwargs['Lx']
    cle = (Ly, Lx, len(badframes))
    if cle in _zone and _zone[cle][2] == 1:   # 2e passe du même plan
        y0, x0 = _zone[cle][0], _zone[cle][1]
        yrange = [max(yrange[0], y0[0]), min(yrange[1], y0[1])]
        xrange = [max(xrange[0], x0[0]), min(xrange[1], x0[1])]
        _zone[cle] = (yrange, xrange, 2)
    else:
        _zone[cle] = (yrange, xrange, 1)
    print('zone sûre (passe', _zone[cle][2], ') : y', yrange, 'x', xrange, flush=True)
    return badframes, yrange, xrange
register.compute_crop = compute_crop_union

s = default_settings()
s['torch_device'] = 'cuda'
s['fs'] = 10.4
s['tau'] = 0.1
r = s['registration']
r['nonrigid'] = True
r['block_size'] = (128, 128)
r['two_step_registration'] = True
s['run']['do_registration'] = 1
s['run']['do_regmetrics'] = False
s['run']['do_deconvolution'] = True
d = s['detection']
d['algorithm'] = 'sparsery'
d['denoise'] = True
d['threshold_scaling'] = 0.5
d['max_overlap'] = 0.75
d['nbins'] = 5000
d['highpass_time'] = 100
d['soma_crop'] = True
d['sparsery_settings']['spatial_scale'] = 2    # 12 px
d['sparsery_settings']['max_ROIs'] = 10000
d['sparsery_settings']['highpass_neuropil'] = 25
e = s['extraction']
e['neuropil_coefficient'] = 0.7
e['inner_neuropil_radius'] = 2
e['min_neuropil_pixels'] = 350
e['allow_overlap'] = True
s['io']['save_mat'] = True
s['io']['delete_bin'] = True
s['io']['combined'] = False

db = default_db()
db['data_path'] = [brut]
db['input_format'] = 'tif'
db['nplanes'] = 2
db['nchannels'] = 1
db['keep_movie_raw'] = True
db['save_path0'] = sortie
db['save_folder'] = dossier
db['fast_disk'] = tmp
print('réglages :', {k: s['registration'][k] for k in ['nonrigid', 'two_step_registration', 'block_size']}, flush=True)

run_s2p(db=db, settings=s)
shutil.rmtree(tmp, ignore_errors=True)
src = os.path.join(sortie, dossier, 'plane1')
dst = os.path.join(sortie_p1, dossier, 'plane0')
os.makedirs(os.path.dirname(dst))
shutil.move(src, dst)
print('FINI', os.path.join(sortie, dossier), '|', dst)
