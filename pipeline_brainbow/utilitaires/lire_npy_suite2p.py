"""lire_npy_suite2p.py : lit les .npy d'un dossier suite2p et écrit les
variables demandées dans un .mat (même structure que Fall.mat : stat =
cellule de structures, ops = structure). Appelé par lire_suite2p.m.
Usage : python lire_npy_suite2p.py <dossier_suite2p> <sortie.mat> F iscell stat ops
Lecture seule sur la source. 26 nov. 2026.
"""
import sys
import os
import numpy as np
from scipy.io import savemat

src, out, noms = sys.argv[1], sys.argv[2], sys.argv[3:]
CLES_STAT = ('xpix', 'ypix', 'lam', 'med', 'npix', 'xext', 'yext', 'radius', 'aspect_ratio', 'compact')
CLES_OPS = ('corrXY', 'Ly', 'Lx', 'xrange', 'yrange', 'meanImg', 'nframes', 'fs', 'nplanes',
            # 3 déc. 2026 : recalage (bad frames et décalages de suite2p)
            'badframes', 'xoff', 'yoff', 'do_registration', 'nonrigid', 'maxregshift', 'th_badframes',
            'two_step_registration', 'reg_tif', 'keep_movie_raw')
res = {}
for nom in noms:
    f = os.path.join(src, nom + '.npy')
    if nom == 'stat':
        stat = np.load(f, allow_pickle=True)
        so = np.empty((len(stat),), dtype=object)
        for i, s in enumerate(stat):
            so[i] = {k: s[k] for k in CLES_STAT if k in s}
        res['stat'] = so
    elif nom == 'ops':
        ops = np.load(f, allow_pickle=True).item()
        res['ops'] = {k: ops[k] for k in CLES_OPS if k in ops and ops[k] is not None}
    elif nom == 'F':
        res['F'] = np.load(f).astype(np.float32)
    else:
        res[nom] = np.load(f, allow_pickle=True)
savemat(out, res)
