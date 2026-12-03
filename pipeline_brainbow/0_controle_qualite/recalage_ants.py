"""Recalage des images Brainbow sur le GCaMP avec ANTsPy (test, 26 nov. 2026).

Usage : python recalage_ants.py <dossier>   (images .f32 de exporter_pour_ants.m)

Variantes écrites dans <dossier> (float32, même format) :
  A_red/green/blue  : affine (information mutuelle de Mattes)
                      red1040 -> calcium, green -> calcium, red890 -> red1040 recalé
                      (le bleu suit le red890)
  S_red/green/blue  : affine puis SyN (MI) pour red1040 et green -> calcium,
                      red890 -> red1040 recalé en SyN (corrélation locale, même fluorophore)
  G_red/green/blue  : guidé par le vert seul : green -> calcium (affine + SyN, MI),
                      même déformation appliquée au red1040 ; red890 -> red1040 recalé (SyN CC)
"""
import sys, os
import numpy as np
import ants

d = sys.argv[1]
ny, nx = [int(v) for v in open(os.path.join(d, 'taille.txt')).read().split(',')]


def lire(n):
    return np.fromfile(os.path.join(d, n + '.f32'), dtype=np.float32).reshape(ny, nx)


def ecrire(n, x):
    np.asarray(x, dtype=np.float32).tofile(os.path.join(d, n + '.f32'))


def img(x):
    return ants.from_numpy(np.ascontiguousarray(x.astype(np.float32)))


fixe = img(lire('calcium'))
r1040, vert, r890, bleu = (img(lire(n)) for n in ('red1040', 'green', 'red890', 'blue'))
appl = lambda m, t: ants.apply_transforms(fixed=fixe, moving=m, transformlist=t, interpolator='linear').numpy()


def recaler(mov, fix, typ, metrique='mattes'):
    return ants.registration(fixed=fix, moving=mov, type_of_transform=typ, aff_metric=metrique,
                             syn_metric=metrique, random_seed=1)


# A : affine
tR = recaler(r1040, fixe, 'Affine')['fwdtransforms']
tG = recaler(vert, fixe, 'Affine')['fwdtransforms']
rA = img(appl(r1040, tR))
t8 = recaler(r890, rA, 'Affine')['fwdtransforms']
ecrire('A_red', rA.numpy()); ecrire('A_green', appl(vert, tG)); ecrire('A_blue', appl(bleu, t8))
print('A fait', flush=True)

# S : affine + SyN (MI) pour chaque bloc vers le calcium
tR = recaler(r1040, fixe, 'SyN')['fwdtransforms']
tG = recaler(vert, fixe, 'SyN')['fwdtransforms']
rS = img(appl(r1040, tR))
t8 = recaler(r890, rS, 'SyN', 'CC')['fwdtransforms']
ecrire('S_red', rS.numpy()); ecrire('S_green', appl(vert, tG)); ecrire('S_blue', appl(bleu, t8))
print('S fait', flush=True)

# G : déformation du vert (fuite du GCaMP) appliquée au rouge 1040
tG = recaler(vert, fixe, 'SyN')['fwdtransforms']
rG = img(appl(r1040, tG))
t8 = recaler(r890, rG, 'SyN', 'CC')['fwdtransforms']
ecrire('G_red', rG.numpy()); ecrire('G_green', appl(vert, tG)); ecrire('G_blue', appl(bleu, t8))
print('G fait', flush=True)
