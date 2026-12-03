"""Recalage ANTsPy vers d'autres références que l'image moyenne (26 nov. 2026).

Usage : python recalage_ants_refs.py <dossier>
Références (.f32 de exporter_pour_ants.m + export des masques) :
  M  : masques iscell lissés (affine seulement : une déformation libre pourrait
       amener n'importe quelle tache sur n'importe quel masque)
  P  : max_proj de suite2p (affine) ;  PS : max_proj (affine + SyN)
  V  : Vcorr de suite2p (affine)
Pour chacune : red1040 et green recalés séparément sur la référence,
red890 -> red1040 recalé (affine, même fluorophore), le bleu suit le red890.
"""
import sys, os
import numpy as np
import ants

d = sys.argv[1]
ny, nx = [int(v) for v in open(os.path.join(d, 'taille.txt')).read().split(',')]
lire = lambda n: np.fromfile(os.path.join(d, n + '.f32'), dtype=np.float32).reshape(ny, nx)
ecrire = lambda n, x: np.asarray(x, dtype=np.float32).tofile(os.path.join(d, n + '.f32'))
img = lambda x: ants.from_numpy(np.ascontiguousarray(x.astype(np.float32)))
r1040, vert, r890, bleu = (img(lire(n)) for n in ('red1040', 'green', 'red890', 'blue'))


def recaler(mov, fix, typ, met='mattes'):
    return ants.registration(fixed=fix, moving=mov, type_of_transform=typ, aff_metric=met,
                             syn_metric=met, random_seed=1)['fwdtransforms']


def appl(fix, m, t):
    return ants.apply_transforms(fixed=fix, moving=m, transformlist=t, interpolator='linear')


for nom, ref, typ in (('M', 'masques', 'Affine'), ('P', 'maxproj', 'Affine'), ('PS', 'maxproj', 'SyN'),
                      ('V', 'vcorr', 'Affine')):
    fixe = img(lire(ref))
    rR = appl(fixe, r1040, recaler(r1040, fixe, typ))
    gR = appl(fixe, vert, recaler(vert, fixe, typ))
    t8 = recaler(r890, rR, 'Affine')
    ecrire(nom + '_red', rR.numpy()); ecrire(nom + '_green', gR.numpy()); ecrire(nom + '_blue', appl(fixe, bleu, t8).numpy())
    print(nom, 'fait', flush=True)
