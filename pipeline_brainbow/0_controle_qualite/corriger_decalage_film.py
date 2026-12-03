"""Copie corrigée d'un film MotCorr codé avec un décalage (26 nov. 2026).

    python corriger_decalage_film.py <film.tif> <sortie.tif> [decalage=16384] [gain=2]

sortie = (film - decalage) * gain, en int16, page par page. Le film d'origine
n'est pas modifié ; la sortie ne doit pas exister.
Cas : 444178 231120 plane1, film du NAS = 0,5 x film d'origine + 16384.
"""
import os, sys
import numpy as np
import tifffile

film, sortie = sys.argv[1], sys.argv[2]
dec = float(sys.argv[3]) if len(sys.argv) > 3 else 16384.0
gain = float(sys.argv[4]) if len(sys.argv) > 4 else 2.0
if os.path.exists(sortie):
    sys.exit(f'{sortie} existe déjà : rien fait')
with tifffile.TiffFile(film) as t, tifffile.TiffWriter(sortie, bigtiff=True) as w:
    pages = t.pages
    print(len(pages), 'pages', pages[0].dtype, pages[0].shape, flush=True)
    mini, maxi = np.inf, -np.inf
    for i, p in enumerate(pages):
        x = (p.asarray().astype(np.float32) - dec) * gain
        mini, maxi = min(mini, x.min()), max(maxi, x.max())
        w.write(np.clip(np.round(x), -32768, 32767).astype(np.int16), contiguous=True)
        if i % 2000 == 0:
            print(i, flush=True)
print('FINI', sortie, 'min', mini, 'max', maxi, flush=True)
