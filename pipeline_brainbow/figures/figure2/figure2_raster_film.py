# -*- coding: utf-8 -*-
r"""Raster du film entier (environ 20 min) sur UNE seule ligne, serre horizontalement, dans le style
du panneau E v10 : pics CASCADE sur tout le film (course comprise), vitesse brute en cm/s
au-dessus, course en gris, chaque SCE clusterisee tracee seulement dans les lignes de son
assemblee (rose = assemblee etudiee, gris = autres), SCE sans assemblee non tracees ;
pas de numeros d'assemblee au-dessus (illisibles a cette echelle).

Usage :
    python figure2_raster_film.py [dossier] [version_donnees=v5] [version_sortie=v11] [largeur_mm=360]
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.io import loadmat

from figure2_raster_complet import preparer, dessiner_bande

MM = 1 / 25.4

if __name__ == "__main__":
    DOSSIER = sys.argv[1] if len(sys.argv) > 1 else r"E:\Data\Aurelie\analysis\Final\figure\figure2"
    V_DON = sys.argv[2] if len(sys.argv) > 2 else "v5"
    V_SOR = sys.argv[3] if len(sys.argv) > 3 else "v11"
    W = float(sys.argv[4]) if len(sys.argv) > 4 else 360
    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    D = loadmat(os.path.join(DOSSIER, f"figure2_donnees_{V_DON}.mat"), squeeze_me=True)
    R = preparer(D, tout_film="E_pics_tout_t" in D)
    H = 80
    x0, larg = 16, W - 34
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = fig.add_axes([x0 / W, 12 / H, larg / W, (H - 16) / H])
    dessiner_bande(ax, R, 0, R["duree"], R["duree"], avec_speed=True, avec_xlabel=False, taille_pt=0.35,
                   fs_num=3, fs_lab=7, vitesse="brute", haut_v=28, avec_numeros=False, sce_gris=True, barre_v=2, pas_t=60)
    ax.tick_params(axis="x", labelsize=7)
    ax.set_xticklabels([f"{t / 60:.0f}" for t in ax.get_xticks()])
    fig.text((x0 + larg / 2) / W, 2 / H, "Time (min)", ha="center", va="bottom", fontsize=7)
    fig.text(4 / W, (12 + (H - 16) / 2) / H, "Cells, by assembly", rotation=90, va="center", fontsize=7)
    base = os.path.join(DOSSIER, f"figure2_raster_film_{V_SOR}")
    fig.savefig(base + ".png", dpi=600, facecolor="w")
    fig.savefig(base + ".pdf", facecolor="w")
    print(f"Ecrit : {base}.png / .pdf ({R['duree']:.0f} s, {R['nE']} cellules, {len(R['t_pic'])} pics, "
          f"{W:.0f} x {H} mm)")
