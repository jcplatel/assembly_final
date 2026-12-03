# -*- coding: utf-8 -*-
r"""Panneau E de la figure 2 (versions v3-v5) : raster sur 3 fenetres de 20 s mises bout a bout
(axe coupe), vitesse brute (speed non lissee, cm/s) au-dessus, course en gris,
pics CASCADE sur tout le film (course comprise) ; chaque SCE clusterisee est tracee seulement dans les lignes de son assemblee
(rose pour l assemblee etudiee, gris sinon) ; les SCE sans assemblee ne sont pas tracees.

Lit figure2_donnees_<version_donnees>.mat (fenetres E_debuts_s / E_duree_s) et ecrit
panneau_E_sce_time_<version_sortie>.png (600 dpi) / .pdf.

Usage :
    python figure2_raster_fenetres.py [dossier] [version_donnees=v5] [version_sortie=v7]
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat

from figure2_raster_complet import preparer, dessiner_bande

MM = 1 / 25.4

if __name__ == "__main__":
    DOSSIER = sys.argv[1] if len(sys.argv) > 1 else r"E:\Data\Aurelie\analysis\Final\figure\figure2"
    V_DON = sys.argv[2] if len(sys.argv) > 2 else "v5"
    V_SOR = sys.argv[3] if len(sys.argv) > 3 else "v7"
    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    D = loadmat(os.path.join(DOSSIER, f"figure2_donnees_{V_DON}.mat"), squeeze_me=True)
    R = preparer(D, tout_film="E_pics_tout_t" in D)
    debuts = np.atleast_1d(D["E_debuts_s"]).astype(float)
    L = float(D["E_duree_s"])
    W, H = 180, 72
    x0, larg_tot, ecart = 16, 152, 4
    lw_ax = (larg_tot - ecart * (len(debuts) - 1)) / len(debuts)
    fig = plt.figure(figsize=(W * MM, H * MM))
    for b, t0 in enumerate(debuts):
        xa = x0 + b * (lw_ax + ecart)
        ax = fig.add_axes([xa / W, 12 / H, lw_ax / W, (H - 16) / H])
        dessiner_bande(ax, R, t0, t0 + L, L, avec_speed=(b == 0), avec_xlabel=False, taille_pt=2.2, fs_num=6,
                       fs_lab=7, vitesse="brute", haut_v=12, barre_v=(2 if b == len(debuts) - 1 else None), sce_gris=True, avec_labels=(b == 0), pas_t=5)
        ax.tick_params(axis="x", labelsize=7)
        if b > 0:                                         # marque de coupure sur l'axe
            for dx in (-0.6, 0.6):
                xm = (xa - ecart / 2 + dx) / W
                fig.add_artist(plt.Line2D([xm - 0.6 / W, xm + 0.6 / W], [(12 - 1.2) / H, (12 + 1.2) / H],
                                          color="k", lw=0.6))
    fig.text((x0 + larg_tot / 2) / W, 2 / H, "Time (s)", ha="center", va="bottom", fontsize=7)
    fig.text(4 / W, (12 + (H - 16) / 2) / H, "Cells, by assembly", rotation=90, va="center", fontsize=7)
    base = os.path.join(DOSSIER, f"panneau_E_sce_time_{V_SOR}")
    fig.savefig(base + ".png", dpi=600, facecolor="w")
    fig.savefig(base + ".pdf", facecolor="w")
    PCl, T, a = R["PCl"], R["TRace_s"], R["a"]
    dans = np.zeros(len(T), bool)
    for t0 in debuts:
        dans |= (T >= t0) & (T < t0 + L)
    print(f"Ecrit : {base}.png / .pdf")
    print(f"SCE dans les fenetres : {dans.sum()} (assemblee {a} : {(dans & PCl[a-1]).sum()}, "
          f"autres assemblees : {(dans & ~PCl[a-1] & PCl.any(0)).sum()}, sans assemblee : {(dans & ~PCl.any(0)).sum()})")
    print(f"SCE detectees dans le film : {len(T)}, dont {PCl.any(0).sum()} attribuees a une assemblee")
