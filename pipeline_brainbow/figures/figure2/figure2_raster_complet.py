# -*- coding: utf-8 -*-
r"""Raster de tout le film, dans le style de l'ancien panneau E de la figure 2 (facon Malvache 2016).

Lit figure2_donnees_<version>.mat (ecrit par figure2_assemblee.m) et ecrit dans le meme
dossier figure2_raster_complet_<version>.png (600 dpi) et .pdf.

    lignes  = cellules de toutes les assemblees (assemblee, puis couleur, puis participation)
    points  = debut de chaque pic detecte (Raster, cascade), couleur Brainbow de la cellule
    rose    = SCE de l'assemblee etudiee ; numeros au-dessus = assemblee(s) active(s) a chaque SCE
    en haut = vitesse (trait noir), course en gris

Le film est coupe en bandes empilees. dessiner_bande() sert aussi a figure2_montage.py (panneau G).

Usage :
    python figure2_raster_complet.py [dossier] [version] [n_bandes]   (defaut : figure2, v6, 8)
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat

MM = 1 / 25.4


def preparer(D, tout_film=False):
    """Extrait du .mat ce qu'il faut pour dessiner les bandes.
    tout_film=True : pics de CASCADE sur tout le film, course comprise (E_pics_tout_*),
    au lieu du Raster limite au repos."""
    vec = lambda k, t=float: np.atleast_1d(D[k]).astype(t)
    fonce = D["fonce"]
    suf = "_tout" if tout_film else ""
    R = dict(a=int(D["assemblee"]), asmE=vec("E_assemblee", int), lig=vec(f"E_pics{suf}_ligne", int) - 1,
             t_pic=vec(f"E_pics{suf}_t"), TRace_s=vec("TRace_s"), PCl=np.atleast_2d(D["PCl_final"]).astype(bool),
             duree=float(D["duree_s"]), v=vec("vitesse_film"), repos=vec("repos_film").astype(bool))
    R["nA"], R["nE"] = R["PCl"].shape[0], len(R["asmE"])
    R["tv"] = np.arange(len(R["v"])) / float(D["fs"])
    if "vitesse_brute_film" in D:
        R["v_brute"] = vec("vitesse_brute_film")
    coulE = vec("E_couleur", int)
    R["c_pts"] = np.array([fonce[c - 1] for c in coulE])[R["lig"]]
    return R


def dessiner_bande(ax, R, t0, t1, largeur_s, avec_speed=True, avec_xlabel=False,
                   taille_pt=0.6, fs_num=4, fs_lab=5.5, haut_v=8, vitesse=True, sce_gris=False,
                   avec_labels=True, pas_t=None, barre_v=None, avec_numeros=True):
    """Une bande [t0, t1) du raster complet dans ax ; l'axe x couvre largeur_s secondes.
    vitesse=False : pas de trace de vitesse ; sce_gris=True : toutes les SCE detectees en gris
    (chacune limitee aux lignes de son assemblee, rose pour l assemblee etudiee ; SCE sans assemblee non tracees) ; avec_labels=False : pas de numeros d'assemblee a gauche."""
    a, PCl, TRace_s, nE = R["a"], R["PCl"], R["TRace_s"], R["nE"]
    tv, v = R["tv"], R["v"]
    sel_v = (tv >= t0) & (tv <= t1)
    y_v0 = -14 if avec_numeros else -3
    if vitesse:                                        # vitesse="brute" : vitesse non lissee
        if vitesse == "brute":
            v = R["v_brute"]
        ax.fill_between(tv[sel_v], y_v0 - haut_v, y_v0 + 1, where=~R["repos"][sel_v], color="0.85", lw=0,
                        step="mid")
        ax.plot(tv[sel_v], y_v0 - v[sel_v] / max(np.nanmax(v), 1e-9) * haut_v, color="k", lw=0.4)
        if barre_v:                                    # barre d'echelle de vitesse (cm/s), a droite
            xb = t0 + largeur_s * 1.01
            ax.plot([xb] * 2, [y_v0, y_v0 - barre_v / max(np.nanmax(v), 1e-9) * haut_v], "k-", lw=1,
                    solid_capstyle="butt", clip_on=False)
            ax.text(xb + largeur_s * 0.015, y_v0 - barre_v / max(np.nanmax(v), 1e-9) * haut_v / 2,
                    f"{barre_v:g} cm/s", ha="left", va="center", fontsize=fs_lab - 1, clip_on=False)
    dans = (TRace_s >= t0) & (TRace_s < t1)
    if sce_gris:                                       # chaque SCE seulement dans les lignes de son assemblee
        for k in np.where(dans & PCl.any(axis=0))[0]:
            for n in np.where(PCl[:, k])[0]:
                r = np.where(R["asmE"] == n + 1)[0]
                ax.plot([TRace_s[k]] * 2, [r[0] + 0.5, r[-1] + 1.5],
                        color="#f4a9a9" if n + 1 == a else "0.78", lw=1.6 if n + 1 == a else 1.2,
                        zorder=0, solid_capstyle="butt")
    else:
        for k in np.where(dans & PCl[a - 1])[0]:
            ax.plot([TRace_s[k]] * 2, [-1, nE + 1], color="#f4c7c7", lw=0.8, zorder=0)
    t_prec, niveau = -1e9, 0
    pas_num = 2.5 * largeur_s / 150                    # SCE plus proches que ca : numero decale
    for k in np.where(dans & PCl.any(axis=0) & avec_numeros)[0]:
        actives = np.where(PCl[:, k])[0]
        de_a = PCl[a - 1, k]
        niveau = (niveau + 1) % 3 if TRace_s[k] - t_prec < pas_num else 0
        t_prec = TRace_s[k]
        ax.text(TRace_s[k], -1.5 - niveau * 4.5, ",".join(str(n + 1) for n in actives), ha="center",
                va="bottom", fontsize=fs_num, fontweight="bold" if de_a else "normal",
                color="k" if de_a else "0.45")
    sel = (R["t_pic"] >= t0) & (R["t_pic"] < t1)
    ax.scatter(R["t_pic"][sel], R["lig"][sel] + 1, s=taille_pt, lw=0, c=R["c_pts"][sel])
    for k in range(1, R["nA"] + 1):
        r = np.where(R["asmE"] == k)[0]
        if k > 1:
            ax.axhline(r[0] + 0.5, color="0.8", lw=0.3, zorder=0)
        if avec_labels:
            ax.text(t0 - largeur_s / 100, (r[0] + r[-1]) / 2 + 1, str(k), ha="right", va="center",
                    fontsize=fs_lab, fontweight="bold" if k == a else "normal")
    if avec_speed and vitesse:
        ax.text(t0 - largeur_s / 100, y_v0 - haut_v / 2, "speed", ha="right", va="center", fontsize=fs_lab)
    ax.set_xlim(t0, t0 + largeur_s)
    ax.set_ylim(nE + 1, y_v0 - haut_v - 1 if vitesse else (-12 if avec_numeros else -2))
    ax.set_yticks([])
    pas_t = pas_t or (10 if largeur_s <= 200 else 20)
    ax.set_xticks(np.arange(np.ceil(t0 / pas_t) * pas_t, t1 + 1e-6, pas_t))
    ax.tick_params(axis="x", labelsize=5, length=2, width=0.5, pad=1)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_bounds(t0, t1)
    if avec_xlabel:
        ax.set_xlabel("Time (s)", fontsize=6, labelpad=1)


if __name__ == "__main__":
    DOSSIER = sys.argv[1] if len(sys.argv) > 1 else r"E:\Data\Aurelie\analysis\Final\figure\figure2"
    VERSION = sys.argv[2] if len(sys.argv) > 2 else "v6"
    nB = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    D = loadmat(os.path.join(DOSSIER, f"figure2_donnees_{VERSION}.mat"), squeeze_me=True)
    R = preparer(D)
    L = np.ceil(R["duree"] / nB)
    h_bande = 44
    W, H = 270, 14 + nB * h_bande
    fig = plt.figure(figsize=(W * MM, H * MM))
    for b in range(nB):
        t0, t1 = b * L, min(R["duree"], (b + 1) * L)
        y_ax = H - 6 - (b + 1) * h_bande + 8
        ax = fig.add_axes([18 / W, y_ax / H, (W - 24) / W, (h_bande - 12) / H])
        dessiner_bande(ax, R, t0, t1, L, avec_speed=(b == 0), avec_xlabel=(b == nB - 1))
    fig.text(18 / W, 1 - 3 / H, f"{D['session']} - all cells of the {R['nA']} assemblies, whole recording "
             f"({R['duree']:.0f} s). Dots: detected events, Brainbow color. Pink: SCEs of assembly {R['a']}. "
             f"Numbers: active assemblies. Grey: running.", fontsize=6, va="top")
    fig.text(5 / W, 0.5, "Cells, by assembly", rotation=90, va="center", fontsize=6)
    base = os.path.join(DOSSIER, f"figure2_raster_complet_{VERSION}")
    fig.savefig(base + ".png", dpi=600, facecolor="w")
    fig.savefig(base + ".pdf", facecolor="w")
    print(f"Ecrit : {base}.png / .pdf ({nB} bandes de {L:.0f} s, {R['nE']} cellules, {len(R['t_pic'])} pics)")
