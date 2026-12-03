# -*- coding: utf-8 -*-
r"""Zoom sur une SCE du panneau D de la figure 2 : seulement les membres recrutes, gain fort,
+-DEMI_S secondes autour de la SCE (point = pic de la cellule) ; en bas, dF/F0 moyen des
membres recrutes et non recrutes (ligne de base -2 a -0,5 s retiree).

Lit figure2_donnees_<version>.mat et ecrit panneau_D_zoom_<version>.png (600 dpi) / .pdf.
Par defaut : la SCE de l'assemblee qui recrute le plus de membres dans la fenetre D.
dessiner_zoom() sert aussi a figure2_montage.py (panneau E).

Usage :
    python figure2_zoom_sce.py [dossier] [version] [temps_sce_s]
      temps_sce_s : temps de la SCE dans la fenetre D (s depuis son debut), facultatif
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from scipy.io import loadmat

MM = 1 / 25.4
NOMS = {1: "red", 2: "green", 3: "blue", 4: "yellow", 5: "magenta", 6: "cyan", 8: "unlabeled"}


def dessiner_zoom(ax, D, t_choisi=None, demi_s=2.0, titre_court=False):
    """Dessine le zoom dans ax ; renvoie (temps de la SCE dans le film, n recrutes, n membres)."""
    vec = lambda k, t=float: np.atleast_1d(D[k]).astype(t)
    fonce = D["fonce"]
    coul = lambda code: fonce[int(code) - 1]
    a = int(D["assemblee"])
    cc = vec("couleur_membres", int)
    nM = len(cc)
    dff = D["dff_fenetre"].astype(float)
    tt = vec("t_fenetre")
    fs = float(D["fs"])
    sce = vec("sce_fenetre_s")
    pl, pt = vec("pics_sce_ligne", int) - 1, vec("pics_sce_t")
    k_pic = np.array([np.where(sce <= t + 1e-6)[0][-1] for t in pt])     # pic -> SCE juste avant
    k0 = np.bincount(k_pic, minlength=len(sce)).argmax() if t_choisi is None else int(np.abs(sce - t_choisi).argmin())
    ts = sce[k0]
    rec, t_rec = pl[k_pic == k0], pt[k_pic == k0]

    sel = (tt >= ts - demi_s) & (tt <= ts + demi_s)
    x = tt[sel] - ts
    est_rec = np.isin(np.arange(nM), rec)
    lignes = np.where(est_rec)[0]
    ccr = cc[lignes]
    PAS = 0.3                                   # espacement vertical (dF/F0)
    groupes = np.r_[0, np.cumsum(ccr[1:] != ccr[:-1])]
    y = np.arange(len(lignes), 0, -1) * PAS - groupes * 0.8 * PAS + 3.2
    ax.add_patch(Rectangle((-0.15, -0.3), 0.3, y.max() + 0.8 * PAS + 0.3, color="#f4c7c7", lw=0, zorder=0))
    for i, r in enumerate(lignes):
        ax.plot(x, dff[r, sel] + y[i], color=coul(cc[r]), lw=0.6, zorder=3)
    pos = {r: i for i, r in enumerate(lignes)}
    idx = np.clip(np.round(t_rec * fs).astype(int), 0, len(tt) - 1)
    ax.scatter(t_rec - ts, dff[rec, idx] + y[[pos[r] for r in rec]], s=5, c=[coul(cc[r]) for r in rec],
               edgecolors="k", linewidths=0.25, zorder=4)
    for g in np.unique(groupes):
        k = np.where(groupes == g)[0]
        c0 = ccr[k[0]]
        ax.text(-demi_s - 0.15, y[k].mean() + 0.3 * PAS, f"{NOMS[c0]}\n({len(k)}/{(cc == c0).sum()})",
                ha="right", va="center", fontsize=6, color=coul(c0), linespacing=0.9)
    base_m = (x >= -2) & (x <= -0.5)
    m_rec = dff[est_rec][:, sel].mean(0); m_rec -= m_rec[base_m].mean()
    m_non = dff[~est_rec][:, sel].mean(0); m_non -= m_non[base_m].mean()
    G = 3                                        # gain des moyennes
    ax.plot(x, 1.2 + G * m_rec, color="k", lw=0.9)
    ax.plot(x, 1.2 + G * m_non, color="0.6", lw=0.9)
    ax.text(-demi_s - 0.15, 1.35, f"recruited\nmean (n={est_rec.sum()})", ha="right", va="center",
            fontsize=5.5, color="k", linespacing=0.9)
    ax.text(-demi_s - 0.15, 0.75, f"not recruited\nmean (n={(~est_rec).sum()})", ha="right", va="center",
            fontsize=5.5, color="0.5", linespacing=0.9)
    ax.plot([demi_s + 0.15] * 2, [0.9, 0.9 + G * 0.1], "k-", lw=1, solid_capstyle="butt")
    ax.text(demi_s + 0.3, 0.9 + G * 0.05, "0.1", rotation=90, va="center", ha="left", fontsize=5.5)
    titre = (f"{len(rec)}/{nM} recruited" if titre_court
             else f"Assembly {a} SCE: {len(rec)}/{nM} cells recruited")
    ax.text(0, y.max() + 2.2 * PAS, titre, ha="center", va="bottom", fontsize=6, color="0.3")
    ax.plot([demi_s + 0.15] * 2, [y.min() - 0.1, y.min() + 0.4], "k-", lw=1, solid_capstyle="butt")
    ax.text(demi_s + 0.3, y.min() + 0.15, "0.5 ΔF/F$_0$", rotation=90, va="center", ha="left", fontsize=5.5)
    ax.plot([demi_s - 1, demi_s], [0.2] * 2, "k-", lw=1, solid_capstyle="butt")
    ax.text(demi_s - 0.5, 0.15, "1 s", ha="center", va="top", fontsize=6)
    ax.set_xlim(-demi_s, demi_s + 0.6)
    ax.set_ylim(-0.1, y.max() + 2.8 * PAS)
    ax.set_axis_off()
    return ts + float(D["debut_fenetre_s"]), len(rec), nM, ts


if __name__ == "__main__":
    DOSSIER = sys.argv[1] if len(sys.argv) > 1 else r"E:\Data\Aurelie\analysis\Final\figure\figure2"
    VERSION = sys.argv[2] if len(sys.argv) > 2 else "v6"
    T_CHOISI = float(sys.argv[3]) if len(sys.argv) > 3 else None
    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    D = loadmat(os.path.join(DOSSIER, f"figure2_donnees_{VERSION}.mat"), squeeze_me=True)
    fig = plt.figure(figsize=(60 * MM, 110 * MM))
    ax = fig.add_axes([0.27, 0.04, 0.63, 0.9])
    t_film, n_rec, nM, _ = dessiner_zoom(ax, D, T_CHOISI)
    print(f"SCE a {t_film:.1f} s du film : {n_rec}/{nM} membres recrutes")
    base = os.path.join(DOSSIER, f"panneau_D_zoom_{VERSION}")
    fig.savefig(base + ".png", dpi=600, facecolor="w")
    fig.savefig(base + ".pdf", facecolor="w")
    print(f"Ecrit : {base}.png / .pdf")
