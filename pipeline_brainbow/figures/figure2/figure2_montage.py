"""Figure 2 : montage des panneaux (matplotlib) et export PNG, PDF et PSD a calques.

Lit figure2_donnees.mat ecrit par figure2_assemblee.m (MATLAB), puis ecrit dans le
meme dossier :
    panneau_A ... panneau_F (.png 600 dpi, .pdf)   chaque panneau seul
    figure2_montage.png  (300 dpi)
    figure2_montage.pdf  (vectoriel)
    figure2_montage.psd  (Photoshop : un calque par panneau et un par lettre,
                          fond blanc separe ; RVB 8 bits, 300 dpi)

Panneaux :
    A  image Brainbow du champ
    B  image moyenne GCaMP + toutes les ROI
    C  masques de l'assemblee, couleur Brainbow de chaque cellule
    D  dF/F0 des cellules de l'assemblee, groupees par couleur ; points = transients
       detectes ; bandes = SCE des assemblees (numero au-dessus), vitesse en haut
    E  SCE dans le temps (facon Malvache et al., Science 2016) : cellules de toutes les
       assemblees, point a la couleur Brainbow de la cellule a chaque participation,
       numero de l'assemblee active au-dessus de chaque SCE
    F  composition en couleurs : assemblee contre champ

Usage :
    python figure2_montage.py [dossier] [version]   (version defaut v4 ; dossier defaut E:\\Data\\Aurelie\\analysis\\Final\\figure\\figure2)
"""
import io
import os
import struct
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from PIL import Image
from scipy.io import loadmat
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figure2_zoom_sce import dessiner_zoom
from figure2_raster_complet import preparer, dessiner_bande
from scipy.spatial import ConvexHull

DOSSIER = sys.argv[1] if len(sys.argv) > 1 else r"E:\Data\Aurelie\analysis\Final\figure\figure2"
VERSION = sys.argv[2] if len(sys.argv) > 2 else "v6"   # suffixe : lit figure2_donnees_v6.mat, ecrit *_v6.*
DPI = 300
MM = 1 / 25.4

plt.rcParams.update({
    "font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})

# ---------------------------------------------------------------- donnees
D = loadmat(os.path.join(DOSSIER, f"figure2_donnees_{VERSION}.mat"), squeeze_me=True)
vec = lambda k, t=float: np.atleast_1d(D[k]).astype(t)
rgb = D["rgb"].astype(float)
ca = D["calcium"].astype(float)
lab = D["labels"]
membres, cc = vec("membres", int), vec("couleur_membres", int)
cx, cy = D["contours_x"], D["contours_y"]
pur, fonce = D["pur"], D["fonce"]
ordre = vec("ordre_coul", int)
um_px = float(D["um_par_px"])
a = int(D["assemblee"])
nM = len(membres)
noms = {1: "red", 2: "green", 3: "blue", 4: "yellow", 5: "magenta", 6: "cyan", 8: "unlabeled"}
coul = lambda code, table=fonce: table[int(code) - 1]
TRace_s = vec("TRace_s")
PCl = np.atleast_2d(D["PCl_final"]).astype(bool)          # assemblees x SCE
nA = PCl.shape[0]


def enveloppe(i):
    """Contour (enveloppe convexe) de la cellule i (numerotation MATLAB)."""
    x, y = np.asarray(cx[i - 1], float) - 1, np.asarray(cy[i - 1], float) - 1
    try:
        h = ConvexHull(np.c_[x, y]).vertices
        h = np.r_[h, h[0]]
        return x[h], y[h]
    except Exception:
        return x, y


def barre_echelle(ax, taille, um=100):
    L = um / um_px
    x0, y0 = taille[1] - 15 - L, taille[0] - 15
    ax.plot([x0, x0 + L], [y0, y0], "w-", lw=2, solid_capstyle="butt")


def image_ax(ax):
    ax.set_axis_off()
    ax.set_xlim(-0.5, rgb.shape[1] - 0.5)
    ax.set_ylim(rgb.shape[0] - 0.5, -0.5)


def etiquette_sce(numeros):
    return ",".join(str(n + 1) for n in numeros)


# ---------------------------------------------------------------- mise en page (mm)
W, H = 180, 410
fig = plt.figure(figsize=(W * MM, H * MM), dpi=DPI)


def axes_mm(x, y, w, h):
    """Axes place en mm depuis le coin haut-gauche."""
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


cote, ecart = 55, 4.5
x_img = [4 + k * (cote + ecart) for k in range(3)]
y_img = 10
ax_a = axes_mm(x_img[0], y_img, cote, cote)
ax_b = axes_mm(x_img[1], y_img, cote, cote)
ax_c = axes_mm(x_img[2], y_img, cote, cote)
pos_d = (16, 78, 106, 100)
ax_d = axes_mm(*pos_d)
pos_e = (143, 78, 25, 100)                              # zoom sur une SCE de D
ax_e = axes_mm(*pos_e)
ax_f = axes_mm(22, 198, 18, 52)
ax_leg = axes_mm(46, 208, 30, 20)
ax_h = axes_mm(104, 198, 44, 52)                       # G : biais clonal, toutes assemblees
# H : raster du film entier, en N_BANDES bandes empilees
N_BANDES, y_g, h_g, ecart_g = 4, 276, 24, 9
ax_g = [axes_mm(16, y_g + b * (h_g + ecart_g), 160, h_g) for b in range(N_BANDES)]

# A. Brainbow
ax_a.imshow(rgb, interpolation="nearest")
image_ax(ax_a); barre_echelle(ax_a, rgb.shape)
ax_a.set_title("Brainbow", fontsize=7, pad=2)

# B. GCaMP + toutes les ROI
ax_b.imshow(ca, cmap="gray", vmin=0, vmax=1, interpolation="nearest")
for i in range(1, len(cx) + 1):
    x, y = enveloppe(i)
    ax_b.plot(x, y, color=(1, 1, 1, 0.35), lw=0.25)
image_ax(ax_b); barre_echelle(ax_b, ca.shape)
ax_b.set_title(f"GCaMP, {len(cx)} ROIs", fontsize=7, pad=2)

# C. masques de l'assemblee
over = np.repeat(0.55 * ca[:, :, None], 3, axis=2)
set_m = set(membres.tolist())
for i in range(1, len(cx) + 1):
    if i not in set_m:
        x, y = enveloppe(i)
        ax_c.plot(x, y, color=(1, 1, 1, 0.22), lw=0.2)
for m, c in zip(membres, cc):
    over[lab == m] = coul(c, pur)
ax_c.imshow(over, interpolation="nearest", zorder=0)
for m in membres:
    x, y = enveloppe(m)
    ax_c.plot(x, y, color="w", lw=0.45)
image_ax(ax_c); barre_echelle(ax_c, ca.shape)
ax_c.set_title(f"Assembly {a}: {int(D['n_total'])} cells ({int(D['n_colorees'])} labeled)", fontsize=7, pad=2)

# D. traces dF/F0 groupees par couleur
dff = D["dff_fenetre"].astype(float)
tt = vec("t_fenetre")
t0 = float(D["debut_fenetre_s"])
ech = np.percentile(dff.max(axis=1), 75)
pas = 0.75 * ech
groupes = np.r_[0, np.cumsum(cc[1:] != cc[:-1])]
y = np.arange(nM, 0, -1) * pas - groupes * 1.2 * pas
haut = y.max() + 1.2 * pas
# Fenetre longue (> 60 s, v4) : style epure comme la v1 = seulement les SCE de l'assemblee,
# bandes roses, sans numeros ni points. Fenetre courte (v3) : toutes les SCE, numerotees.
EPURE = tt[-1] > 60
larg = 0.5 if EPURE else 0.3                 # largeur des bandes (s)
dx = tt[-1] / 50                             # marge horizontale des etiquettes
fs_d = (len(tt) - 1) / (tt[-1] - tt[0])      # images par seconde
dans = (TRace_s >= t0) & (TRace_s <= t0 + tt[-1])
t_prec, niveau = -1e9, 0
for k in np.where(dans & (PCl[a - 1] > 0 if EPURE else PCl.any(axis=0)))[0]:
    ts = TRace_s[k] - t0
    niveau = (niveau + 1) % 2 if ts - t_prec < 0.8 else 0
    t_prec = ts
    actives = np.where(PCl[:, k])[0]
    de_a = PCl[a - 1, k]
    ax_d.add_patch(Rectangle((ts - larg / 2, y.min() - 0.6 * pas), larg, haut - y.min() + 0.6 * pas,
                             color=("#f4c7c7" if de_a else "0.88"), lw=0, zorder=0))
    if not EPURE:
        ax_d.text(ts, haut + 0.1 * pas + niveau * 0.9 * pas, etiquette_sce(actives), ha="center", va="bottom",
                  fontsize=5.5, fontweight="bold" if de_a else "normal", color="k" if de_a else "0.45")
for i in range(nM):
    ax_d.plot(tt, dff[i] + y[i], color=coul(cc[i]), lw=0.35)
if EPURE:
    # pic de chaque cellule recrutee dans chaque SCE de l'assemblee : point sur la trace
    if "pics_sce_ligne" in D:
        pl, pt = vec("pics_sce_ligne", int) - 1, vec("pics_sce_t")
        pi_ = np.clip(np.round(pt * fs_d).astype(int), 0, len(tt) - 1)
        ax_d.scatter(pt, dff[pl, pi_] + y[pl], s=4, c=[coul(cc[r]) for r in pl], edgecolors="k",
                     linewidths=0.25, zorder=4)
    ax_d.text(tt[-1] * 0.98, haut, f"Assembly {a} SCEs (pink bands)", ha="right", va="bottom",
              fontsize=6, color="0.4")
else:
    # transients detectes : un point au-dessus de la trace
    ri, ti = vec("transients_cellule", int) - 1, vec("transients_t")
    ax_d.scatter(ti, y[ri] + 0.62 * pas, s=3, c=[coul(cc[r]) for r in ri], lw=0, zorder=3)
# vitesse en haut
v = vec("vitesse_fenetre")
y_v = haut + 2.2 * pas
ax_d.plot(tt, y_v + v / max(v.max(), 1e-9) * 2 * pas, color="k", lw=0.5)
ax_d.text(-dx / 2, y_v + 0.5 * pas, "speed", ha="right", va="center", fontsize=6)
# etiquettes des groupes
for g in np.unique(groupes):
    k = np.where(groupes == g)[0]
    ax_d.text(-dx / 2, y[k].mean() + 0.3 * pas, f"{noms[cc[k[0]]]}\n(n={len(k)})", ha="right", va="center",
              fontsize=6, color=coul(cc[k[0]]), linespacing=0.9)
y0 = y.min() - 1.0 * pas
eb = 10 if EPURE else 5                      # barre de temps (s)
ax_d.plot([tt[-1] + dx] * 2, [y0, y0 + 1], "k-", lw=1, solid_capstyle="butt")
ax_d.text(tt[-1] + 1.7 * dx, y0 + 0.5, "1 ΔF/F$_0$", rotation=90, va="center", ha="left", fontsize=6)
ax_d.plot([tt[-1] - eb, tt[-1]], [y0 - 0.5 * pas] * 2, "k-", lw=1, solid_capstyle="butt")
ax_d.text(tt[-1] - eb / 2, y0 - 0.9 * pas, f"{eb} s", ha="center", va="top", fontsize=6)
ax_d.set_xlim(-0.2, tt[-1] + 3.3 * dx)
ax_d.set_ylim(y0 - 2.5 * pas, y_v + 2.2 * pas)
ax_d.set_axis_off()

# E. zoom sur la SCE de D qui recrute le plus de membres (marquee d'un triangle dans D)
t_zoom_film, n_rec_z, _, t_zoom_D = dessiner_zoom(ax_e, D, titre_court=True)
ax_d.plot(t_zoom_D, haut + 0.2 * pas, "v", color="k", ms=3, clip_on=False)
print(f"Zoom E : SCE a {t_zoom_film:.1f} s du film, {n_rec_z} membres recrutes")

# H. raster du film entier (toutes les cellules des assemblees)
R = preparer(D)
L_g = np.ceil(R["duree"] / N_BANDES)
for b, ax in enumerate(ax_g):
    dessiner_bande(ax, R, b * L_g, min(R["duree"], (b + 1) * L_g), L_g, avec_speed=(b == 0),
                   avec_xlabel=(b == N_BANDES - 1), taille_pt=0.35, fs_num=3.5, fs_lab=5)
txt_g = fig.text(6 / W, 1 - (y_g + N_BANDES * (h_g + ecart_g) / 2) / H, "Cells, by assembly", rotation=90,
         va="center", ha="center", fontsize=6)

# F. composition : assemblee contre champ (barres verticales empilees)
comp = np.vstack([D["comp_asm"], D["comp_champ"]]).astype(float)
n_comp = comp.sum(axis=1)
comp = 100 * comp / n_comp[:, None]
bas = np.zeros(2)
for code in ordre[ordre <= 6]:
    ax_f.bar([0, 1], comp[:, code - 1], bottom=bas, width=0.75, color=coul(code), lw=0)
    bas += comp[:, code - 1]
ax_f.set_xticks([0, 1])
ax_f.set_xticklabels([f"Asm. {a}\n(n={int(n_comp[0])})", f"Field\n(n={int(n_comp[1])})"], fontsize=6)
ax_f.set_ylim(0, 100); ax_f.set_xlim(-0.55, 1.55)
ax_f.set_ylabel("% of labeled cells")
ax_f.spines[["top", "right"]].set_visible(False)
p = float(D["p_minp"])
m_, e_ = f"{p:.0e}".split("e")
ax_f.text(0.5, 103, f"p = {m_}×10$^{{{int(e_)}}}$", ha="center", va="bottom", fontsize=6)
ax_f.plot([0, 0, 1, 1], [100.5, 102, 102, 100.5], color="k", lw=0.5, clip_on=False)

# legende des couleurs
ax_leg.set_axis_off()
ax_leg.set_xlim(0, 1); ax_leg.set_ylim(len(ordre), 0)
for k, code in enumerate(ordre):
    ax_leg.add_patch(Rectangle((0.02, k + 0.2), 0.12, 0.6, color=coul(code), lw=0))
    ax_leg.text(0.2, k + 0.5, noms[code], va="center", fontsize=6)

# G. biais clonal de toutes les assemblees testables (A108) : observe contre hasard, par animal
anim_h = [str(x).strip() for x in np.atleast_1d(D["H_animaux"])]
k_h, n_h, att_h = vec("H_n_sig", int), vec("H_n_test", int), vec("H_attendu")
obs_h = 100 * k_h / n_h
for i in range(len(anim_h)):
    ax_h.plot([0, 1], [att_h[i], obs_h[i]], color="0.72", lw=0.6, zorder=1)
    ax_h.scatter([1], [obs_h[i]], s=6, color="0.6", lw=0, zorder=2)
# etiquettes des animaux, ecartees si trop proches
ordre_h = np.argsort(obs_h)
y_lab, y_prec = {}, -1e9
for i in ordre_h:
    y_lab[i] = max(obs_h[i], y_prec + 3.2); y_prec = y_lab[i]
for i in range(len(anim_h)):
    ax_h.text(1.08, y_lab[i], f"{anim_h[i]} ({k_h[i]}/{n_h[i]})", va="center", fontsize=5, color="0.25")
rng_h = np.random.default_rng(1)                        # IC : reechantillonnage des animaux
tirs = rng_h.integers(0, len(anim_h), size=(5000, len(anim_h)))
boot = 100 * k_h[tirs].sum(1) / n_h[tirs].sum(1)
ic_h = np.percentile(boot, [2.5, 97.5])
obs_tot, att_tot = 100 * k_h.sum() / n_h.sum(), float(D["H_attendu_tot"])
BLEU = "#2e6db4"
ax_h.plot([0, 1], [att_tot, obs_tot], color=BLEU, lw=1.6, zorder=3)
ax_h.plot([1, 1], ic_h, color=BLEU, lw=1.6, zorder=3)
ax_h.scatter([0, 1], [att_tot, obs_tot], s=28, marker="D", color=BLEU, edgecolors="w", linewidths=0.5, zorder=4)
p_h = float(D["H_p_glmm"])
ax_h.text(0.5, 0.97, "GLMM p < 0.001" if p_h < 0.001 else f"GLMM p = {p_h:.3f}", transform=ax_h.transAxes,
          ha="center", va="top", fontsize=6)
ax_h.set_xticks([0, 1]); ax_h.set_xticklabels(["chance", "observed"], fontsize=6)
ax_h.set_xlim(-0.3, 1.9); ax_h.set_ylim(0, max(60, obs_h.max() + 8))
ax_h.set_ylabel(f"% testable assemblies, p$_{{minP}}$ < {float(D['H_alpha']):g}", fontsize=6)
ax_h.tick_params(labelsize=6)
ax_h.spines[["top", "right"]].set_visible(False)
ax_h.spines["bottom"].set_bounds(0, 1)
ax_h.set_title(f"All assemblies: {n_h.sum()} testable, {len(anim_h)} animals", fontsize=6, pad=3)
print(f"G : {k_h.sum()}/{n_h.sum()} = {obs_tot:.1f} % contre {att_tot:.2f} % ; IC animaux {ic_h[0]:.1f}-{ic_h[1]:.1f} %")

# lettres : majuscules, au-dessus du coin haut-gauche de chaque panneau
def lettre(nom, x, y_):
    return fig.text(x / W, 1 - y_ / H, nom, fontsize=11, fontweight="bold", va="bottom", ha="left")


lettres = {
    "A": lettre("A", x_img[0] - 3, y_img - 4), "B": lettre("B", x_img[1] - 3, y_img - 4),
    "C": lettre("C", x_img[2] - 3, y_img - 4), "D": lettre("D", 2, pos_d[1] - 3),
    "E": lettre("E", 126, pos_d[1] - 3), "F": lettre("F", 2, 192),
    "G": lettre("G", 86, 192),
    "H": lettre("H", 2, y_g - 7),
}

# ---------------------------------------------------------------- exports
base = os.path.join(DOSSIER, f"figure2_montage_{VERSION}")
fig.savefig(base + ".png", dpi=DPI, facecolor="w")
fig.savefig(base + ".pdf", facecolor="w")

calques = [
    ("A_brainbow", [ax_a]), ("B_gcamp", [ax_b]), ("C_assembly_masks", [ax_c]),
    ("D_traces", [ax_d]), ("E_zoom_sce", [ax_e]), ("F_composition", [ax_f, ax_leg]),
    ("G_clonal_bias", [ax_h]), ("H_raster_film", ax_g + [txt_g]),
] + [(f"lettre_{k}", [t]) for k, t in lettres.items()]
tous = [art for _, arts in calques for art in arts]


def montrer(visibles):
    for art in tous:
        art.set_visible(art in visibles)


# panneaux seuls (sans lettre)
for nom, arts in calques[:8]:
    montrer(arts)
    fond = "k" if nom[0] in "ABC" else "w"
    for ext, dpi in ((".png", 600), (".pdf", None)):
        fig.savefig(os.path.join(DOSSIER, f"panneau_{nom}_{VERSION}{ext}"), dpi=dpi or DPI, facecolor=fond,
                    bbox_inches="tight", pad_inches=0.02)


def rendu(visibles, fond):
    montrer(visibles)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=DPI, facecolor="w" if fond else "none", transparent=not fond)
    buf.seek(0)
    return np.array(Image.open(buf).convert("RGBA"))


couches = [(nom, rendu(arts, False)) for nom, arts in calques]
fusion = rendu(tous, True)
montrer(tous)


def ecrire_psd(chemin, fusion, couches, dpi):
    """PSD RVB 8 bits : fond blanc + un calque RGBA par element (donnees brutes, sans compression)."""
    h, w = fusion.shape[:2]
    couches = [("fond", np.full((h, w, 4), 255, np.uint8))] + couches   # le premier = le calque du bas
    couches = [(n, img) for n, img in couches if img[:, :, 3].any()]

    def pascal(nom, multiple):
        b = nom.encode("ascii", "replace")[:255]
        s = bytes([len(b)]) + b
        return s + b"\0" * ((-len(s)) % multiple)

    enregs, donnees = b"", b""
    for nom, img in couches:
        lig_, col_ = np.nonzero(img[:, :, 3])
        t, b_, g, d = lig_.min(), lig_.max() + 1, col_.min(), col_.max() + 1
        sous = img[t:b_, g:d]
        n = (b_ - t) * (d - g)
        canaux = [(-1, sous[:, :, 3]), (0, sous[:, :, 0]), (1, sous[:, :, 1]), (2, sous[:, :, 2])]
        r = struct.pack(">4iH", t, g, b_, d, 4)
        for cid, _ in canaux:
            r += struct.pack(">hI", cid, 2 + n)
        r += b"8BIMnorm" + struct.pack(">BBBB", 255, 0, 0, 0)
        extra = struct.pack(">II", 0, 0) + pascal(nom, 4)
        r += struct.pack(">I", len(extra)) + extra
        enregs += r
        for _, ch in canaux:
            donnees += struct.pack(">H", 0) + np.ascontiguousarray(ch).tobytes()
    info = struct.pack(">h", len(couches)) + enregs + donnees
    if len(info) % 2:
        info += b"\0"
    couche_masque = struct.pack(">I", len(info)) + info + struct.pack(">I", 0)
    res = struct.pack(">IHHIHH", dpi << 16, 1, 1, dpi << 16, 1, 1)    # ResolutionInfo (1005)
    ressources = b"8BIM" + struct.pack(">H", 1005) + b"\0\0" + struct.pack(">I", len(res)) + res
    with open(chemin, "wb") as f:
        f.write(b"8BPS" + struct.pack(">H6sHIIHH", 1, b"\0" * 6, 3, h, w, 8, 3))
        f.write(struct.pack(">I", 0))                                      # mode couleur
        f.write(struct.pack(">I", len(ressources)) + ressources)
        f.write(struct.pack(">I", len(couche_masque)) + couche_masque)
        f.write(struct.pack(">H", 0))                                      # image fusionnee, brute
        for c in range(3):
            f.write(np.ascontiguousarray(fusion[:, :, c]).tobytes())


ecrire_psd(base + ".psd", fusion, couches, DPI)
print(f"Ecrit : {base}.png / .pdf / .psd ({fusion.shape[1]}x{fusion.shape[0]} px, {len(couches) + 1} calques)")
