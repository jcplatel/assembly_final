"""Ligne de base F0 estimée sur les images de REPOS seulement, interpolée pendant
la course. Traduction Python de baseline_repos_iteratif.m (v4, 1er déc. 2026),
mêmes réglages par défaut et mêmes résultats (à l'arrondi près).

    F0, sig, garde = baseline_repos_iteratif(F, repos, fs, **opts)

F      tableau (cellules, images) ou (images,) de fluorescence brute
repos  booléen (images,) : True = repos (WinRest de preprocessing_7 : hors course
       et hors bad frames élargies)
fs     fréquence d'acquisition (Hz)
opts   fenetre_s   largeur de la fenêtre glissante (60 s)
       pas_s       pas entre ancrages (5 s)
       marge_s     images de repos retirées de chaque côté d'une course ou d'une
                   bad frame (2 s)
       min_garde_s ancrage ignoré (puis interpolé) si moins de ce temps est gardé (10 s)
       lissage     nombre d'ancrages de la médiane glissante finale (5 = 25 s)
       ouverture_s min puis max glissants des ancrages (120 s ; 0 = aucune)
Sorties : F0 (cellules, images) ; sig (cellules, images), σ du bruit, constant par
cellule ; garde (cellules, images), images de repos utilisées au moins une fois.

Méthode :
1. repos réduit de marge_s de chaque côté des images hors repos ;
2. σ par cellule = 1,4826 * MAD(différences image à image au repos) / √2 ;
3. ancrages tous les pas_s ; dans la fenêtre de fenetre_s centrée, images de
   repos seulement : départ au percentile 10, puis m = médiane des images dans
   [m - 3σ, m + 3σ] jusqu'à stabilité (pics et creux d'artefact exclus) ;
4. ancrage ignoré s'il garde moins de min_garde_s, puis interpolé ;
5. ouverture (min puis max glissants sur ouverture_s), médiane glissante ;
6. interpolation linéaire entre ancrages, valeur constante avant le premier et
   après le dernier.
"""
import numpy as np


def baseline_repos_iteratif(F, repos, fs, fenetre_s=60., pas_s=5., marge_s=2.,
                            min_garde_s=10., lissage=5, ouverture_s=120.):
    F = np.atleast_2d(np.asarray(F, float))
    nc, nz = F.shape
    repos = np.asarray(repos, bool).ravel().copy()
    if marge_s > 0:
        m_img = int(round(marge_s * fs))
        repos &= ~(_mov(~repos, m_img, m_img, np.max) > 0)

    d = np.diff(F, axis=1)
    d[:, ~(repos[:-1] & repos[1:])] = np.nan
    s_glob = 1.4826 * np.nanmedian(np.abs(d), axis=1) / np.sqrt(2)
    s_col = s_glob[:, None]

    demi = int(np.floor(fs * fenetre_s / 2))
    pas = max(1, int(np.floor(fs * pas_s)))
    centres = np.unique(np.r_[np.arange(0, nz, pas), nz - 1])
    n_min = int(round(min_garde_s * fs))
    A = np.full((nc, len(centres)), np.nan)
    garde = np.zeros((nc, nz), bool)
    for k, c in enumerate(centres):
        idx = np.arange(max(0, c - demi), min(nz - 1, c + demi) + 1)
        idx = idx[repos[idx]]
        if idx.size < n_min:
            continue
        X = F[:, idx]
        m = _prctile(X, 10)
        for _ in range(30):
            dedans = (X >= m - 3 * s_col) & (X <= m + 3 * s_col)
            with np.errstate(all='ignore'):
                m2 = np.nanmedian(np.where(dedans, X, np.nan), axis=1, keepdims=True)
            stable = np.all((np.abs(m2 - m) < 0.01 * s_col) | np.isnan(m2))
            m = m2
            if stable:
                break
        m[dedans.sum(axis=1) < n_min] = np.nan
        A[:, k] = m[:, 0]
        garde[:, idx] |= dedans & ~np.isnan(m)

    # trous : interpolation linéaire, valeur la plus proche aux bords
    for i in range(nc):
        ok = ~np.isnan(A[i])
        if ok.any():
            A[i] = np.interp(np.arange(len(centres)), np.flatnonzero(ok), A[i, ok])
    # ouverture : enlève les bosses plus courtes que ouverture_s (queues de GCaMP)
    if ouverture_s > 0:
        ko = max(1, int(round(ouverture_s / pas_s))) + 1
        A = _mov(_mov(A, *_demi(ko), np.min), *_demi(ko), np.max)
    if lissage > 1:
        A = _mov(A, *_demi(lissage), np.nanmedian)

    F0 = np.full((nc, nz), np.nan)
    for i in range(nc):
        ok = ~np.isnan(A[i])
        if ok.any():      # np.interp garde la valeur du bord avant / après les ancrages
            F0[i] = np.interp(np.arange(nz), centres[ok], A[i, ok])
    sig = np.repeat(s_col, nz, axis=1)
    return F0, sig, garde


# --- équivalents des fonctions MATLAB ---------------------------------------------
def _prctile(X, p):
    """prctile de MATLAB par ligne (positions (i - 0,5) / n, bornes = min / max)."""
    Xs = np.sort(X, axis=1)
    n = Xs.shape[1]
    pos = np.clip(p / 100 * n - 0.5, 0, n - 1)
    lo = int(np.floor(pos))
    hi = min(lo + 1, n - 1)
    return (Xs[:, lo] + (pos - lo) * (Xs[:, hi] - Xs[:, lo]))[:, None]


def _demi(k):
    """Fenêtre de k éléments comme movmin(x, k) de MATLAB : (avant, après)."""
    return k // 2, (k - 1) // 2


def _mov(x, avant, apres, f):
    """Fenêtre glissante le long du dernier axe, tronquée aux bords (comme movmin,
    movmax, movmedian de MATLAB)."""
    x = np.asarray(x, float)
    vec = x.ndim == 1
    x2 = np.atleast_2d(x)
    n = x2.shape[1]
    out = np.empty(x2.shape)
    for j in range(n):
        out[:, j] = f(x2[:, max(0, j - avant):min(n, j + apres + 1)], axis=1)
    return out[0] if vec else out
