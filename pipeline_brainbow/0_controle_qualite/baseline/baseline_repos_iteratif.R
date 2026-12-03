# Ligne de base F0 estimée sur les images de REPOS seulement, interpolée pendant
# la course. Traduction R de baseline_repos_iteratif.m (v4, 1er déc. 2026), mêmes
# réglages par défaut. R de base uniquement (aucun paquet).
# NON TESTÉE : R n'était pas installé sur la machine d'analyse au moment de
# l'écriture. À comparer à MATLAB avant usage.
#
#   source("baseline_repos_iteratif.R")
#   res <- baseline_repos_iteratif(F, repos, fs)
#   res$F0, res$sig, res$garde
#
# F      matrice (cellules x images) ou vecteur (images) de fluorescence brute
# repos  logique (images) : TRUE = repos (WinRest de preprocessing_7 : hors course
#        et hors bad frames élargies)
# fs     fréquence d'acquisition (Hz)
# fenetre_s   largeur de la fenêtre glissante (60 s)
# pas_s       pas entre ancrages (5 s)
# marge_s     images de repos retirées de chaque côté d'une course ou d'une bad
#             frame (2 s)
# min_garde_s ancrage ignoré (puis interpolé) si moins de ce temps est gardé (10 s)
# lissage     nombre d'ancrages de la médiane glissante finale (5 = 25 s)
# ouverture_s min puis max glissants des ancrages (120 s ; 0 = aucune)
# Sorties : F0 (cellules x images) ; sig (cellules x images), σ du bruit, constant
# par cellule ; garde (cellules x images), images de repos utilisées au moins une fois.
#
# Méthode :
# 1. repos réduit de marge_s de chaque côté des images hors repos ;
# 2. σ par cellule = 1,4826 * MAD(différences image à image au repos) / √2 ;
# 3. ancrages tous les pas_s ; dans la fenêtre de fenetre_s centrée, images de
#    repos seulement : départ au percentile 10, puis m = médiane des images dans
#    [m - 3σ, m + 3σ] jusqu'à stabilité (pics et creux d'artefact exclus) ;
# 4. ancrage ignoré s'il garde moins de min_garde_s, puis interpolé ;
# 5. ouverture (min puis max glissants sur ouverture_s), médiane glissante ;
# 6. interpolation linéaire entre ancrages, valeur constante avant le premier et
#    après le dernier.

baseline_repos_iteratif <- function(F, repos, fs, fenetre_s = 60, pas_s = 5, marge_s = 2,
                                    min_garde_s = 10, lissage = 5, ouverture_s = 120) {
  if (is.null(dim(F))) F <- matrix(F, nrow = 1)
  storage.mode(F) <- "double"
  nc <- nrow(F); nz <- ncol(F)
  repos <- as.logical(repos)
  if (marge_s > 0) {
    m_img <- round(marge_s * fs)
    repos <- repos & !(.mov(matrix(as.numeric(!repos), 1), m_img, m_img, max)[1, ] > 0)
  }

  d <- F[, -1, drop = FALSE] - F[, -nz, drop = FALSE]
  d[, !(repos[-nz] & repos[-1])] <- NA
  s_glob <- 1.4826 * apply(abs(d), 1, median, na.rm = TRUE) / sqrt(2)

  demi <- floor(fs * fenetre_s / 2)
  pas <- max(1, floor(fs * pas_s))
  centres <- unique(c(seq(1, nz, by = pas), nz))
  n_min <- round(min_garde_s * fs)
  A <- matrix(NA_real_, nc, length(centres))
  garde <- matrix(FALSE, nc, nz)
  for (k in seq_along(centres)) {
    idx <- max(1, centres[k] - demi):min(nz, centres[k] + demi)
    idx <- idx[repos[idx]]
    if (length(idx) < n_min) next
    X <- F[, idx, drop = FALSE]
    # type = 5 : même définition que prctile de MATLAB
    m <- apply(X, 1, quantile, probs = 0.10, type = 5, names = FALSE)
    for (it in 1:30) {
      dedans <- X >= m - 3 * s_glob & X <= m + 3 * s_glob
      Xk <- X; Xk[!dedans] <- NA
      m2 <- apply(Xk, 1, median, na.rm = TRUE)
      stable <- all(abs(m2 - m) < 0.01 * s_glob | is.na(m2))
      m <- m2
      if (stable) break
    }
    m[rowSums(dedans) < n_min] <- NA
    A[, k] <- m
    garde[, idx] <- garde[, idx] | (dedans & !is.na(m))
  }

  # trous : interpolation linéaire, valeur la plus proche aux bords
  for (i in seq_len(nc)) {
    ok <- !is.na(A[i, ])
    if (sum(ok) == 1) A[i, ] <- A[i, ok]
    else if (any(ok)) A[i, ] <- approx(which(ok), A[i, ok], seq_along(centres), rule = 2)$y
  }
  # ouverture : enlève les bosses plus courtes que ouverture_s (queues de GCaMP)
  if (ouverture_s > 0) {
    ko <- max(1, round(ouverture_s / pas_s)) + 1
    A <- .mov(.mov(A, ko %/% 2, (ko - 1) %/% 2, min), ko %/% 2, (ko - 1) %/% 2, max)
  }
  if (lissage > 1) {
    A <- .mov(A, lissage %/% 2, (lissage - 1) %/% 2, function(v) median(v, na.rm = TRUE))
  }

  F0 <- matrix(NA_real_, nc, nz)
  for (i in seq_len(nc)) {
    ok <- !is.na(A[i, ])
    if (sum(ok) == 1) F0[i, ] <- A[i, ok]
    else if (any(ok)) F0[i, ] <- approx(centres[ok], A[i, ok], 1:nz, rule = 2)$y
  }
  list(F0 = F0, sig = matrix(s_glob, nc, nz), garde = garde)
}

# fenêtre glissante par ligne, tronquée aux bords (comme movmin, movmax, movmedian
# de MATLAB) ; avant / après = nombre d'éléments de chaque côté
.mov <- function(x, avant, apres, f) {
  n <- ncol(x)
  out <- matrix(NA_real_, nrow(x), n)
  for (j in seq_len(n)) {
    out[, j] <- apply(x[, max(1, j - avant):min(n, j + apres), drop = FALSE], 1, f)
  }
  out
}
