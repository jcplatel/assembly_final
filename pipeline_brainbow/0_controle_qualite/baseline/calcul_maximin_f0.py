"""Ligne de base de normalize_traces_261126.py (Anaïs) SANS 'sliding', pour
comparer_f0_anais.m (1er déc. 2026) : detrend='maximin' (60 s), normalization='constant'.

python calcul_maximin_f0.py entree.mat sortie.mat
entree.mat : F, bad, excl (cellules {n x 1}), fs (n,)
sortie.mat : F0m {n x 1} (maximin), mu (n,), sigma (n,) ; ligne de base = F0m + mu.
"""
import os
import sys

import numpy as np
from scipy.io import loadmat, savemat

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')))
from normalize_traces_261126 import normalize  # noqa: E402

e = loadmat(sys.argv[1], squeeze_me=True)
F0m, mus, sig = [], [], []
for x, b, ex, fs in zip(np.atleast_1d(e['F']), np.atleast_1d(e['bad']), np.atleast_1d(e['excl']),
                        np.atleast_1d(e['fs'])):
    _, f0, mu, s = normalize(np.asarray(x, float).ravel(), float(fs), detrend='maximin',
                             normalization='constant', bad_frames=np.asarray(b, bool).ravel(),
                             exclude_frames=np.asarray(ex, bool).ravel())
    F0m.append(f0[0].reshape(1, -1))
    mus.append(mu[0])
    sig.append(s[0])
out = np.empty((len(F0m), 1), dtype=object)
for i, f in enumerate(F0m):
    out[i, 0] = f
savemat(sys.argv[2], {'F0m': out, 'mu': np.array(mus), 'sigma': np.array(sig)})
print(f'{len(F0m)} traces -> {sys.argv[2]}')
