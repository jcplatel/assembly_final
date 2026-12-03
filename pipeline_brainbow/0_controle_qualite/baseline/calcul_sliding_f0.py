"""F0 'sliding' de normalize_traces_261126.py pour comparer_methodes_f0.m (1er déc. 2026).

python calcul_sliding_f0.py entree.mat sortie.mat
entree.mat : F, repos (cellules {n x 1}), fs (n,) ; images hors repos = bad_frames.
sortie.mat : F0s {n x 1} = F0 + mu (mu = 0 en mode sliding), sigma (n,).
"""
import os
import sys

import numpy as np
from scipy.io import loadmat, savemat

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')))
from normalize_traces_261126 import normalize  # noqa: E402

e = loadmat(sys.argv[1], squeeze_me=True)
F0s, sig = [], []
for x, r, fs in zip(np.atleast_1d(e['F']), np.atleast_1d(e['repos']), np.atleast_1d(e['fs'])):
    x = np.asarray(x, float).ravel()
    r = np.asarray(r, bool).ravel()
    _, f0, mu, s = normalize(x, float(fs), detrend=None, normalization='sliding', bad_frames=~r)
    F0s.append((f0[0] + mu[0]).reshape(1, -1))
    sig.append(s[0])
out = np.empty((len(F0s), 1), dtype=object)
for i, f in enumerate(F0s):
    out[i, 0] = f
savemat(sys.argv[2], {'F0s': out, 'sigma': np.array(sig)})
print(f'{len(F0s)} traces -> {sys.argv[2]}')
