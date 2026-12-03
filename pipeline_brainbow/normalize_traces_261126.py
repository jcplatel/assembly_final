"""Noise normalisation of calcium traces:  zF = (F - F0 - mu) / sigma.

Self-contained (numpy + scipy). Version of 2026-11-26.

Changes since the previous version (normalize_traces_261125.py):
  - maximin Gaussian smoothing in FRAMES (smooth_frames=10, suite2p default)
    instead of 1 s; identical at ~10 Hz, less smoothing at higher frame rates.
  - new exclude_frames (--exclude): frames ignored for mu / sigma only (e.g.
    running), NOT interpolated before maximin. bad_frames unchanged (ignored
    and interpolated). Without exclude_frames, calls work as before.
  - suite2p credited for the maximin baseline.
  - sigma from differences x[t+k] - x[t] with k = round(LAG_S * fs), LAG_S = 0.1 s
    (k = 1 at ~10 Hz, as before; less underestimate on autocorrelated noise at
    higher frame rates: sigma / true quiet-noise SD 0.91 -> 1.00 on 9 CASCADE datasets).
  - new normalization='trend' (testing): slow mu(t) and sigma(t) for long recordings
    whose noise changes (e.g. bleaching); returns sigma as (cells, frames).

Credit: the maximin baseline is the one of suite2p (Pachitariu et al., 2017,
https://github.com/MouseLand/suite2p, extraction/dcnv.py), reimplemented here with
its default parameters: window win_baseline = 60 s, Gaussian smoothing
sig_baseline = 10 frames.

What is estimated
-----------------
Model assumption: outside transients, a trace is assumed to be stationary
Gaussian noise of constant SD around a slowly varying baseline:
    F(t) = F0(t) + ε(t),   ε(t) ~ N(mu, sigma)   (same distribution at every t)
  F0(t)  estimate of the slow baseline: the detrending (maximin, your own, or
         none), plus the sliding estimate if normalization='sliding'. The
         sliding estimate is CENTRED on the noise by construction; maximin
         sits BELOW the noise floor.
  mu     estimator of the MEAN of the noise ε = F - F0 (constant):
         corrects the offset left by F0. mu = 0 with 'sliding' (already
         centred: measured residual ~0.02 sigma). With maximin (60 s) mu > 0
         and varies between traces: median +0.31 sigma (10-90 %: +0.22 to
         +0.40, extremes +0.03 to +0.55) over 233 experimental cells.
  sigma  estimator of the STANDARD DEVIATION of the noise ε.
Both are estimated robustly, ignoring the frames that contain transients
(activity only adds fluorescence, so it sits in the upper tail).
Under this assumption zF = (F - F0 - mu) / sigma is in units of the noise:
zF ~ N(0, 1) outside transients, and a detection threshold zF > alpha means
"alpha noise SDs above the noise-centred baseline F0 + mu".
Note: in dF/F conventions F0 usually denotes the floor of the trace (like
maximin). Here a 'sliding' F0 is the centre of the noise, not its floor.

Two choices:  normalize(F, fs, detrend=..., normalization=...)
--------------------------------------------------------------
1. detrend        remove a slow trend first
     'maximin'    suite2p maximin (window win_s, 60 s), default. Below the
                  noise floor.
     None         nothing: F is already detrended by your own method
                  (F - F0 or dF/F), or has no slow trend
     array        your own F0 (same shape as F), subtracted here
2. normalization  estimate mu and sigma, zF = (F - F0 - mu) / sigma
     'sliding'    2-in-1: the noise mean is estimated in sliding windows that
                  adapt to activity (2.5 s ... 160 s) and interpolated; it is
                  added to F0 (so mu = 0) and also removes the remaining
                  drift. sigma estimated once on the whole trace.
                  ~0.1-0.6 s per trace.
     'constant'   constant mu and sigma, default. Fast (~5 ms). Needs a trace
                  with no slow drift left after step 1.
     'trend'      (testing) slow mu(t) AND sigma(t): 'constant' in 240-s windows every
                  30 s, then a polynomial trend in time (degree 0-3 by BIC; a stable
                  trace gets degree 0 = 'constant'). For long recordings where the
                  noise level changes (bleaching). ~25 ms per 20-min trace at 10 Hz.
                  On 20-min surrogates with a 60 % signal loss: sigma error 6 % vs 18 %
                  for 'constant', false detections stable in time. Needs traces longer
                  than one window to differ from 'constant'.
     'sliding' works well on ground truth (numbers below) but may still need
     some adjustments: on experimental traces its F0(t) can look wobbly where
     activity is dense. Look at F0 on a few traces before relying on it.

Classical configurations
  detrend='maximin', normalization='constant'   default: fast, simple
  detrend=None or <your F0>, normalization='constant'
                                                your own detrending, fast
  detrend=None,      normalization='sliding'    raw F, detrend and normalise
                                                in one step
  detrend='maximin', normalization='sliding'    same accuracy, a bit more
                                                robust to strong drifts

Evidence (ground truth, median over 9 CASCADE datasets of the local centring
error on quiet periods):
  sliding                     0.10 sigma
  maximin 60 s + sliding      0.10 sigma; on synthetic drifts its P95 error
                              is about 20 % lower than sliding alone
  maximin 60 s + constant     0.21 sigma (0.17 with the best maximin window
                              chosen per dataset)
With 'sliding' the maximin window hardly matters (best window per dataset:
0.09 sigma); 5 s makes F0 follow the noise and is not recommended.
Cost of 'sliding': its F0(t) is a bit noisier (about 0.1 sigma jitter) where
there is no drift. With 'constant', mu is needed: without it the zF of maximin
(60 s) is off by -0.06 to +0.37 sigma depending on the dataset (median per
dataset; +0.09 to +0.37 for 9 of 10 datasets).

How mu and sigma are estimated
------------------------------
  sigma0  MAD of frame-to-frame differences / sqrt(2): insensitive to drift.
          Always computed on the whole trace (never per window).
  centre  median iterated with rejection of the frames above P95 of the noise
          (activity only adds fluorescence), started at the 15th percentile.
  sigma   sigma0 recomputed on the frames below centre + z90 * sigma0, corrected
          for that truncation. Why: transient rises inflate sigma0 (+2 % on
          typical traces, up to +10 % on very active ones, vs quiet-period GT).
          Whole trace, once: short windows would make sigma noisy.
  mu      median of the frames in [P1, P90) of the noise around the centre,
          corrected for that truncation, on the whole trace (after F0).
          normalization='sliding': the same estimate in each window gives
          the sliding part of F0(t) (interpolated between windows); mu = 0.

Parameters: what to set, what to keep
-------------------------------------
To SET for your data (not tuning, just facts about the recording):
  fs          frame rate (Hz). Windows are in seconds and scale with fs, except the
              maximin Gaussian smoothing, in frames as in suite2p (smooth_frames).
  bad_frames      frames with artefacts (motion, bad field of view): ignored for the
                  estimates AND interpolated before the maximin filter.
  exclude_frames  frames to ignore for the estimates only (e.g. running): real
                  signal, so NOT interpolated before the maximin filter.
  Both still get a zF value.

The ONLY dataset-dependent choice: the maximin window (detrend='maximin', win_s).
  With normalization='constant' it matters: the best window varied (5, 20 or
  60 s depending on the dataset) and no single value was best everywhere.
  With normalization='sliding' it hardly matters (60 s is fine), and you can
  skip the maximin altogether.

KEEP everything else (the UPPER-CASE constants below): they are meant to work
as they are across datasets. They were chosen on 10 ground-truth datasets
(CASCADE: different indicators, frame rates and cell types) and checked on one
experimental session. With them, sigma is within about 5 % of the SD of
ground-truth quiet periods on every dataset (median per dataset), and the
sliding F0 was the best-centred baseline on 8 of the 10 datasets.
ANCHOR_STEP_S and smooth_frames are design choices that were not varied.
Note: the figures above were obtained with a maximin smoothing of ~1 s (10
frames at 10.2 Hz, i.e. more frames at higher frame rates), not re-measured
with 10 frames at every frame rate.

Usage
-----
  python normalize_traces_261126.py F.npy --fs 30 [--detrend maximin|none]
                             [--normalization constant|sliding|trend]
                             [--bad bad_frames.npy] [--exclude exclude_frames.npy]
                             [--out zF.npz]

  F.npy           array (cells, frames): raw (or neuropil-corrected) fluorescence,
                  or already detrended traces
  bad_frames.npy      optional boolean array (frames,): artefact frames, ignored for
                      the estimates and interpolated before the maximin.
  exclude_frames.npy  optional boolean array (frames,): frames ignored for the
                      estimates only (e.g. running). All frames still get a zF value.
  output .npz     zF, F0 (cells, frames), mu, sigma (cells,); (cells, frames) with trend

or from Python:
  from normalize_traces_261126 import normalize
  zF, F0, mu, sigma = normalize(F, fs, detrend='maximin', normalization='constant',
                                bad_frames=bad, exclude_frames=running)
"""
import argparse

import numpy as np
from scipy.ndimage import gaussian_filter1d, maximum_filter1d, minimum_filter1d
from scipy.optimize import brentq
from scipy.special import log_ndtr, ndtri

# --- estimator constants: KEEP (validated across datasets, see header) ---------
P_ITER = 95            # upper rejection during the centre iteration
P_MASK = 90            # one-sided mask for sigma
P_LOW, P_HIGH = 1, 90  # interval used for the final mu
START_Q = .15          # starting quantile of the iteration
MIN_FRAMES = 30
CENTRE_OFFSET = -0.07270340089593696      # fixed point of the P95-clipped median, N(0,1)
SIGMA_MASK_FACTOR = 1.1984682024155522    # truncation correction of the masked MAD
MAD_TO_SD = ndtri(.75)
LAG_S = 0.1            # lag of the differences for sigma (frames = round(LAG_S * fs), >= 1)

# --- slow trend of mu, sigma (normalization='trend', testing) ----------------
TREND_WINDOW_S = 240.
TREND_STEP_S = 30.
TREND_MAX_DEGREE = 3
MIN_PAIRS_PER_WINDOW = 10 * MIN_FRAMES   # each window must keep this many lagged pairs

# --- sliding baseline: KEEP (no per-dataset window to choose) -----------------
ANCHOR_STEP_S = 2.0
WINDOWS_S = (2.5, 5, 10, 20, 40, 80, 160)  # then the whole trace
MIN_BASELINE_S = 2.0   # a window needs >= this much baseline (frames under P95)
TAU = 1.3              # max lower spread vs the trace's typical one (anti-activity)


# =============================================================================
# 1. Baseline F0: maximin (sliding: see 2.)
# =============================================================================
def maximin_baseline(x, fs, bad=None, win_s=60., smooth_frames=10.):
    """Suite2p 'maximin' (credit: suite2p, extraction/dcnv.py): Gaussian smoothing,
    rolling min, rolling max.

    win_s (seconds) is dataset-dependent (best 5-60 s on ground truth).
    smooth_frames: Gaussian sigma in FRAMES, suite2p default (sig_baseline = 10).
    """
    x = _fill(x, bad)
    win = max(1, int(round(win_s * fs)))
    s = gaussian_filter1d(x, max(1e-6, smooth_frames), mode='nearest')
    return maximum_filter1d(minimum_filter1d(s, win, mode='nearest'), win, mode='nearest')


# =============================================================================
# 2. Noise mean and SD (constant mu, sigma; sliding F0(t))
# =============================================================================
def lag_frames(fs):
    return max(1, int(round(LAG_S * fs)))


def diff_sigma(x, ok, lag=1):
    """Robust SD of the noise from differences x[t+lag] - x[t] (both frames ok)."""
    i = np.flatnonzero(ok[:-lag] & ok[lag:])
    if i.size < 3:
        raise ValueError('not enough valid frames')
    d = x[i + lag] - x[i]
    return float(np.median(np.abs(d - np.median(d))) / (MAD_TO_SD * np.sqrt(2)))


def iterated_centre(v, s0):
    """Median of the frames below centre + z95 * sigma0, iterated to convergence."""
    z = ndtri(P_ITER / 100)
    c = float(np.quantile(v, START_Q) + (CENTRE_OFFSET - ndtri(START_Q)) * s0)
    for _ in range(80):
        kept = v[v < c + z * s0]
        if kept.size < MIN_FRAMES:
            raise ValueError('too few frames retained')
        new = float(np.median(kept))
        if new == c:
            return c
        c = new
    return c


def _log_mass(lo, hi):
    """log P(lo < Z < hi), Z ~ N(0, 1), numerically stable."""
    if lo > 0:
        lo, hi = -hi, -lo
    a, b = log_ndtr(hi), log_ndtr(lo)
    return a + np.log1p(-np.exp(b - a)) if b < a else -np.inf


def final_mu(v, c, s):
    """mu such that a Gaussian N(mu, s) truncated to [P1, P90) has the observed median."""
    lo, hi = c + ndtri(P_LOW / 100) * s, c + ndtri(P_HIGH / 100) * s
    kept = v[(v >= lo) & (v < hi)]
    if kept.size < MIN_FRAMES:
        raise ValueError('too few frames in the final interval')
    m = float(np.median(kept))
    a, b = (lo - m) / s, (hi - m) / s
    balance = lambda t: _log_mass(a - t, -t) - _log_mass(-t, b - t)
    span = max(1., abs(a), abs(b))
    while not balance(-span) >= 0 >= balance(span):
        span *= 2
    return m + s * brentq(balance, -span, span, xtol=1e-12)


def noise_constant(x, bad=None, lag=1):
    """Constant noise mean mu and SD sigma of a trace without drift (F - F0); lag in frames."""
    x, ok = _valid(x, bad)
    v = x[ok]
    s0 = diff_sigma(x, ok, lag)
    c = iterated_centre(v, s0)
    s = diff_sigma(x, ok & (x < c + ndtri(P_MASK / 100) * s0), lag) * SIGMA_MASK_FACTOR
    return final_mu(v, c, s), s


def sliding_baseline(x, fs, bad=None):
    """Sliding baseline F0(t), centred on the noise (so mu = 0), and constant sigma.

    Every ANCHOR_STEP_S, take the smallest window of WINDOWS_S that
      - keeps >= MIN_BASELINE_S of frames under the P95 rejection, and
      - whose spread below the centre is <= TAU x the trace's typical spread
        (otherwise the window is full of activity and the centre rides on it);
    estimate the noise mean there; F0(t) = linear interpolation between anchors.
    """
    x, ok = _valid(x, bad)
    n = len(x)
    lag = lag_frames(fs)
    s0 = diff_sigma(x, ok, lag)
    need = max(MIN_FRAMES, MIN_BASELINE_S * fs)
    anchors = np.unique(np.r_[np.arange(0, n, max(1, int(round(ANCHOR_STEP_S * fs)))), n - 1])
    cache = {}

    def fit(a, w):
        """(centre, enough baseline?, lower spread) in the window of w s around anchor a."""
        if w is None:
            lo, hi = 0, n
        else:
            w = min(int(round(w * fs)), n)
            lo = int(np.clip(a - w // 2, 0, n - w))
            hi = lo + w
        if (lo, hi) not in cache:
            v = x[lo:hi][ok[lo:hi]]
            res = None
            if v.size >= need:
                try:
                    c = iterated_centre(v, s0)
                    below = v[v < c]
                    res = (c, (v < c + ndtri(P_ITER / 100) * s0).sum() >= need,
                           float(np.median(c - below)) if below.size else np.inf)
                except ValueError:
                    pass
            cache[lo, hi] = res
        return (lo, hi), cache[lo, hi]

    def choose(max_spread):
        picks = []
        for a in anchors:
            for w in (*WINDOWS_S, None):
                span, res = fit(a, w)
                if res is not None and (w is None or (res[1] and res[2] <= max_spread)):
                    break
            if res is None:
                raise ValueError('no valid window')
            picks.append((res[0], span, res[2]))
        return picks

    first = choose(np.inf)
    picks = choose(TAU * np.percentile([p[2] for p in first if np.isfinite(p[2])], 25))

    centre = np.interp(np.arange(n), anchors, [p[0] for p in picks])
    s = diff_sigma(x, ok & (x < centre + ndtri(P_MASK / 100) * s0), lag) * SIGMA_MASK_FACTOR
    mus = []
    for c, (lo, hi), _ in picks:
        try:
            mus.append(final_mu(x[lo:hi][ok[lo:hi]], c, s))
        except ValueError:
            mus.append(c - CENTRE_OFFSET * s)
    return np.interp(np.arange(n), anchors, mus), s


def _trend(centres, values, n, window, log):
    """Polynomial trend in time, degree 0..TREND_MAX_DEGREE by BIC with n_eff = n / window."""
    y = np.log(values) if log else np.asarray(values, float)
    u = (np.asarray(centres, float) - n / 2) / n
    n_eff = max(n / window, 1.)
    best = None
    for deg in range(0, min(TREND_MAX_DEGREE, len(y) - 1) + 1):
        coef = np.polyfit(u, y, deg)
        bic = n_eff * np.log(max(float(np.mean((np.polyval(coef, u) - y) ** 2)), 1e-300)) \
            + (deg + 1) * np.log(n_eff)
        if best is None or bic < best[0]:
            best = (bic, coef)
    fit = np.polyval(best[1], np.clip((np.arange(n) - n / 2) / n, u.min(), u.max()))
    return np.exp(fit) if log else fit


def window_trend(x, fs, bad=None):
    """Slow mu(t), sigma(t): noise_constant in TREND_WINDOW_S windows every TREND_STEP_S,
    then a polynomial trend in time of mu and log sigma (stable trace -> constant)."""
    x, ok = _valid(x, bad)
    n, lag = len(x), lag_frames(fs)
    w, step = int(round(TREND_WINDOW_S * fs)), max(1, int(round(TREND_STEP_S * fs)))
    if min(w, n) - lag < MIN_PAIRS_PER_WINDOW:
        raise ValueError(f'window too short for a lag of {lag} frames')
    if n <= w:
        m, s = noise_constant(x, ~ok, lag)
        return np.full(n, m), np.full(n, s)
    cen, mus, sig = [], [], []
    for k in range(0, n - w + 1, step):
        m, s = noise_constant(x[k:k + w], ~ok[k:k + w], lag)
        cen.append(k + w / 2)
        mus.append(m)
        sig.append(s)
    return _trend(cen, mus, n, w, False), _trend(cen, sig, n, w, True)


# =============================================================================
# 3. Normalisation
# =============================================================================
DETRENDS = ('maximin', None)          # or an array: your own F0
NORMALIZATIONS = ('constant', 'sliding', 'trend')


def normalize_trace(x, fs, detrend='maximin', normalization='constant', bad=None, win_s=60.,
                    exclude=None):
    """One trace: zF = (x - F0 - mu) / sigma. Returns zF, F0, mu, sigma. See normalize().

    bad: ignored for the estimates and interpolated before maximin; exclude: ignored only.
    """
    x = np.asarray(x, float)
    ignore = _union(bad, exclude, len(x))          # frames left out of mu / sigma
    if detrend is None or (isinstance(detrend, str) and detrend.lower() == 'none'):
        f0 = np.zeros_like(x)
    elif not isinstance(detrend, str):                  # user's own F0
        f0 = np.broadcast_to(np.asarray(detrend, float), x.shape)
    elif detrend == 'maximin':
        f0 = maximin_baseline(x, fs, bad, win_s)
    else:
        raise ValueError(f'detrend must be one of {DETRENDS} or an array, got {detrend!r}')
    if normalization == 'sliding':
        f0_sliding, s = sliding_baseline(x - f0, fs, ignore)
        f0 = f0 + f0_sliding
        return (x - f0) / s, f0, 0., s
    if normalization == 'constant':
        mu, s = noise_constant(x - f0, ignore, lag_frames(fs))
        return (x - f0 - mu) / s, f0, mu, s
    if normalization == 'trend':
        mu, s = window_trend(x - f0, fs, ignore)
        return (x - f0 - mu) / s, f0, mu, s
    raise ValueError(f'normalization must be one of {NORMALIZATIONS}, got {normalization!r}')


def normalize(F, fs, detrend='maximin', normalization='constant', bad_frames=None, win_s=60.,
              exclude_frames=None):
    """Normalise every cell of F by its noise: zF = (F - F0 - mu) / sigma.

    Parameters
    ----------
    F              array (cells, frames) or (frames,): raw, or already detrended
    fs             frame rate in Hz
    detrend        'maximin'  maximin F0 removed first (window win_s), default
                   None       nothing: F already detrended
                   array      your own F0 (same shape as F), removed first
                   ('none' as a string is accepted too)
    normalization  'constant' constant mu and sigma (fast; needs no drift left), default
                   'sliding'  sliding noise mean added to F0 (mu = 0), constant
                              sigma: removes the remaining drift too (may still
                              need adjustments, check F0 visually)
                   'trend'    (testing) slow mu(t), sigma(t) trends of 240-s windows
    bad_frames     optional boolean (frames,), True = artefact: ignored for the estimates
                   and interpolated before the maximin filter
    exclude_frames optional boolean (frames,), True = ignored for the estimates only
                   (e.g. running; not interpolated)
    win_s          maximin window in s (only with detrend='maximin')

    Returns
    -------
    zF, F0 (cells, frames): F0 = full baseline (detrending + sliding part);
    mu, sigma (cells,), or (cells, frames) with normalization='trend'.
    zF = (F - F0 - mu) / sigma.
    Cells where the estimation fails are NaN (a message is printed).
    """
    F = np.atleast_2d(np.asarray(F, float))
    user_f0 = detrend is not None and not isinstance(detrend, str)
    if user_f0:
        detrend = np.broadcast_to(np.atleast_2d(np.asarray(detrend, float)), F.shape)
    zF, base = np.full_like(F, np.nan), np.full_like(F, np.nan)
    shape = F.shape if normalization == 'trend' else (len(F),)
    mu, sigma = np.full(shape, np.nan), np.full(shape, np.nan)
    for i, x in enumerate(F):
        try:
            zF[i], base[i], mu[i], sigma[i] = normalize_trace(
                x, fs, detrend[i] if user_f0 else detrend, normalization, bad_frames, win_s,
                exclude_frames)
        except ValueError as e:
            if 'must be one of' in str(e):
                raise
            print(f'cell {i}: skipped ({e})')
    return zF, base, mu, sigma


# --- helpers -------------------------------------------------------------------
def _valid(x, bad):
    x = np.asarray(x, float)
    ok = np.isfinite(x)
    if bad is not None:
        ok &= ~np.asarray(bad, bool)
    return x, ok


def _union(bad, exclude, n):
    if bad is None and exclude is None:
        return None
    out = np.zeros(n, bool)
    for m in (bad, exclude):
        if m is not None:
            out |= np.asarray(m, bool)
    return out


def _fill(x, bad):
    """Interpolate over bad / non-finite frames (filters cannot skip them)."""
    x, ok = _valid(x, bad)
    if ok.all():
        return x
    return np.interp(np.arange(len(x)), np.flatnonzero(ok), x[ok])


# --- command line: load F.npy, normalise every cell, save zF/F0/mu/sigma -------
def main(argv=None):
    import sys
    argv = sys.argv[1:] if argv is None else argv
    if not argv:            # run without arguments (e.g. F5 in Spyder): no error, just how to use it
        print('normalize_traces_261126: functions loaded. From Python:\n'
              "    zF, F0, mu, sigma = normalize(F, fs, detrend='maximin', normalization='constant')\n"
              'From a terminal:\n'
              '    python normalize_traces_261126.py F.npy --fs 30 [--detrend maximin|none] '
              '[--normalization constant|sliding|trend]')
        return
    # Command-line interface (argparse): each add_argument declares an option of
    #   python normalize_traces_261126.py F.npy --fs 30 --detrend maximin ...
    # parse_args reads them and they are passed to normalize(). Not needed from
    # Python / Spyder: import the module and call normalize() directly.
    p = argparse.ArgumentParser(description='Noise normalisation zF = (F - F0 - mu) / sigma')
    p.add_argument('traces', help='.npy array (cells, frames)')
    p.add_argument('--fs', type=float, required=True, help='frame rate (Hz)')
    p.add_argument('--detrend', choices=('maximin', 'none'), default='maximin',
                   help='maximin: remove maximin F0 first (default); none: F already detrended')
    p.add_argument('--normalization', choices=NORMALIZATIONS, default='constant',
                   help='constant: fast (default); sliding: also removes the remaining drift')
    p.add_argument('--win', type=float, default=60., help='maximin window (s), only with --detrend maximin')
    p.add_argument('--bad', help='.npy boolean array (frames,): artefact frames (ignored + interpolated before maximin)')
    p.add_argument('--exclude', help='.npy boolean array (frames,): frames ignored for the estimates only (e.g. running)')
    p.add_argument('--out', default='zF.npz')
    a = p.parse_args(argv)
    F = np.load(a.traces)
    bad = np.load(a.bad) if a.bad else None
    exclude = np.load(a.exclude) if a.exclude else None
    zF, F0, mu, sigma = normalize(F, a.fs, a.detrend, a.normalization, bad, a.win, exclude)
    np.savez(a.out, zF=zF, F0=F0, mu=mu, sigma=sigma)
    print(f'detrend={a.detrend} normalization={a.normalization}: {int(np.isfinite(sigma).reshape(len(sigma), -1).all(1).sum())}/{len(sigma)} cells -> {a.out}')


if __name__ == '__main__':
    main()
