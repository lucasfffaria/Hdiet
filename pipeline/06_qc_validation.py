# -*- coding: utf-8 -*-
"""
06_qc_validation.py
-------------------
Step 6: validation of the negative-absorbance diagnostic and of the constrained spectral
subtraction.

A. Synthetic contamination and recovery. Each of the seven spectra acquired against a
   clean background is artificially 'contaminated' with a known residue,
       A_meas = A_true - k * S_r ,
   where S_r is either the arrowroot-derived session residue or the baselined spectrum of
   one of the other clean flours (oil/protein/starch films), and k = 0.25, 0.5 or 1.0.
   The contaminated spectrum is then processed exactly as in step 01 (zero-absorbance
   line, flag, NNLS residue model with one or two components chosen from the library of
   the remaining clean spectra plus the session residue, R2 >= 0.75 rule, floor A >= 0)
   and the corrected spectrum is compared with the true one: relative RMSE in the residue
   windows and in the 1180-800 cm-1 fingerprint, band areas and SMI after the same
   baseline/normalisation path used for the descriptors.
B. Threshold, noise and drift. (i) Range of thresholds that leaves the classification of
   the twelve spectra unchanged; (ii) false-positive rate of the diagnostic when white
   noise (1, 2, 5 and 10 times the noise level estimated from each spectrum) or smooth
   baseline drifts (linear, quadratic, cubic; 0.01-0.05 a.u. across the range) are added
   to the seven clean spectra.
C. Zero-absorbance windows. (i) Residual structure of the quadratic reference line inside
   each window for the clean spectra (are there sample features?); (ii) classification
   obtained with alternative window sets (leave-one-window-out, narrowed windows, linear
   reference line).

Outputs (results/): qc_synthetic_recovery.csv, qc_synthetic_summary.csv,
qc_threshold_margin.csv, qc_noise_drift.csv, qc_anchor_residuals.csv, qc_window_variants.csv
"""
import os, itertools
import numpy as np, pandas as pd
from scipy.optimize import nnls
from scipy.signal import savgol_filter
import config as C
from spectra_utils import asls_baseline, band_area

rng = np.random.default_rng(20261130)
raw = pd.read_csv(os.path.join(C.RESULTS_DIR, 'absorbance_raw.csv'), index_col=0)
REL = pd.read_csv(os.path.join(C.RESULTS_DIR, 'absorbance_relative.csv'), index_col=0)
grid = raw.index.values.astype(float)

ANCHORS = [(3700, 3950), (2400, 2700), (1850, 2250)]
NEG_THRESHOLD = 0.012
REC_R2 = 0.75
RESIDUE_WIN = ((grid >= 1180) & (grid <= 1800)) | ((grid >= 2800) & (grid <= 3050))
FP = (grid >= 800) & (grid <= 1180)
AWIN = np.zeros_like(grid, dtype=bool)
for lo, hi in C.PCA_WINDOWS:
    AWIN |= (grid >= lo) & (grid <= hi)


def anchor_mask(anchors):
    m = np.zeros_like(grid, dtype=bool)
    for lo, hi in anchors:
        m |= (grid >= lo) & (grid <= hi)
    return m


ANCH = anchor_mask(ANCHORS)


def anchor_baseline(a, anch=ANCH, deg=2):
    p = np.polyfit((grid[anch] - 2000) / 2000.0, a[anch], deg)
    return np.polyval(p, (grid - 2000) / 2000.0)


def relative(a_raw, anch=ANCH, deg=2):
    a = savgol_filter(a_raw, C.SG_WINDOW, C.SG_POLY)
    return a - anchor_baseline(a, anch, deg)


def baselined(a):
    return a - asls_baseline(a, lam=1e6, p=0.001)


def descriptors(a_corr):
    """Same path as steps 01-02: AsLS baseline, area normalisation over the analysis windows, band areas, SMI."""
    bc = baselined(a_corr)
    area = np.trapezoid(np.clip(bc[AWIN], 0, None), grid[AWIN])
    y = np.clip(bc / area * 1000.0, 0, None)
    d = {k: band_area(grid, y, lo, hi) for k, (lo, hi) in C.BANDS.items()}
    num = d['CH_3000_2800'] + d['CO_ester_1770_1700'] + d['AmideII_1580_1500']
    d['SMI'] = num / (num + d['CO_1180_950'])
    return d


CLEAN = list(C.CLEAN)
LIB_ALL = {lab: baselined(REL[lab].values) for lab in CLEAN}
R_SESSION = np.clip(-REL['Arrowroot'].values, 0, None) * RESIDUE_WIN
LIB_ALL['Session residue'] = R_SESSION


def fit_residue(rel, S_list, mask):
    cols = [np.ones(mask.sum()), -np.ones(mask.sum())] + [-S[mask] for S in S_list]
    X = np.column_stack(cols)
    coef, _ = nnls(X, rel[mask], maxiter=10000)
    pred = X @ coef
    r2 = 1 - np.sum((rel[mask] - pred) ** 2) / np.sum((rel[mask] - rel[mask].mean()) ** 2)
    return coef[2:], r2


def correct(rel, library):
    """Model selection exactly as in step 01."""
    mask = RESIDUE_WIN & (rel < -C.NOISE_ABS)
    if mask.sum() < 10:
        return None
    names = list(library)
    singles = []
    for r in names:
        k, r2 = fit_residue(rel, [library[r]], mask)
        singles.append(((r,), k, r2))
    pairs = []
    for r1, r2_ in itertools.combinations(names, 2):
        k, r2 = fit_residue(rel, [library[r1], library[r2_]], mask)
        if np.all(k > 0.005):
            pairs.append(((r1, r2_), k, r2))
    singles.sort(key=lambda c: -c[2]); pairs.sort(key=lambda c: -c[2])
    best = singles[0]
    if pairs and pairs[0][2] - singles[0][2] > 0.03:
        best = pairs[0]
    refs, k, r2 = best
    corr = rel.copy()
    for r, kk in zip(refs, k):
        corr = corr + kk * library[r]
    return dict(refs=refs, k=k, r2=r2, corr=corr, n_fit=int(mask.sum()))


def rrmse(a, b, m):
    return float(np.sqrt(np.mean((a[m] - b[m]) ** 2)) / np.sqrt(np.mean(b[m] ** 2)))


# ------------------------------------------------------------------ A. synthetic recovery
rows = []
for s in CLEAN:
    true_rel = REL[s].values
    d_true = descriptors(true_rel)
    library = {k: v for k, v in LIB_ALL.items() if k != s}
    for src in [x for x in LIB_ALL if x != s]:
        for kk in (0.25, 0.5, 1.0):
            contaminated = true_rel - kk * LIB_ALL[src]
            rel_c = contaminated - anchor_baseline(contaminated)
            flagged = bool(rel_c.min() < -NEG_THRESHOLD)
            row = dict(sample=s, residue_source=src, k_true=kk, flagged=flagged, min_rel=float(rel_c.min()),
                       SMI_true=d_true['SMI'])
            if not flagged:
                # the real pipeline would NOT correct this spectrum: score the hidden contamination itself
                d_u = descriptors(rel_c)
                row.update(path='not flagged (uncorrected)', model='', recoverable=np.nan,
                           rrmse_residue_windows=rrmse(rel_c, true_rel, RESIDUE_WIN),
                           rrmse_fingerprint=rrmse(rel_c, true_rel, FP), SMI_out=d_u['SMI'],
                           dSMI=d_u['SMI'] - d_true['SMI'])
                for b in ('CH_3000_2800', 'CO_ester_1770_1700', 'AmideII_1580_1500', 'CO_1180_950'):
                    row[f'relerr_{b}'] = (d_u[b] - d_true[b]) / d_true[b]
                rows.append(row); continue
            res = correct(rel_c, library)
            if res is None:
                row.update(path='flagged, no model', recoverable=False); rows.append(row); continue
            rec = res['r2'] >= REC_R2
            corr_f = np.maximum(res['corr'], 0.0)
            d_c = descriptors(corr_f)
            k_src = float(res['k'][list(res['refs']).index(src)]) if src in res['refs'] else 0.0
            pos_fp = np.trapezoid(np.maximum(res['corr'][FP], 0), grid[FP])
            neg_fp = -np.trapezoid(np.minimum(res['corr'][FP], 0), grid[FP])
            row.update(path='flagged, corrected' if rec else 'flagged, excluded', model='+'.join(res['refs']),
                       source_identified=src in res['refs'], k_hat_source=k_src, k_ratio=k_src / kk, R2=res['r2'],
                       recoverable=rec, residual_negativity=neg_fp / pos_fp if pos_fp > 0 else np.inf,
                       rrmse_residue_windows=rrmse(corr_f, true_rel, RESIDUE_WIN),
                       rrmse_fingerprint=rrmse(corr_f, true_rel, FP), SMI_out=d_c['SMI'], dSMI=d_c['SMI'] - d_true['SMI'])
            for b in ('CH_3000_2800', 'CO_ester_1770_1700', 'AmideII_1580_1500', 'CO_1180_950'):
                row[f'relerr_{b}'] = (d_c[b] - d_true[b]) / d_true[b]
            rows.append(row)
syn = pd.DataFrame(rows)
syn.to_csv(os.path.join(C.RESULTS_DIR, 'qc_synthetic_recovery.csv'), index=False, float_format='%.10g')

OILS = ['Brazil nut', 'Cashew nut']
syn['sample_type'] = np.where(syn['sample'].isin(OILS), 'oilseed', 'carbohydrate-dominated')
syn['source_type'] = np.where(syn['residue_source'] == 'Session residue', 'session residue',
                              np.where(syn['residue_source'].isin(OILS), 'oilseed film', 'carbohydrate film'))
nanmed = lambda x: float(np.nanmedian(np.abs(x))) if np.isfinite(x).any() else np.nan
nanmax = lambda x: float(np.nanmax(np.abs(x))) if np.isfinite(x).any() else np.nan
g = syn.groupby(['sample_type', 'source_type', 'k_true'])
summ = g.agg(n=('flagged', 'size'), flagged=('flagged', 'mean'),
             corrected=('path', lambda p: float(np.mean(p == 'flagged, corrected'))),
             excluded=('path', lambda p: float(np.mean(p.isin(['flagged, excluded', 'flagged, no model'])))),
             median_k_ratio=('k_ratio', 'median'), median_abs_dSMI=('dSMI', nanmed), max_abs_dSMI=('dSMI', nanmax),
             median_rrmse_fp=('rrmse_fingerprint', 'median')).reset_index()
# errors by pipeline path
by_path = syn.groupby(['sample_type', 'source_type', 'path']).agg(
    n=('dSMI', 'size'), median_abs_dSMI=('dSMI', nanmed), max_abs_dSMI=('dSMI', nanmax),
    median_abs_relerr_CO=('relerr_CO_1180_950', nanmed), median_abs_relerr_CH=('relerr_CH_3000_2800', nanmed),
    median_k_ratio=('k_ratio', 'median'), source_identified=('source_identified', 'mean')).reset_index()
by_path.to_csv(os.path.join(C.RESULTS_DIR, 'qc_synthetic_by_path.csv'), index=False, float_format='%.10g')
summ.to_csv(os.path.join(C.RESULTS_DIR, 'qc_synthetic_summary.csv'), index=False, float_format='%.10g')

# ------------------------------------------------------------------ B. threshold, noise and drift
diag = pd.read_csv(os.path.join(C.RESULTS_DIR, 'diagnosis_negative_bands.csv'), index_col=0)
clean_min = diag.loc[diag['compromised'] == False, 'min_rel_abs']
flag_min = diag.loc[diag['compromised'] == True, 'min_rel_abs']
margin = pd.DataFrame([dict(threshold_used=NEG_THRESHOLD, deepest_clean=float(clean_min.min()),
                            deepest_clean_sample=clean_min.idxmin(), shallowest_flagged=float(flag_min.max()),
                            shallowest_flagged_sample=flag_min.idxmax(),
                            invariant_threshold_low=float(-clean_min.min()), invariant_threshold_high=float(-flag_min.max()))])
margin.to_csv(os.path.join(C.RESULTS_DIR, 'qc_threshold_margin.csv'), index=False, float_format='%.10g')

# noise level of each spectrum: SD of (raw - Savitzky-Golay) in the 2700-2400 cm-1 window
from spectra_utils import load_dpt
noise = {}
for fname, (lab, _) in C.SAMPLES.items():
    xx, tt = load_dpt(os.path.join(C.FTIR_DIR, fname))
    aa = -np.log10(tt)
    ww = (xx >= 2400) & (xx <= 2700)
    noise[lab] = float(np.std(np.diff(aa[ww])) / np.sqrt(2))   # point-to-point noise on the native spacing
nd_rows = []
x = (grid - 2200.0) / 1800.0
N_REP = 500
for s in CLEAN:
    a0 = raw[s].values
    for sd in (0.001, 0.002, 0.005, 0.010, 0.020):
        fp = 0
        for _ in range(N_REP):
            a = a0 + rng.normal(0, sd, size=a0.size)
            fp += relative(a).min() < -NEG_THRESHOLD
        nd_rows.append(dict(sample=s, perturbation='white noise', level=f'SD {sd:.3f} a.u.',
                            noise_sd=sd, false_positive_rate=fp / N_REP))
    for kind, f in (('linear drift', x), ('quadratic drift', x ** 2), ('cubic drift', x ** 3)):
        for amp in (0.01, 0.02, 0.05):
            for sign in (1, -1):
                a = a0 + sign * amp * f
                nd_rows.append(dict(sample=s, perturbation=kind, level=f'{sign * amp:+.2f} a.u.', noise_sd=np.nan,
                                    false_positive_rate=float(relative(a).min() < -NEG_THRESHOLD),
                                    min_rel=float(relative(a).min())))
nd = pd.DataFrame(nd_rows)
nd.to_csv(os.path.join(C.RESULTS_DIR, 'qc_noise_drift.csv'), index=False, float_format='%.10g')
pd.Series(noise, name='noise_sd_au').rename_axis('sample').to_csv(os.path.join(C.RESULTS_DIR, 'qc_noise_level.csv'),
                                                                  float_format='%.10g')

# ------------------------------------------------------------------ C. windows
an_rows = []
for s in C.ORDER:
    a = savgol_filter(raw[s].values, C.SG_WINDOW, C.SG_POLY)
    rel = a - anchor_baseline(a)
    for lo, hi in ANCHORS:
        m = (grid >= lo) & (grid <= hi)
        an_rows.append(dict(sample=s, window=f'{lo}-{hi}', rms_residual=float(np.sqrt(np.mean(rel[m] ** 2))),
                            max_abs_residual=float(np.max(np.abs(rel[m]))),
                            wn_max_abs=float(grid[m][np.argmax(np.abs(rel[m]))])))
pd.DataFrame(an_rows).to_csv(os.path.join(C.RESULTS_DIR, 'qc_anchor_residuals.csv'), index=False, float_format='%.10g')

VARIANTS = {
    'reference (3 windows, quadratic)': (ANCHORS, 2),
    'without 3950-3700': ([(2400, 2700), (1850, 2250)], 2),
    'without 2700-2400': ([(3700, 3950), (1850, 2250)], 2),
    'without 2250-1850': ([(3700, 3950), (2400, 2700)], 2),
    'narrowed windows': ([(3750, 3900), (2450, 2650), (1900, 2200)], 2),
    'linear reference line': (ANCHORS, 1),
}
vr = []
for name, (anch, deg) in VARIANTS.items():
    m = anchor_mask(anch)
    for s in C.ORDER:
        mn = relative(raw[s].values, m, deg).min()
        vr.append(dict(variant=name, sample=s, min_rel=float(mn), flagged=bool(mn < -NEG_THRESHOLD),
                       flagged_reference=bool(s in C.COMPROMISED)))
vr = pd.DataFrame(vr)
vr.to_csv(os.path.join(C.RESULTS_DIR, 'qc_window_variants.csv'), index=False, float_format='%.10g')

pd.set_option('display.width', 220)
print(summ.round(3).to_string(index=False))
print(margin.round(4).to_string(index=False))
print('noise SD (a.u.):', {k: round(v, 5) for k, v in noise.items()})
print(nd.groupby(['perturbation', 'level'])['false_positive_rate'].mean().round(3).to_string())
print(vr.assign(changed=vr['flagged'] != vr['flagged_reference']).groupby('variant')['changed'].sum().to_string())
print(vr[vr['flagged'] != vr['flagged_reference']].to_string())
print(by_path.round(3).to_string(index=False))
