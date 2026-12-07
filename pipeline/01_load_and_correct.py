# -*- coding: utf-8 -*-
"""
01_load_and_correct.py
----------------------
Step 1 of the pipeline.

1. Reads the twelve Bruker OPUS .dpt exports (x = wavenumber, y = transmittance
   as a fraction) and converts them to absorbance, A = -log10(T), on a common
   1 cm-1 grid (400–3998 cm-1).
2. Diagnoses spectra acquired against a contaminated background. A quadratic
   zero-absorbance reference line is fitted through windows where flours do not
   absorb (3950–3700, 2700–2400, 2250–1850 cm-1). Absorbance below that line by
   more than 0.012 a.u. (T > ~102.8 %) is physically impossible for a sample
   ratioed against a clean background and flags residue on the ATR crystal
   during the background scan.
3. Corrects the flagged spectra by constrained spectral subtraction. The
   measured spectrum is modelled as  A_meas = A_true - sum_j k_j S_j , where the
   S_j are non-negative residue spectra and k_j >= 0 (non-negative least squares,
   fitted only on the physically impossible, negative-going points inside the
   residue-dominated windows 3050–2800 and 1800–1180 cm-1). The residue library contains
   (i) the seven clean spectra of the same data set (possible residue sources)
   and (ii) a 'session residue' spectrum obtained from the arrowroot
   measurement, a pure-starch flour whose intrinsic absorbance in the
   1800–1180 and 3050–2800 cm-1 windows is negligible, so that its negative
   bands are a direct image of the residue. Models with one or two components
   are compared; a pair is retained only if it improves R2 by more than 0.03.
   Below 1180 cm-1 the residue cannot be estimated (the reference flour absorbs
   strongly there); remaining negative values are floored at zero (A >= 0) and
   the floored area, relative to the positive area of the 1180–800 cm-1
   region, is reported as 'residual negativity' (a quality indicator: the
   unknown residue absorption in the fingerprint region). A spectrum is
   considered recoverable when the model explains >= 75 % of the negative-going
   variance in the residue windows; otherwise it is excluded from quantitative
   analysis. The O–H region (3700–3050 cm-1) is not used quantitatively.
4. Smooths (Savitzky–Golay 15 pts, 2nd order), baseline-corrects (asymmetric
   least squares) and area-normalises all spectra over the analysis windows.

Outputs (results/): spectra_metadata.csv, diagnosis_negative_bands.csv,
correction_report.csv, correction_details.json, absorbance_raw.csv,
absorbance_relative.csv, absorbance_corrected.csv, absorbance_baselined.csv,
absorbance_normalized.csv, session_residue.csv, samples_status.csv
"""
import os, itertools, json
import numpy as np, pandas as pd
from scipy.optimize import nnls
from scipy.signal import savgol_filter
import config as C
from spectra_utils import load_dpt, to_common_grid, asls_baseline

grid = np.arange(C.GRID_MIN, C.GRID_MAX + 0.01, C.GRID_STEP)

# ------------------------------------------------------------------ 1. load
T, A = {}, {}
meta = []
for fname, (lab, lab_pt) in C.SAMPLES.items():
    x, t = load_dpt(os.path.join(C.FTIR_DIR, fname))
    tg = to_common_grid(x, t, grid)
    if np.isnan(tg).any():                       # 399–400 cm-1 edge of the 4000–400 files
        idx = np.where(~np.isnan(tg))[0]
        tg[:idx[0]] = tg[idx[0]]; tg[idx[-1] + 1:] = tg[idx[-1]]
    T[lab] = tg
    A[lab] = -np.log10(tg)
    meta.append(dict(sample=lab, file=fname, n_points=len(x), wn_min=x.min(), wn_max=x.max(),
                     spacing=np.median(np.diff(x)), T_min=t.min(), T_max=t.max(),
                     pct_points_T_above_100=100 * float(np.mean(t > 1.0))))
meta = pd.DataFrame(meta).set_index('sample').loc[C.ORDER]
meta.to_csv(os.path.join(C.RESULTS_DIR, 'spectra_metadata.csv'), float_format='%.10g')

raw = pd.DataFrame(A, index=grid)[C.ORDER]; raw.index.name = 'wavenumber_cm-1'
raw.to_csv(os.path.join(C.RESULTS_DIR, 'absorbance_raw.csv'), float_format='%.6f')

# ------------------------------------------------------------------ 2. diagnose
ANCHORS = [(3700, 3950), (2400, 2700), (1850, 2250)]
anch = np.zeros_like(grid, dtype=bool)
for lo, hi in ANCHORS:
    anch |= (grid >= lo) & (grid <= hi)
NEG_THRESHOLD = 0.012

def anchor_baseline(a):
    p = np.polyfit((grid[anch] - 2000) / 2000.0, a[anch], 2)
    return np.polyval(p, (grid - 2000) / 2000.0)

def analysis_mask():
    m = np.zeros_like(grid, dtype=bool)
    for lo, hi in C.PCA_WINDOWS:
        m |= (grid >= lo) & (grid <= hi)
    return m
AWIN = analysis_mask()
RESIDUE_WIN = ((grid >= 1180) & (grid <= 1800)) | ((grid >= 2800) & (grid <= 3050))

REL, diag_rows = {}, []
for lab in C.ORDER:
    a = savgol_filter(A[lab], C.SG_WINDOW, C.SG_POLY)
    rel = a - anchor_baseline(a)
    REL[lab] = rel
    diag_rows.append(dict(sample=lab, min_rel_abs=rel.min(), wn_at_min=grid[np.argmin(rel)],
                          neg_area_total=-np.trapezoid(np.minimum(rel, 0), grid),
                          neg_area_analysis_windows=-np.trapezoid(np.minimum(rel[AWIN], 0), grid[AWIN]),
                          pct_points_negative=100 * float(np.mean(rel < -C.NOISE_ABS)),
                          max_T_pct=100 * np.nanmax(T[lab]),
                          compromised=bool(rel.min() < -NEG_THRESHOLD)))
diag = pd.DataFrame(diag_rows).set_index('sample')
diag.to_csv(os.path.join(C.RESULTS_DIR, 'diagnosis_negative_bands.csv'), float_format='%.10g')
compromised = list(diag.index[diag['compromised']])
print('Compromised spectra:', compromised)
assert set(compromised) == set(C.COMPROMISED), 'unexpected diagnosis: update config.COMPROMISED'

rel_df = pd.DataFrame(REL, index=grid)[C.ORDER]; rel_df.index.name = 'wavenumber_cm-1'
rel_df.to_csv(os.path.join(C.RESULTS_DIR, 'absorbance_relative.csv'), float_format='%.6f')

# ------------------------------------------------------------------ 3. correction
def baselined(a, lam=1e6, p=0.001):
    return a - asls_baseline(a, lam=lam, p=p)

library = {lab: baselined(REL[lab]) for lab in C.CLEAN}
# session residue from arrowroot (pure starch): negative bands inside the residue windows
R_session = np.clip(-REL['Arrowroot'], 0, None) * RESIDUE_WIN
library['Session residue (arrowroot-derived)'] = R_session
pd.Series(R_session, index=grid, name='absorbance').to_csv(os.path.join(C.RESULTS_DIR, 'session_residue.csv'))

def fit_residue(rel, refs, mask):
    cols = [np.ones(mask.sum()), -np.ones(mask.sum())] + [-library[r][mask] for r in refs]
    X = np.column_stack(cols)
    coef, _ = nnls(X, rel[mask], maxiter=10000)
    k = coef[2:]
    pred = X @ coef
    r2 = 1 - np.sum((rel[mask] - pred) ** 2) / np.sum((rel[mask] - rel[mask].mean()) ** 2)
    return k, r2

REC_R2 = 0.75
report, details = [], {}
A_corr = {lab: REL[lab].copy() for lab in C.ORDER}
status = {lab: 'clean' for lab in C.ORDER}
lib_names = list(library.keys())
for lab in compromised:
    rel = REL[lab]
    mask = RESIDUE_WIN & (rel < -C.NOISE_ABS)
    neg_before = -np.trapezoid(np.minimum(rel[AWIN], 0), grid[AWIN])
    cands = []
    for r in lib_names:
        if r == 'Session residue (arrowroot-derived)' and lab == 'Arrowroot':
            cands.append(((r,), np.array([1.0]), 1.0)); continue
        k, r2 = fit_residue(rel, [r], mask)
        cands.append(((r,), k, r2))
    if lab != 'Arrowroot':
        for r1, r2_ in itertools.combinations(lib_names, 2):
            k, r2 = fit_residue(rel, [r1, r2_], mask)
            if np.all(k > 0.005):
                cands.append(((r1, r2_), k, r2))
    singles = sorted([c for c in cands if len(c[0]) == 1], key=lambda c: -c[2])
    pairs = sorted([c for c in cands if len(c[0]) == 2], key=lambda c: -c[2])
    best = singles[0]
    if pairs and pairs[0][2] - singles[0][2] > 0.03:
        best = pairs[0]
    refs, k, r2 = best
    corr = rel.copy()
    for r, kk in zip(refs, k):
        corr = corr + kk * library[r]
    neg_after = -np.trapezoid(np.minimum(corr[AWIN], 0), grid[AWIN])
    FP = (grid >= 800) & (grid <= 1180)
    pos_fp = np.trapezoid(np.maximum(corr[FP], 0), grid[FP])
    neg_fp = -np.trapezoid(np.minimum(corr[FP], 0), grid[FP])
    removed = 1 - neg_after / neg_before
    residual_negativity = neg_fp / pos_fp
    recoverable = (r2 >= REC_R2)
    status[lab] = 'corrected' if recoverable else 'excluded'
    A_corr[lab] = np.maximum(corr, 0.0) if recoverable else corr   # physical floor A >= 0
    report.append(dict(sample=lab, model='+'.join(refs), k=';'.join(f'{x:.3f}' for x in k),
                       R2_negative_bands=r2, n_points_fitted=int(mask.sum()),
                       neg_area_before=neg_before, neg_area_after=neg_after, fraction_neg_area_removed=removed,
                       residual_negativity=residual_negativity,
                       min_abs_before=rel[AWIN].min(), min_abs_after=corr[AWIN].min(),
                       max_T_pct=100 * np.nanmax(T[lab]), status=status[lab],
                       best_single=singles[0][0][0], best_single_R2=singles[0][2],
                       second_single=singles[1][0][0], second_single_R2=singles[1][2]))
    details[lab] = dict(model=refs, k=[float(x) for x in k], R2=float(r2), status=status[lab],
                        singles=[(c[0][0], float(c[1][0]), float(c[2])) for c in singles],
                        pairs=[('+'.join(c[0]), [float(v) for v in c[1]], float(c[2])) for c in pairs[:6]])
    print(f"{lab:12s} {status[lab]:9s} model={'+'.join(refs)} k={np.round(k,3)} R2={r2:.3f} "
          f"neg.area {neg_before:.2f}->{neg_after:.2f} ({100*removed:.0f}% removed; residual negativity {100*residual_negativity:.1f}%)")

rep = pd.DataFrame(report).set_index('sample')
rep.to_csv(os.path.join(C.RESULTS_DIR, 'correction_report.csv'), float_format='%.10g')
with open(os.path.join(C.RESULTS_DIR, 'correction_details.json'), 'w') as f:
    json.dump(details, f, indent=1, ensure_ascii=False)
pd.Series(status, name='status').rename_axis('sample').to_csv(os.path.join(C.RESULTS_DIR, 'samples_status.csv'))

# ------------------------------------------------------------------ 4. baseline + normalise
corr_df = pd.DataFrame(A_corr, index=grid)[C.ORDER]; corr_df.index.name = 'wavenumber_cm-1'
corr_df.to_csv(os.path.join(C.RESULTS_DIR, 'absorbance_corrected.csv'), float_format='%.6f')

bc = {lab: baselined(A_corr[lab]) for lab in C.ORDER}
bc_df = pd.DataFrame(bc, index=grid)[C.ORDER]; bc_df.index.name = 'wavenumber_cm-1'
bc_df.to_csv(os.path.join(C.RESULTS_DIR, 'absorbance_baselined.csv'), float_format='%.6f')

norm = {}
for lab in C.ORDER:
    area = np.trapezoid(np.clip(bc[lab][AWIN], 0, None), grid[AWIN])
    norm[lab] = bc[lab] / area * 1000.0          # total absorbance over analysis windows = 1000
norm_df = pd.DataFrame(norm, index=grid)[C.ORDER]; norm_df.index.name = 'wavenumber_cm-1'
norm_df.to_csv(os.path.join(C.RESULTS_DIR, 'absorbance_normalized.csv'), float_format='%.6f')
print('\nStatus:', status)
print('Done. Files written to', C.RESULTS_DIR)
