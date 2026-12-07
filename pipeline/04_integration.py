# -*- coding: utf-8 -*-
"""
04_integration.py
-----------------
Step 4 of the pipeline: integration of the FTIR descriptors with the published
radiometric and elemental data (Faria da Silva et al., 2026, Food Chemistry 520,
149707) and with the Dietary Hazard Index (H_diet).

Computed quantities
* K_gamma (g kg-1): potassium content derived from the 40K activity,
      K = A(40K) / a_K,  a_K = 31.7 Bq g-1 of natural potassium
      (T1/2 = 1.248e9 y; isotopic abundance 0.0117 %; M = 39.098 g mol-1).
* H_diet (f = 1) = C(226Ra)/L226 + C(228Ra)/L228, with L_i = D_ref/(f·M·e_ing,i),
      D_ref = 1e-3 Sv, M = 550 kg y-1, e(226Ra) = 2.8e-7, e(228Ra) = 6.9e-7 Sv Bq-1
      (ICRP Publication 119, adult). 40K is excluded (homeostatic control).
* H_diet (realistic f) = (m/M) · H_diet(f = 1), m = national per-capita consumption.

Statistics
* Spearman rank correlation with permutation p-values (20 000 permutations),
  percentile bootstrap 95 % confidence intervals (5 000 resamples) and
  leave-one-out ranges. Benjamini–Hochberg false-discovery-rate adjustment is
  applied within each family of tests (radiometric; elemental).
* FTIR-independent consistency analyses (K_xrf vs 40K; Sr, Ba, CaO vs Ra) use all
  flours with available data. FTIR-dependent analyses: the PRIMARY
  analysis uses the seven spectra acquired against a clean background; the analysis
  including the three background-corrected spectra (n <= 10) is a SENSITIVITY analysis
  reported only in the Supplementary Material.
* Descriptor and outcome sets: no 'carbohydrate share' descriptor is tested (in its
  Fig. 3b definition it equals 1 - SMI), and Hdiet,Ra is not in the outcome family (for
  the seven clean spectra its ranks coincide with those of 228Ra, so it would duplicate
  that test).
* Power: exact critical |rho| (alpha = 0.05, two-sided, before multiplicity adjustment)
  and simulated power for true rank correlations of 0.5, 0.7 and 0.9 (power_spearman.csv).
* Class assignment: 'Oilseed' = SMI >= 0.40 (first split of PCA/HCA); within the
  carbohydrate-dominated flours, 'Fruit fibre-pectin' vs 'Starch-dominated' follows the
  qualitative band pattern (broad ~1018 cm-1 band with pectin ester/carboxylate bands vs
  starch fine structure) together with the botanical origin; it is NOT an output of the
  unsupervised models.

Outputs (results/): integrated_dataset.csv, hdiet_table.csv, k_consistency.csv,
correlations_ftir_primary_clean7.csv, correlations_ftir_sensitivity_usable10.csv,
correlations_elemental_radiometric.csv, class_summary.csv, power_spearman.csv
"""
import os
import numpy as np, pandas as pd
from scipy import stats
import config as C

rng = np.random.default_rng(20260921)
N_PERM, N_BOOT = 20000, 5000

pub = pd.read_csv(os.path.join(C.DATA_DIR, 'published_data.csv')).set_index('sample')
desc = pd.read_csv(os.path.join(C.RESULTS_DIR, 'ftir_descriptors.csv'), index_col=0)
pcaA = pd.read_csv(os.path.join(C.RESULTS_DIR, 'pca_A_scores.csv'), index_col=0)
status = pd.read_csv(os.path.join(C.RESULTS_DIR, 'samples_status.csv'), index_col=0)['status']

# ------------------------------------------------------------- derived quantities
A_K = 31.7                       # Bq per g of natural K
D_REF, M_REF = 1e-3, 550.0
E_ING = {'Ra226': 2.8e-7, 'Ra228': 6.9e-7}
L = {k: D_REF / (M_REF * v) for k, v in E_ING.items()}
pub['K_gamma_gkg'] = pub['K40_Bqkg'] / A_K
pub['K_gamma_unc_gkg'] = pub['K40_unc'] / A_K
pub['K_xrf_gkg'] = pub['K_xrf_mgkg'] / 1000.0
pub['Ra_sum_Bqkg'] = pub['Ra226_Bqkg'] + pub['Ra228_Bqkg']
pub['Hdiet_f1'] = pub['Ra226_Bqkg'] / L['Ra226'] + pub['Ra228_Bqkg'] / L['Ra228']
pub['Hdiet_f1_unc'] = np.sqrt((pub['Ra226_unc'] / L['Ra226']) ** 2 + (pub['Ra228_unc'] / L['Ra228']) ** 2)
pub['f_real'] = pub['consumption_kg_yr'] / M_REF
pub['Hdiet_real'] = pub['f_real'] * pub['Hdiet_f1']
pub['E_Ra_mSv_yr'] = pub['Hdiet_real'] * D_REF * 1000.0
pub['Ra226_share_Hdiet'] = (pub['Ra226_Bqkg'] / L['Ra226']) / pub['Hdiet_f1']
print('Screening limits (Bq/kg): ', {k: round(v, 3) for k, v in L.items()})

hd = pub[['sample_code', 'Ra226_Bqkg', 'Ra228_Bqkg', 'K40_Bqkg', 'K_gamma_gkg', 'K_xrf_gkg', 'Hdiet_f1', 'Hdiet_f1_unc',
          'consumption_kg_yr', 'f_real', 'Hdiet_real', 'E_Ra_mSv_yr', 'E_ing_published_mSv_yr']].sort_values('Hdiet_f1', ascending=False)
hd.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_table.csv'), float_format='%.10g')
print(hd.round(4))

# ------------------------------------------------------------- FTIR class assignment
def assign_class(row):
    if row['SMI'] >= 0.40:
        return 'Oilseed (lipid–protein)'
    if row.name in ('Passion fruit', 'Jatobá', 'Jabuticaba'):
        return 'Fruit fibre–pectin'
    return 'Starch-dominated'
desc['ftir_class'] = desc.apply(assign_class, axis=1)
desc.loc[desc['status'] == 'excluded', 'ftir_class'] = 'not assessable'

# ------------------------------------------------------------- integrated table
inte = pub.join(desc[['status', 'ftir_class', 'SMI', 'CH_to_carb', 'ester_to_carb', 'amideII_to_carb', 'amideI_to_carb',
                      'carb_share_of_total', 'R1047_1022', 'R995_1022',
                      'A_CH_3000_2800', 'A_CO_ester_1770_1700', 'A_AmideI_1700_1600', 'A_AmideII_1580_1500',
                      'A_COO_1450_1380', 'A_CO_1180_950', 'A_Fingerprint_950_800']], how='left')
inte = inte.join(pcaA[['PC1', 'PC2', 'PC3']], how='left')
inte.loc['Camu-camu', 'status'] = 'no spectrum'
inte.loc['Camu-camu', 'ftir_class'] = 'not assessable'
inte.to_csv(os.path.join(C.RESULTS_DIR, 'integrated_dataset.csv'), float_format='%.10g')

# ------------------------------------------------------------- statistics helpers
def _rank(a, axis=-1):
    return stats.rankdata(a, axis=axis)

def _corr_rows(R1, R2):
    """Pearson correlation between corresponding rows of R1 and R2 (2-D arrays)."""
    R1 = R1 - R1.mean(axis=1, keepdims=True); R2 = R2 - R2.mean(axis=1, keepdims=True)
    num = np.sum(R1 * R2, axis=1)
    den = np.sqrt(np.sum(R1 ** 2, axis=1) * np.sum(R2 ** 2, axis=1))
    with np.errstate(invalid='ignore', divide='ignore'):
        return num / den

def spearman_perm(x, y, n_perm=N_PERM):
    """Spearman rho with permutation p (two-sided), percentile bootstrap CI and LOO range (vectorised)."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    ok = ~(np.isnan(x) | np.isnan(y)); x, y = x[ok], y[ok]
    n = len(x)
    if n < 5:
        return dict(n=n, rho=np.nan, p_perm=np.nan, ci_lo=np.nan, ci_hi=np.nan, loo_min=np.nan, loo_max=np.nan)
    rx, ry = _rank(x), _rank(y)
    rho = _corr_rows(rx[None, :], ry[None, :])[0]
    # permutations of y ranks
    perm_idx = np.argsort(rng.random((n_perm, n)), axis=1)
    perm_r = _corr_rows(np.repeat(rx[None, :], n_perm, axis=0), ry[perm_idx])
    p = (np.sum(np.abs(perm_r) >= abs(rho) - 1e-12) + 1) / (n_perm + 1)
    # bootstrap
    bidx = rng.integers(0, n, (N_BOOT, n))
    bx, by = x[bidx], y[bidx]
    boots = _corr_rows(_rank(bx, axis=1), _rank(by, axis=1))
    boots = boots[np.isfinite(boots)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    # leave-one-out
    loo = np.array([_corr_rows(_rank(np.delete(x, i))[None, :], _rank(np.delete(y, i))[None, :])[0] for i in range(n)])
    return dict(n=n, rho=rho, p_perm=p, ci_lo=lo, ci_hi=hi, loo_min=loo.min(), loo_max=loo.max())

def bh_fdr(p):
    p = np.asarray(p, float); m = np.sum(~np.isnan(p))
    order = np.argsort(np.where(np.isnan(p), np.inf, p))
    q = np.full_like(p, np.nan)
    prev = 1.0
    ranked = [(i, p[i]) for i in order if not np.isnan(p[i])]
    for rank_from_end, (i, pi) in enumerate(reversed(ranked)):
        r = m - rank_from_end
        val = min(prev, pi * m / r)
        q[i] = val; prev = val
    return q

# ------------------------------------------------------------- FTIR-independent consistency
kc = spearman_perm(pub['K_xrf_gkg'], pub['K40_Bqkg'])
ratio = (pub['K_xrf_gkg'] / pub['K_gamma_gkg']).dropna()
logfit = np.polyfit(np.log10(pub['K_xrf_gkg'].dropna()), np.log10(pub.loc[pub['K_xrf_gkg'].notna(), 'K40_Bqkg']), 1)
kcons = pd.DataFrame([dict(test='K_xrf vs 40K', **kc, median_ratio_Kxrf_to_Kgamma=ratio.median(),
                           ratio_min=ratio.min(), ratio_max=ratio.max(), loglog_slope=logfit[0], loglog_intercept=logfit[1])])
rows = []
for var in ['Sr_mgkg', 'Ba_mgkg', 'CaO_pct', 'MgO_pct', 'P2O5_pct', 'Rb_mgkg', 'K_xrf_gkg']:
    for tgt in ['Ra226_Bqkg', 'Ra228_Bqkg', 'Ra_sum_Bqkg', 'K40_Bqkg']:
        r = spearman_perm(pub[var], pub[tgt]); r.update(predictor=var, outcome=tgt); rows.append(r)
er = pd.DataFrame(rows)
er['q_BH'] = bh_fdr(er['p_perm'])
er.to_csv(os.path.join(C.RESULTS_DIR, 'correlations_elemental_radiometric.csv'), index=False, float_format='%.10g')
kcons.to_csv(os.path.join(C.RESULTS_DIR, 'k_consistency.csv'), index=False, float_format='%.10g')
print('\nK consistency:', kcons.round(3).to_dict('records'))
print(er[er['outcome'].isin(['Ra_sum_Bqkg', 'K40_Bqkg'])][['predictor', 'outcome', 'n', 'rho', 'p_perm', 'q_BH']].round(3))

# ------------------------------------------------------------- FTIR-dependent correlations
FTIR_VARS = ['SMI', 'CH_to_carb', 'ester_to_carb', 'amideII_to_carb', 'PC1', 'PC2']
RAD = ['K40_Bqkg', 'Ra226_Bqkg', 'Ra228_Bqkg']
ELEM = ['K_xrf_gkg', 'Sr_mgkg', 'Ba_mgkg', 'Rb_mgkg', 'CaO_pct', 'MgO_pct', 'P2O5_pct', 'Zn_mgkg']

def run_family(df, fvars, targets, label):
    rows = []
    for f in fvars:
        for t in targets:
            r = spearman_perm(df[f], df[t]); r.update(ftir_descriptor=f, outcome=t, family=label); rows.append(r)
    out = pd.DataFrame(rows)
    out['q_BH'] = bh_fdr(out['p_perm'])
    return out

use7 = inte[inte['status'] == 'clean']
use10 = inte[inte['status'].isin(['clean', 'corrected'])]
prim = pd.concat([run_family(use7, FTIR_VARS, RAD, 'radiometric (primary, clean spectra)'),
                  run_family(use7, FTIR_VARS, ELEM, 'elemental (primary, clean spectra)')])
sens = pd.concat([run_family(use10, FTIR_VARS, RAD, 'radiometric (sensitivity, incl. corrected)'),
                  run_family(use10, FTIR_VARS, ELEM, 'elemental (sensitivity, incl. corrected)')])
prim.to_csv(os.path.join(C.RESULTS_DIR, 'correlations_ftir_primary_clean7.csv'), index=False, float_format='%.10g')
sens.to_csv(os.path.join(C.RESULTS_DIR, 'correlations_ftir_sensitivity_usable10.csv'), index=False, float_format='%.10g')

pd.set_option('display.width', 220)
print('\nFTIR x radiometric/elemental, PRIMARY (clean spectra):')
print(prim[['family', 'ftir_descriptor', 'outcome', 'n', 'rho', 'p_perm', 'q_BH', 'ci_lo', 'ci_hi', 'loo_min', 'loo_max']].round(3).to_string())

# ------------------------------------------------------------- power of the Spearman test
def exact_null(n, n_mc=400000):
    """Null distribution of Spearman rho: exact enumeration for n <= 8, Monte Carlo otherwise."""
    from itertools import permutations
    base = np.arange(1, n + 1, dtype=float)
    if n <= 8:
        P = np.array(list(permutations(range(1, n + 1))), dtype=float)
    else:
        P = np.argsort(rng.random((n_mc, n)), axis=1).astype(float) + 1
    d2 = np.sum((P - base) ** 2, axis=1)
    return 1 - 6 * d2 / (n * (n ** 2 - 1))

def critical_rho(n, alpha=0.05):
    null = np.abs(exact_null(n))
    vals = np.unique(np.round(null, 10))
    for c in vals:                                  # smallest c with P(|rho| >= c) <= alpha
        if np.mean(null >= c - 1e-12) <= alpha:
            return float(c), float(np.mean(null >= c - 1e-12))
    return np.nan, np.nan

pow_rows = []
for n in (5, 7, 8, 10):
    c, size = critical_rho(n)
    row = dict(n=n, critical_abs_rho=c, attained_alpha=size)
    for rs in (0.5, 0.7, 0.9):
        r_p = 2 * np.sin(np.pi * rs / 6)            # Pearson r giving Spearman rs under bivariate normality
        cov = [[1, r_p], [r_p, 1]]
        sims = rng.multivariate_normal([0, 0], cov, size=(20000, n))
        rx = _rank(sims[:, :, 0], axis=1); ry = _rank(sims[:, :, 1], axis=1)
        rho_sim = _corr_rows(rx, ry)
        row[f'power_rho_{rs}'] = float(np.mean(np.abs(rho_sim) >= c - 1e-12))
    pow_rows.append(row)
powdf = pd.DataFrame(pow_rows)
powdf.to_csv(os.path.join(C.RESULTS_DIR, 'power_spearman.csv'), index=False, float_format='%.10g')
print('\nSpearman critical values and power (alpha = 0.05, two-sided, unadjusted):')
print(powdf.round(3).to_string(index=False))

# ------------------------------------------------------------- class-based summary
cs = use10.groupby('ftir_class').agg(n=('SMI', 'size'), SMI_median=('SMI', 'median'),
                                     K40_median=('K40_Bqkg', 'median'), K40_min=('K40_Bqkg', 'min'), K40_max=('K40_Bqkg', 'max'),
                                     Ra226_median=('Ra226_Bqkg', 'median'), Ra228_median=('Ra228_Bqkg', 'median'),
                                     Hdiet_median=('Hdiet_f1', 'median'), Hdiet_min=('Hdiet_f1', 'min'), Hdiet_max=('Hdiet_f1', 'max'))
cs.to_csv(os.path.join(C.RESULTS_DIR, 'class_summary.csv'), float_format='%.10g')
print('\nClass summary:'); print(cs.round(3))

# processing contrast on 40K (all 13 flours, FTIR-independent processing category)
ref = pub[pub['processing_category'] != 'whole tissue']['K40_Bqkg']
whole = pub[pub['processing_category'] == 'whole tissue']['K40_Bqkg']
u = stats.mannwhitneyu(ref, whole, alternative='less', method='exact')
print(f'\nMann–Whitney 40K refined/pressed (n={len(ref)}) < whole tissue (n={len(whole)}): U={u.statistic}, p={u.pvalue:.4f}')
pd.DataFrame([dict(test='40K refined/pressed < whole tissue', n_refined=len(ref), n_whole=len(whole), U=u.statistic, p_exact=u.pvalue,
                   median_refined=ref.median(), median_whole=whole.median())]).to_csv(os.path.join(C.RESULTS_DIR, 'processing_contrast.csv'), index=False)
