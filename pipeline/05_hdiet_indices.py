# -*- coding: utf-8 -*-
"""
05_hdiet_indices.py
-------------------
Step 5 of the pipeline: the Dietary Hazard Index (H_diet) and its comparison with the
building-material indices for the thirteen flours.

Definitions
* Building-material indices (C in Bq kg-1; C_Th taken as the measured 228Ra activity,
  the usual practice when these indices are applied to food):
      Ra_eq = C_Ra + 1.43 C_Th + 0.077 C_K
      H_ex  = C_Ra/370 + C_Th/259 + C_K/4810
      H_in  = C_Ra/185 + C_Th/259 + C_K/4810
* Dietary Hazard Index:
      L_i = D_ref / (f · M · e_ing,i)          (screening limit, Bq kg-1)
      H_diet = sum_i C_i / L_i  = E / D_ref     (40K excluded)
  with D_ref = 1e-3 Sv y-1, M = 550 kg y-1 (Codex reference consumption), adult ICRP
  Publication 72/119 ingestion dose coefficients. Intake scenarios: f = 1 (concentration
  screen), f = 0.1 (Codex contaminated-fraction assumption), f = m/M with m = national per-capita average
  (population-average scenario), a hypothetical habitual consumer eating 20 g d-1 of the
  flour (7.3 kg y-1, uniform for all flours) and, for cassava flour, the regional
  high-consumption estimate of the Brazilian North (11 kg y-1; Faria da Silva et al., 2026).
  Only 226Ra and 228Ra were measured, so the flour values are partial indices (H_diet,Ra).
* Age dependence: L_i recomputed with the age-specific ICRP 72 coefficients (1, 5, 10,
  15 y and adult) at f = 1, M = 550 kg y-1.
* Graded interpretation (D_ref = 1 mSv y-1): Band I <= 0.1; II 0.1–1; III 1–10; IV > 10.

Outputs (results/): hdiet_screening_limits.csv, hdiet_age_limits.csv,
indices_comparison.csv, indices_summary.json
"""
import os, json
import numpy as np, pandas as pd
from scipy import stats
import config as C

pub = pd.read_csv(os.path.join(C.DATA_DIR, 'published_data.csv')).set_index('sample')

D_REF, M_REF = 1e-3, 550.0
M_HABITUAL = 0.020 * 365.0          # kg y-1: hypothetical habitual consumer, 20 g d-1 of the flour (as marketed)
M_NORTH_CASSAVA = 11.0              # kg y-1: cassava flour, Brazilian North (regional estimate of Faria da Silva et al., 2026)
# adult ingestion dose coefficients (Sv/Bq), ICRP Publication 72 as compiled in Publication 119
E_ADULT = {'210Po': 1.2e-6, '210Pb': 6.9e-7, '228Ra': 6.9e-7, '226Ra': 2.8e-7, '232Th': 2.3e-7,
           '238U': 4.5e-8, '90Sr': 2.8e-8, '137Cs': 1.3e-8}
ORIGIN = {'210Po': '238U series', '210Pb': '238U series', '228Ra': '232Th series', '226Ra': '238U series',
          '232Th': '232Th series', '238U': '238U series', '90Sr': 'anthropogenic', '137Cs': 'anthropogenic'}
# age-specific coefficients (Sv/Bq): 1 y, 5 y, 10 y, 15 y, adult
E_AGE = {
    '210Po': [8.8e-6, 4.4e-6, 2.6e-6, 1.6e-6, 1.2e-6],
    '210Pb': [3.6e-6, 2.2e-6, 1.9e-6, 1.9e-6, 6.9e-7],
    '228Ra': [5.7e-6, 3.4e-6, 3.9e-6, 5.3e-6, 6.9e-7],
    '226Ra': [9.6e-7, 6.2e-7, 8.0e-7, 1.5e-6, 2.8e-7],
    '232Th': [4.5e-7, 3.5e-7, 2.9e-7, 2.5e-7, 2.3e-7],
    '238U':  [1.2e-7, 8.0e-8, 6.8e-8, 6.7e-8, 4.5e-8],
    '90Sr':  [7.3e-8, 4.7e-8, 6.0e-8, 8.0e-8, 2.8e-8],
    '137Cs': [1.2e-8, 9.6e-9, 1.0e-8, 1.3e-8, 1.3e-8],
}
AGES = ['1 y', '5 y', '10 y', '15 y', 'Adult']

# ------------------------------------------------------------- screening limits
rows = []
for nuc, e in E_ADULT.items():
    rows.append(dict(radionuclide=nuc, origin=ORIGIN[nuc], e_ing_Sv_per_Bq=e,
                     L_f1_Bqkg=D_REF / (1.0 * M_REF * e), L_f01_Bqkg=D_REF / (0.1 * M_REF * e)))
lim = pd.DataFrame(rows).set_index('radionuclide')
lim.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_screening_limits.csv'), float_format='%.10g')
print(lim.round(3))

age_rows = []
for nuc, es in E_AGE.items():
    Ls = [D_REF / (M_REF * e) for e in es]
    age_rows.append(dict(radionuclide=nuc, **{f'e_{a}': e for a, e in zip(AGES, es)}, **{f'L_{a}': L for a, L in zip(AGES, Ls)},
                         max_tightening=Ls[-1] / min(Ls), most_restrictive_age=AGES[int(np.argmin(Ls))]))
age = pd.DataFrame(age_rows).set_index('radionuclide')
age.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_age_limits.csv'), float_format='%.10g')
print(age[[f'L_{a}' for a in AGES] + ['max_tightening', 'most_restrictive_age']].round(2))

# ------------------------------------------------------------- indices for the flours
L226, L228 = lim.loc['226Ra', 'L_f1_Bqkg'], lim.loc['228Ra', 'L_f1_Bqkg']
df = pub[['sample_code', 'Ra226_Bqkg', 'Ra226_unc', 'Ra228_Bqkg', 'Ra228_unc', 'K40_Bqkg', 'K40_unc',
          'consumption_kg_yr', 'E_ing_published_mSv_yr', 'processing_category']].copy()
df['Raeq_Bqkg'] = df['Ra226_Bqkg'] + 1.43 * df['Ra228_Bqkg'] + 0.077 * df['K40_Bqkg']
df['Raeq_K40_share'] = 0.077 * df['K40_Bqkg'] / df['Raeq_Bqkg']
df['Hex'] = df['Ra226_Bqkg'] / 370 + df['Ra228_Bqkg'] / 259 + df['K40_Bqkg'] / 4810
df['Hin'] = df['Ra226_Bqkg'] / 185 + df['Ra228_Bqkg'] / 259 + df['K40_Bqkg'] / 4810
df['Hex_K40_share'] = (df['K40_Bqkg'] / 4810) / df['Hex']
df['Hdiet_f1'] = df['Ra226_Bqkg'] / L226 + df['Ra228_Bqkg'] / L228
df['Hdiet_f1_unc'] = np.sqrt((df['Ra226_unc'] / L226) ** 2 + (df['Ra228_unc'] / L228) ** 2)
df['Hdiet_f01'] = 0.1 * df['Hdiet_f1']
df['f_real'] = df['consumption_kg_yr'] / M_REF            # population-average (national per-capita) dietary fraction
df['Hdiet_real'] = df['f_real'] * df['Hdiet_f1']            # population-average scenario
df['E_Ra_mSv_yr'] = df['Hdiet_real'] * D_REF * 1e3
df['f_habitual'] = M_HABITUAL / M_REF                       # hypothetical habitual consumer, 20 g d-1
df['Hdiet_habitual'] = df['f_habitual'] * df['Hdiet_f1']
df['Hdiet_habitual_unc'] = df['f_habitual'] * df['Hdiet_f1_unc']
df['Ra228_share_Hdiet'] = (df['Ra228_Bqkg'] / L228) / df['Hdiet_f1']

def band(h):
    return 'I' if h <= 0.1 else 'II' if h <= 1 else 'III' if h <= 10 else 'IV'
df['band_f1'] = df['Hdiet_f1'].apply(band)
df['band_real'] = df['Hdiet_real'].apply(band)
df['band_habitual'] = df['Hdiet_habitual'].apply(band)
df['exceeds_f1'] = df['Hdiet_f1'] > 1

# ranks (1 = highest)
for col in ['Raeq_Bqkg', 'Hex', 'Hdiet_f1', 'Hdiet_real']:
    df[f'rank_{col}'] = df[col].rank(ascending=False, method='min').astype(int)
df['rank_change_Raeq_to_Hdiet_f1'] = df['rank_Raeq_Bqkg'] - df['rank_Hdiet_f1']
df['rank_change_Raeq_to_Hdiet_real'] = df['rank_Raeq_Bqkg'] - df['rank_Hdiet_real']
df = df.sort_values('Hdiet_f1', ascending=False)
df.to_csv(os.path.join(C.RESULTS_DIR, 'indices_comparison.csv'), float_format='%.10g')
pd.set_option('display.width', 250)
print(df[['Raeq_Bqkg', 'Raeq_K40_share', 'Hex', 'Hin', 'Hdiet_f1', 'Hdiet_real', 'band_f1', 'band_real',
          'rank_Raeq_Bqkg', 'rank_Hdiet_f1', 'rank_Hdiet_real']].round(3))

# correlations between indices
rho_ex_f1 = stats.spearmanr(df['Hex'], df['Hdiet_f1']).statistic
r_ex_f1 = stats.pearsonr(df['Hex'], df['Hdiet_f1']).statistic
rho_ex_real = stats.spearmanr(df['Hex'], df['Hdiet_real']).statistic
r_ex_real = stats.pearsonr(df['Hex'], df['Hdiet_real']).statistic
summary = dict(
    L226_f1=L226, L228_f1=L228,
    n_exceed_f1=int(df['exceeds_f1'].sum()), exceed_f1=list(df.index[df['exceeds_f1']]),
    all_band_I_real=bool((df['band_real'] == 'I').all()), max_Hdiet_real=float(df['Hdiet_real'].max()),
    max_Hdiet_real_flour=df['Hdiet_real'].idxmax(),
    spearman_Hex_Hdiet_f1=float(rho_ex_f1), pearson_Hex_Hdiet_f1=float(r_ex_f1),
    spearman_Hex_Hdiet_real=float(rho_ex_real), pearson_Hex_Hdiet_real=float(r_ex_real),
    K40_share_Raeq_min=float(df['Raeq_K40_share'].min()), K40_share_Raeq_max=float(df['Raeq_K40_share'].max()),
    n_flours_K40_share_above_50pct=int((df['Raeq_K40_share'] > 0.5).sum()),
    Raeq_max=float(df['Raeq_Bqkg'].max()), Hex_max=float(df['Hex'].max()),
    Hdiet_f1_range=[float(df['Hdiet_f1'].min()), float(df['Hdiet_f1'].max())],
    ELCR_per_unit_Hdiet=D_REF * 70 * 0.057,
    Cs137_L_f01=float(lim.loc['137Cs', 'L_f01_Bqkg']),
    f_habitual=float(M_HABITUAL / M_REF), M_habitual_kg_yr=float(M_HABITUAL),
    Hdiet_habitual_max=float(df['Hdiet_habitual'].max()), Hdiet_habitual_max_flour=df['Hdiet_habitual'].idxmax(),
    n_band_II_habitual=int((df['band_habitual'] == 'II').sum()), band_II_habitual=list(df.index[df['band_habitual'] == 'II']),
    Hdiet_cassava_north=float(df.loc['Cassava', 'Hdiet_f1'] * M_NORTH_CASSAVA / M_REF), M_north_cassava_kg_yr=M_NORTH_CASSAVA,
    Hdiet_habitual_range=[float(df['Hdiet_habitual'].min()), float(df['Hdiet_habitual'].max())],
)
json.dump(summary, open(os.path.join(C.RESULTS_DIR, 'indices_summary.json'), 'w'), indent=1, ensure_ascii=False)
print(json.dumps(summary, indent=1, ensure_ascii=False))
