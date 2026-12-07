# -*- coding: utf-8 -*-
"""
07_hdiet_scenarios.py
---------------------
Step 7: intake-explicit readings of the Dietary Hazard Index and sensitivity analyses.

1. Screening limits per daily intake, L_i(m) = D_ref / (m * e_ing,i), for m = 1, 10, 20, 50
   and 100 g d-1 of the food as marketed (identical to Eq. 7 with f = m/M).
2. Critical intakes of each flour: the daily intake (g d-1) at which the partial index
   Hdiet,Ra reaches 0.1 and 1 (with the propagated radiometric uncertainty).
3. Band sensitivity: (a) boundaries scaled by 0.5, 1/sqrt(10), sqrt(10) and 2; (b) intake
   scaled (population-average x0.5, x2, x10; habitual 10, 50, 100 g d-1); (c) Monte Carlo
   probability that the radiometric uncertainty changes the band (normal, truncated at 0).
4. Headroom for unmeasured nuclides: concentration of 210Pb or of 210Po that would, alone,
   raise each flour to the next band boundary; equilibrium bound for 228Th.
5. Codex comparison (137Cs, 90Sr; adults and infants) and infant scenario with the Codex
   infant consumption (200 kg y-1) and two coefficient conventions: intake during the first
   year of life (Codex) and 1-year-olds (IAEA-TECDOC-2011).
6. Agreement between a potassium-free radium equivalent (C_Ra + 1.43 C_228Ra) and Hdiet,Ra.
7. Multi-commodity sum over the thirteen flours at population-average intake.
8. Nominal lifetime risk indicator (Eq. 10) for the Supplementary Material only.
9. Potassium: concordance metrics between K derived from 40K and EDXRF K.

Outputs (results/): hdiet_limits_per_intake.csv, hdiet_critical_intakes.csv,
hdiet_band_sensitivity.csv, hdiet_band_uncertainty.csv, hdiet_headroom.csv,
hdiet_codex_comparison.csv, hdiet_infant_limits.csv, hdiet_infant_flours.csv,
hdiet_scenarios_summary.csv,
hdiet_elcr.csv, k_agreement.csv
"""
import os
import numpy as np, pandas as pd
from scipy import stats
import config as C

rng = np.random.default_rng(20261130)
pub = pd.read_csv(os.path.join(C.DATA_DIR, 'published_data.csv')).set_index('sample')
D_REF, M_REF = 1e-3, 550.0
E_ADULT = {'210Po': 1.2e-6, '210Pb': 6.9e-7, '228Ra': 6.9e-7, '226Ra': 2.8e-7, '232Th': 2.3e-7,
           '238U': 4.5e-8, '90Sr': 2.8e-8, '137Cs': 1.3e-8}
E_1Y = {'210Po': 8.8e-6, '210Pb': 3.6e-6, '228Ra': 5.7e-6, '226Ra': 9.6e-7, '232Th': 4.5e-7,
        '238U': 1.2e-7, '90Sr': 7.3e-8, '137Cs': 1.2e-8}
# ICRP 72 coefficients for the 3-month age group (intake during the first year of life); Codex pairs the infant
# coefficient with 200 kg y-1 (Annex 2 of CXS 193-1995: E = 1000 x 200 x 2.1e-5 mSv/Bq x 0.1 for 137Cs)
E_3MO = {'210Po': 2.6e-5, '210Pb': 8.4e-6, '228Ra': 3.0e-5, '226Ra': 4.7e-6, '232Th': 4.6e-6,
         '238U': 3.4e-7, '90Sr': 2.3e-7, '137Cs': 2.1e-8}
M_INFANT = 200.0
E_TH228_ADULT = 7.2e-8          # ICRP 72, adult ingestion, 228Th
BOUNDS = [0.1, 1.0, 10.0]
DAILY = [1, 10, 20, 50, 100]    # g d-1


def band(h, b=BOUNDS):
    return 'I' if h <= b[0] else 'II' if h <= b[1] else 'III' if h <= b[2] else 'IV'


# ------------------------------------------------------------------ 1. limits per daily intake
rows = []
for nuc, e in E_ADULT.items():
    row = dict(radionuclide=nuc, e_ing=e, L_f1=D_REF / (M_REF * e), L_f01=D_REF / (0.1 * M_REF * e))
    for g in DAILY:
        m = g * 365.0 / 1000.0
        row[f'L_{g}gd'] = D_REF / (m * e)
    rows.append(row)
lim = pd.DataFrame(rows).set_index('radionuclide')
lim.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_limits_per_intake.csv'), float_format='%.10g')

# ------------------------------------------------------------------ flour quantities
df = pub[['Ra226_Bqkg', 'Ra226_unc', 'Ra228_Bqkg', 'Ra228_unc', 'K40_Bqkg', 'consumption_kg_yr']].copy()
df['dose_per_kg_Sv'] = df['Ra226_Bqkg'] * E_ADULT['226Ra'] + df['Ra228_Bqkg'] * E_ADULT['228Ra']   # Sv per kg eaten
df['dose_per_kg_unc'] = np.sqrt((df['Ra226_unc'] * E_ADULT['226Ra']) ** 2 + (df['Ra228_unc'] * E_ADULT['228Ra']) ** 2)
df['H_f1'] = df['dose_per_kg_Sv'] * M_REF / D_REF
df['H_f1_unc'] = df['dose_per_kg_unc'] * M_REF / D_REF
df['H_pop'] = df['dose_per_kg_Sv'] * df['consumption_kg_yr'] / D_REF
M_HAB = 20 * 0.365
df['H_hab20'] = df['dose_per_kg_Sv'] * M_HAB / D_REF

# ------------------------------------------------------------------ 2. critical intakes
ci = pd.DataFrame(index=df.index)
for h in (0.1, 1.0):
    m_kg = h * D_REF / df['dose_per_kg_Sv']                         # kg y-1
    ci[f'critical_intake_H{h:g}_gd'] = m_kg * 1000 / 365.0
    ci[f'critical_intake_H{h:g}_gd_unc'] = ci[f'critical_intake_H{h:g}_gd'] * df['dose_per_kg_unc'] / df['dose_per_kg_Sv']
ci['pop_intake_gd'] = df['consumption_kg_yr'] * 1000 / 365.0
ci['margin_pop_to_H0.1'] = ci['critical_intake_H0.1_gd'] / ci['pop_intake_gd']
ci['H_f1'] = df['H_f1']
ci = ci.sort_values('critical_intake_H0.1_gd')
ci.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_critical_intakes.csv'), float_format='%.10g')

# ------------------------------------------------------------------ 3. band sensitivity
scen = {'f = 1': df['H_f1'], 'f = 0.1': 0.1 * df['H_f1'], 'population average': df['H_pop'],
        'habitual 20 g/d': df['H_hab20']}
ref_bands = {k: v.apply(band) for k, v in scen.items()}
srows = []
for fac_name, fac in (('x0.5', 0.5), ('x1/sqrt(10)', 10 ** -0.5), ('x sqrt(10)', 10 ** 0.5), ('x2', 2.0)):
    b = [x * fac for x in BOUNDS]
    for k, v in scen.items():
        nb = v.apply(lambda h: band(h, b))
        ch = list(v.index[nb != ref_bands[k]])
        srows.append(dict(analysis='band boundaries', variant=f'boundaries {fac_name} ({b[0]:.3g}/{b[1]:.3g}/{b[2]:.3g})',
                          scenario=k, n_changed=len(ch), flours_changed='; '.join(ch)))
for fac in (0.5, 2.0, 10.0):
    v = df['H_pop'] * fac
    nb = v.apply(band); ch = list(v.index[nb != ref_bands['population average']])
    srows.append(dict(analysis='intake', variant=f'population-average intake x{fac:g}', scenario='population average',
                      n_changed=len(ch), flours_changed='; '.join(ch)))
for g in (10, 50, 100):
    v = df['dose_per_kg_Sv'] * g * 0.365 / D_REF
    nb = v.apply(band); ch = list(v.index[nb != ref_bands['habitual 20 g/d']])
    srows.append(dict(analysis='intake', variant=f'habitual intake {g} g/d (instead of 20)', scenario='habitual',
                      n_changed=len(ch), flours_changed='; '.join(ch) + ('' if not ch else ' -> ' + '; '.join(nb[ch]))))
sens = pd.DataFrame(srows)
sens.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_band_sensitivity.csv'), index=False)

N = 200000
urows = []
for s in df.index:
    r226 = np.clip(rng.normal(df.loc[s, 'Ra226_Bqkg'], df.loc[s, 'Ra226_unc'], N), 0, None)
    r228 = np.clip(rng.normal(df.loc[s, 'Ra228_Bqkg'], df.loc[s, 'Ra228_unc'], N), 0, None)
    d = r226 * E_ADULT['226Ra'] + r228 * E_ADULT['228Ra']
    row = dict(sample=s)
    for k, mult in (('f = 1', M_REF), ('population average', df.loc[s, 'consumption_kg_yr']), ('habitual 20 g/d', M_HAB)):
        h = d * mult / D_REF
        ref = band(float(df.loc[s, 'dose_per_kg_Sv'] * mult / D_REF))
        bands = np.where(h <= 0.1, 'I', np.where(h <= 1, 'II', np.where(h <= 10, 'III', 'IV')))
        row[f'P_band_change_{k}'] = float(np.mean(bands != ref))
    urows.append(row)
unc = pd.DataFrame(urows).set_index('sample')
unc.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_band_uncertainty.csv'), float_format='%.10g')

# ------------------------------------------------------------------ 4. headroom
hrows = []
for s in df.index:
    for k, m in (('f = 1', M_REF), ('population average', df.loc[s, 'consumption_kg_yr']), ('habitual 20 g/d', M_HAB)):
        h = float(df.loc[s, 'dose_per_kg_Sv'] * m / D_REF)
        nxt = next((b for b in BOUNDS if h <= b), np.inf)
        dh = nxt - h
        hrows.append(dict(sample=s, scenario=k, intake_kg_y=m, H_Ra=h, band_lower_bound=band(h), next_boundary=nxt,
                          headroom_H=dh, Pb210_to_next_band_Bqkg=dh * D_REF / (m * E_ADULT['210Pb']),
                          Po210_to_next_band_Bqkg=dh * D_REF / (m * E_ADULT['210Po'])))
head = pd.DataFrame(hrows)
head.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_headroom.csv'), index=False, float_format='%.10g')
th228_share_eq = E_TH228_ADULT / E_ADULT['228Ra']                         # 228Th = 228Ra (secular equilibrium)
th228_share_te = 1.498 * th228_share_eq                                   # transient equilibrium ratio 228Th/228Ra ~ 1.5
df['Th228_bound_rel'] = th228_share_te * df['Ra228_Bqkg'] * E_ADULT['228Ra'] / df['dose_per_kg_Sv']

# ------------------------------------------------------------------ 5. Codex comparison and infants
codex = []
for nuc, gl in (('137Cs', 1000.0), ('90Sr', 100.0)):
    for grp, M, e in (('adult', 550.0, E_ADULT[nuc]), ('infant (3 mo)', M_INFANT, E_3MO[nuc])):
        unr = D_REF / (0.1 * M * e)
        codex.append(dict(radionuclide=nuc, group=grp, M_kg_y=M, IPF=0.1, e_ing=e, unrounded_Bqkg=unr,
                          codex_GL_Bqkg=gl, dose_at_GL_mSv=gl * 0.1 * M * e * 1e3, ratio_unrounded_to_GL=unr / gl,
                          Hdiet_L_f01_adult=D_REF / (0.1 * M_REF * E_ADULT[nuc])))
codex = pd.DataFrame(codex)
codex.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_codex_comparison.csv'), index=False, float_format='%.10g')
inf = []
for nuc in E_ADULT:
    La = D_REF / (M_REF * E_ADULT[nuc]); L1_adultM = D_REF / (M_REF * E_1Y[nuc])
    Linf = D_REF / (M_INFANT * E_3MO[nuc])
    inf.append(dict(radionuclide=nuc, e_adult=E_ADULT[nuc], e_1y=E_1Y[nuc], e_3mo=E_3MO[nuc], L_adult=La,
                    L_1y_M550=L1_adultM, L_infant_M200=Linf,
                    tightening_coefficient_only_1y=La / L1_adultM, tightening_infant_codex=La / Linf))
inf = pd.DataFrame(inf).set_index('radionuclide')
# illustrative infant intake of flour (dry product), Codex infant construction for the coefficients
infl = []
for s_ in pub.index:
    r = pub.loc[s_]
    dpk = r['Ra226_Bqkg'] * E_3MO['226Ra'] + r['Ra228_Bqkg'] * E_3MO['228Ra']     # Sv per kg of flour
    dpk1 = r['Ra226_Bqkg'] * E_1Y['226Ra'] + r['Ra228_Bqkg'] * E_1Y['228Ra']        # 1-year coefficients (IAEA-TECDOC-2011 convention)
    infl.append(dict(sample=s_, Sv_per_kg_infant=dpk, H_infant_10gd=3.65 * dpk / D_REF,
                     H_infant_20gd=7.30 * dpk / D_REF, critical_intake_infant_gd=0.1 * D_REF / dpk / 365 * 1000,
                     H_infant1y_10gd=3.65 * dpk1 / D_REF, critical_intake_infant1y_gd=0.1 * D_REF / dpk1 / 365 * 1000,
                     H_adult_10gd=3.65 * (r['Ra226_Bqkg'] * E_ADULT['226Ra'] + r['Ra228_Bqkg'] * E_ADULT['228Ra']) / D_REF))
pd.DataFrame(infl).set_index('sample').to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_infant_flours.csv'), float_format='%.10g')
inf.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_infant_limits.csv'), float_format='%.10g')

# ------------------------------------------------------------------ 6. potassium-free radium equivalent
raeq_nok = df['Ra226_Bqkg'] + 1.43 * df['Ra228_Bqkg']
raeq = raeq_nok + 0.077 * df['K40_Bqkg']
agree = dict(spearman_RaeqNoK_Hf1=stats.spearmanr(raeq_nok, df['H_f1']).statistic,
             pearson_RaeqNoK_Hf1=stats.pearsonr(raeq_nok, df['H_f1']).statistic,
             spearman_Raeq_Hf1=stats.spearmanr(raeq, df['H_f1']).statistic,
             spearman_RaeqNoK_Hpop=stats.spearmanr(raeq_nok, df['H_pop']).statistic,
             spearman_Hf1_Hpop=stats.spearmanr(df['H_f1'], df['H_pop']).statistic,
             spearman_intake_Hpop=stats.spearmanr(df['consumption_kg_yr'], df['H_pop']).statistic)

# ------------------------------------------------------------------ 7. multi-commodity sum
sum_f = float(df['consumption_kg_yr'].sum() / M_REF)
sum_H = float(df['H_pop'].sum())

# ------------------------------------------------------------------ 8. ELCR (Supplementary Material only)
el = pd.DataFrame({'ELCR_f1': df['H_f1'] * D_REF * 70 * 0.057, 'ELCR_pop': df['H_pop'] * D_REF * 70 * 0.057,
                   'ELCR_hab20': df['H_hab20'] * D_REF * 70 * 0.057})
el.to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_elcr.csv'), float_format='%.10g')

# ------------------------------------------------------------------ 9. potassium agreement
k = pub[['K40_Bqkg', 'K_xrf_mgkg']].dropna()
kg = k['K40_Bqkg'] / 31.7; kx = k['K_xrf_mgkg'] / 1000.0
lr = np.log10(kx / kg)
def lin_ccc(x, y):
    sxy = np.cov(x, y, ddof=1)[0, 1]
    return 2 * sxy / (np.var(x, ddof=1) + np.var(y, ddof=1) + (np.mean(x) - np.mean(y)) ** 2)
kag = dict(n=len(k), spearman=stats.spearmanr(kg, kx).statistic, pearson_log=stats.pearsonr(np.log10(kg), np.log10(kx)).statistic,
           lin_ccc_linear=lin_ccc(kg.values, kx.values), lin_ccc_log=lin_ccc(np.log10(kg.values), np.log10(kx.values)),
           geometric_mean_ratio=10 ** lr.mean(), ratio_LoA_low=10 ** (lr.mean() - 1.96 * lr.std(ddof=1)),
           ratio_LoA_high=10 ** (lr.mean() + 1.96 * lr.std(ddof=1)), median_ratio=float(np.median(kx / kg)))
pd.DataFrame([kag]).to_csv(os.path.join(C.RESULTS_DIR, 'k_agreement.csv'), index=False, float_format='%.10g')

summary = dict(**agree, sum_f_population=sum_f, sum_H_population=sum_H,
               Th228_bound_eq_share_of_228Ra_term=th228_share_eq, Th228_bound_te_share_of_228Ra_term=th228_share_te,
               Th228_bound_rel_increase_min=float(df['Th228_bound_rel'].min()), Th228_bound_rel_increase_max=float(df['Th228_bound_rel'].max()),
               H_f1_rel_unc_min=float((df['H_f1_unc'] / df['H_f1']).min()), H_f1_rel_unc_max=float((df['H_f1_unc'] / df['H_f1']).max()))
pd.Series(summary).to_csv(os.path.join(C.RESULTS_DIR, 'hdiet_scenarios_summary.csv'), header=['value'])

pd.set_option('display.width', 220)
print(lim.round(3).to_string())
print(ci.round(3).to_string())
print(sens.to_string())
print(unc.round(3).to_string())
print(head[head.scenario != 'f = 1'].round(3).to_string())
print(codex.round(3).to_string())
print(inf.round(3).to_string())
print(pd.Series(summary).round(4).to_string())
print(pd.Series(kag).round(4).to_string())
