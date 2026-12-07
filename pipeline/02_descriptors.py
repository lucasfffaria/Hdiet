# -*- coding: utf-8 -*-
"""
02_descriptors.py
-----------------
Step 2 of the pipeline: targeted spectral descriptors.

From the baseline-corrected, area-normalised absorbance spectra
(results/absorbance_normalized.csv; total absorbance over the analysis
windows 3050–2800 + 1800–800 cm-1 = 1000 a.u.·cm-1) the script computes:

* integrated band areas (a.u.·cm-1) for the diagnostic windows defined in
  config.BANDS (aliphatic C–H, ester C=O, amide I, amide II, CH2/COO-,
  carbohydrate C–O, skeletal region);
* peak heights at fixed positions of the starch fingerprint
  (1150, 1080, 1047, 1022, 995, 930, 860 cm-1) and the short-range order
  ratios R1047/1022 and R995/1022 (van Soest et al., 1995; Capron et al., 2007);
* composition ratios relative to the carbohydrate C–O band;
* the Spectral Matrix Index, SMI = (A_CH + A_C=O + A_amideII) /
  (A_CH + A_C=O + A_amideII + A_C–O), bounded in [0, 1]: 0 = purely
  carbohydrate-dominated fingerprint, 1 = lipid/protein-dominated fingerprint.
  Amide I is not used in the index because of its overlap with the H–O–H
  bending band of water.
* two carbohydrate-share descriptors:
    carb_share_4band     = A_C–O / (A_CH + A_C=O + A_amideII + A_C–O) = 1 − SMI
                           (the quantity displayed in Fig. 3b; redundant with SMI,
                           therefore not used in the correlation analysis);
    carb_share_of_total  = A_C–O / 1000, i.e. the C–O band area as a fraction of the
                           total normalised absorbance over the analysis windows
                           (it is not 1 − SMI and is not used in the correlation
                           tables).

Outputs: results/ftir_descriptors.csv (all 12 samples, with status column)
"""
import os
import numpy as np, pandas as pd
import config as C
from spectra_utils import band_area, band_max

norm = pd.read_csv(os.path.join(C.RESULTS_DIR, 'absorbance_normalized.csv'), index_col=0)
status = pd.read_csv(os.path.join(C.RESULTS_DIR, 'samples_status.csv'), index_col=0)['status']
grid = norm.index.values.astype(float)

rows = []
for lab in C.ORDER:
    y = np.clip(norm[lab].values, 0, None)
    d = dict(sample=lab, status=status[lab])
    for name, (lo, hi) in C.BANDS.items():
        d['A_' + name] = band_area(grid, y, lo, hi)
    # peak heights (max within ±6 cm-1 of the nominal position)
    for pos in (1745, 1650, 1540, 1150, 1080, 1047, 1022, 995, 930, 860):
        h, w = band_max(grid, y, pos - 6, pos + 6)
        d[f'h{pos}'] = h
        d[f'wn{pos}'] = w
    A_CH = d['A_CH_3000_2800']; A_CO = d['A_CO_ester_1770_1700']
    A_AmI = d['A_AmideI_1700_1600']; A_AmII = d['A_AmideII_1580_1500']; A_carb = d['A_CO_1180_950']
    d['CH_to_carb'] = A_CH / A_carb
    d['ester_to_carb'] = A_CO / A_carb
    d['amideII_to_carb'] = A_AmII / A_carb
    d['amideI_to_carb'] = A_AmI / A_carb
    d['lipid_protein_to_carb'] = (A_CH + A_CO + A_AmII) / A_carb
    d['SMI'] = (A_CH + A_CO + A_AmII) / (A_CH + A_CO + A_AmII + A_carb)
    d['carb_share_of_total'] = A_carb / 1000.0                      # C–O area / total normalised area
    d['carb_share_4band'] = A_carb / (A_CH + A_CO + A_AmII + A_carb)  # = 1 − SMI (Fig. 3b)
    d['R1047_1022'] = d['h1047'] / d['h1022'] if d['h1022'] > 0 else np.nan
    d['R995_1022'] = d['h995'] / d['h1022'] if d['h1022'] > 0 else np.nan
    d['R1745_1022'] = d['h1745'] / d['h1022'] if d['h1022'] > 0 else np.nan
    rows.append(d)

desc = pd.DataFrame(rows).set_index('sample')
desc.to_csv(os.path.join(C.RESULTS_DIR, 'ftir_descriptors.csv'), float_format='%.10g')
cols = ['status', 'A_CH_3000_2800', 'A_CO_ester_1770_1700', 'A_AmideII_1580_1500', 'A_CO_1180_950',
        'SMI', 'CH_to_carb', 'ester_to_carb', 'amideII_to_carb', 'R1047_1022', 'R995_1022']
pd.set_option('display.width', 200)
print(desc[cols].round(3))
