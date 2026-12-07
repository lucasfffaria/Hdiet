# -*- coding: utf-8 -*-
"""
config.py — shared configuration for the FTIR–radiometric integration pipeline.

All pipeline scripts import this file. Paths are relative to the repository root
(the folder that contains pipeline/, data/ and results/).
"""
import os

# --------------------------------------------------------------------------
# Paths (relative to the repository root = folder that contains 'pipeline/')
# --------------------------------------------------------------------------
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
DATA_DIR = os.path.join(ROOT, 'data')
FTIR_DIR = os.path.join(DATA_DIR, 'FTIR')
RESULTS_DIR = os.path.join(ROOT, 'results')
os.makedirs(RESULTS_DIR, exist_ok=True)

# --------------------------------------------------------------------------
# Sample dictionary: file stem -> (short English label, Portuguese label)
# --------------------------------------------------------------------------
SAMPLES = {
    'SO_72_Acai.0.dpt':         ('Açaí',          'Açaí'),
    'SO_72_Araruta.0.dpt':      ('Arrowroot',     'Araruta'),
    'SO_72_Babacu.0.dpt':       ('Babassu',       'Babaçu'),
    'SO_72_Caju.0.dpt':         ('Cashew nut',    'Caju'),
    'SO_72_Cara_Roxo.0.dpt':    ('Cará-roxo',     'Cará-roxo'),
    'SO_72_Inhame_15_08.0.dpt': ('Yam',           'Inhame'),
    'SO_72_Jaboticaba.0.dpt':   ('Jabuticaba',    'Jabuticaba'),
    'SO_72_Jatoba.0.dpt':       ('Jatobá',        'Jatobá'),
    'SO_72_Mandioca.0.dpt':     ('Cassava',       'Mandioca'),
    'SO_72_Maracuja.0.dpt':     ('Passion fruit', 'Maracujá'),
    'SO_72_Para.0.dpt':         ('Brazil nut',    'Castanha-do-Pará'),
    'SO_72_Tapioca.0.dpt':      ('Tapioca',       'Tapioca'),
}
ORDER = ['Brazil nut', 'Cashew nut', 'Açaí', 'Passion fruit', 'Jabuticaba', 'Jatobá',
         'Yam', 'Cará-roxo', 'Babassu', 'Cassava', 'Tapioca', 'Arrowroot']

# Spectra acquired against a contaminated background (transmittance > 100 %)
COMPROMISED = ['Açaí', 'Arrowroot', 'Babassu', 'Jabuticaba', 'Cassava']
CLEAN = [s for s in ORDER if s not in COMPROMISED]

# --------------------------------------------------------------------------
# Spectral processing parameters
# --------------------------------------------------------------------------
GRID_MIN, GRID_MAX, GRID_STEP = 400.0, 3998.0, 1.0      # common wavenumber grid (cm-1)
SG_WINDOW, SG_POLY = 15, 2                               # Savitzky–Golay smoothing
PCA_WINDOWS = [(2800, 3050), (800, 1800)]                # windows used for PCA
NOISE_ABS = 0.0025                                       # absorbance noise tolerance

# Band windows (cm-1) for targeted descriptors
BANDS = {
    'OH_3600_3050':      (3050, 3600),   # O–H stretching (water, hydroxyls)
    'CH_3000_2800':      (2800, 3000),   # aliphatic C–H stretching (lipids)
    'CO_ester_1770_1700':(1700, 1770),   # C=O stretching, esters/triglycerides
    'AmideI_1700_1600':  (1600, 1700),   # amide I (+ water bending)
    'AmideII_1580_1500': (1500, 1580),   # amide II
    'COO_1450_1380':     (1380, 1450),   # CH2/COO- symmetric, carbohydrate CH bending
    'CO_1180_950':       (950, 1180),    # C–O / C–C / C–O–C, starch & polysaccharides
    'Fingerprint_950_800':(800, 950),    # skeletal / anomeric region
}
