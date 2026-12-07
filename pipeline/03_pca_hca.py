# -*- coding: utf-8 -*-
"""
03_pca_hca.py
-------------
Step 3 of the pipeline: unsupervised chemometrics.

Pre-processing: area-normalised, baseline-corrected absorbance restricted to the
analysis windows (3050–2800 and 1800–800 cm-1), followed by standard normal
variate (SNV) scaling of each spectrum and mean-centring.

PCA (model A, primary): fitted on the seven spectra acquired against a clean
background. The three background-corrected spectra (arrowroot, cassava,
jabuticaba) are *projected* onto the model — they do not influence the loadings,
so that any residual correction artefact cannot create a spurious component.
PCA (model B, sensitivity): fitted on all ten usable spectra.

HCA: Ward's minimum-variance linkage on Euclidean distances between the SNV
spectra, for the ten usable spectra (and for the seven clean spectra);
cophenetic correlation and the three-cluster solution are reported.

Outputs (results/): pca_A_scores.csv, pca_A_loadings.csv, pca_A_variance.csv,
pca_B_scores.csv, pca_B_loadings.csv, pca_B_variance.csv, hca_linkage_10.csv,
hca_linkage_7.csv, hca_clusters.csv, pca_matrix_snv.csv
"""
import os
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster, cophenet
from scipy.spatial.distance import pdist
import config as C

norm = pd.read_csv(os.path.join(C.RESULTS_DIR, 'absorbance_normalized.csv'), index_col=0)
status = pd.read_csv(os.path.join(C.RESULTS_DIR, 'samples_status.csv'), index_col=0)['status']
grid = norm.index.values.astype(float)
mask = np.zeros_like(grid, dtype=bool)
for lo, hi in C.PCA_WINDOWS:
    mask |= (grid >= lo) & (grid <= hi)
wn = grid[mask]

usable = [s for s in C.ORDER if status[s] != 'excluded']
clean = [s for s in usable if status[s] == 'clean']
corrected = [s for s in usable if status[s] == 'corrected']

X = np.vstack([np.clip(norm[s].values[mask], 0, None) for s in usable])
Xsnv = (X - X.mean(axis=1, keepdims=True)) / X.std(axis=1, keepdims=True)
snv_df = pd.DataFrame(Xsnv.T, index=wn, columns=usable); snv_df.index.name = 'wavenumber_cm-1'
snv_df.to_csv(os.path.join(C.RESULTS_DIR, 'pca_matrix_snv.csv'), float_format='%.5f')

def pca_fit(M):
    mu = M.mean(axis=0)
    Mc = M - mu
    U, S, Vt = np.linalg.svd(Mc, full_matrices=False)
    scores = U * S
    var = S ** 2 / (len(M) - 1)
    return mu, Vt, scores, var / var.sum()

# --- model A: clean spectra only, corrected projected
idx_clean = [usable.index(s) for s in clean]
idx_corr = [usable.index(s) for s in corrected]
muA, VtA, scA, evA = pca_fit(Xsnv[idx_clean])
ncomp = min(5, len(clean) - 1)
proj = (Xsnv[idx_corr] - muA) @ VtA.T
scoresA = pd.DataFrame(np.vstack([scA[:, :ncomp], proj[:, :ncomp]]), index=clean + corrected,
                       columns=[f'PC{i+1}' for i in range(ncomp)])
scoresA['status'] = [status[s] for s in scoresA.index]
scoresA.to_csv(os.path.join(C.RESULTS_DIR, 'pca_A_scores.csv'), float_format='%.10g')
pd.DataFrame(VtA[:ncomp].T, index=wn, columns=[f'PC{i+1}' for i in range(ncomp)]).rename_axis('wavenumber_cm-1') \
    .to_csv(os.path.join(C.RESULTS_DIR, 'pca_A_loadings.csv'), float_format='%.6f')
pd.DataFrame({'explained_variance_ratio': evA[:ncomp]}, index=[f'PC{i+1}' for i in range(ncomp)]) \
    .to_csv(os.path.join(C.RESULTS_DIR, 'pca_A_variance.csv'), float_format='%.10g')
print('PCA model A (7 clean spectra) explained variance:', np.round(100 * evA[:4], 1))
print(scoresA.round(2))

# --- model B: all usable spectra
muB, VtB, scB, evB = pca_fit(Xsnv)
ncompB = min(5, len(usable) - 1)
scoresB = pd.DataFrame(scB[:, :ncompB], index=usable, columns=[f'PC{i+1}' for i in range(ncompB)])
scoresB['status'] = [status[s] for s in usable]
scoresB.to_csv(os.path.join(C.RESULTS_DIR, 'pca_B_scores.csv'), float_format='%.10g')
pd.DataFrame(VtB[:ncompB].T, index=wn, columns=[f'PC{i+1}' for i in range(ncompB)]).rename_axis('wavenumber_cm-1') \
    .to_csv(os.path.join(C.RESULTS_DIR, 'pca_B_loadings.csv'), float_format='%.6f')
pd.DataFrame({'explained_variance_ratio': evB[:ncompB]}, index=[f'PC{i+1}' for i in range(ncompB)]) \
    .to_csv(os.path.join(C.RESULTS_DIR, 'pca_B_variance.csv'), float_format='%.10g')
print('\nPCA model B (10 usable spectra) explained variance:', np.round(100 * evB[:4], 1))
print(scoresB.round(2))

# --- HCA
for name, labs in (('10', usable), ('7', clean)):
    M = Xsnv[[usable.index(s) for s in labs]]
    D = pdist(M, metric='euclidean')
    Z = linkage(D, method='ward')
    coph = cophenet(Z, D)[0]
    pd.DataFrame(Z, columns=['idx1', 'idx2', 'distance', 'n']).to_csv(os.path.join(C.RESULTS_DIR, f'hca_linkage_{name}.csv'), index=False)
    pd.Series(labs, name='sample').to_csv(os.path.join(C.RESULTS_DIR, f'hca_labels_{name}.csv'), index=False)
    print(f'\nHCA ({name} spectra): cophenetic correlation = {coph:.3f}')
    if name == '10':
        cl3 = fcluster(Z, 3, criterion='maxclust'); cl2 = fcluster(Z, 2, criterion='maxclust')
        clus = pd.DataFrame({'cluster_k2': cl2, 'cluster_k3': cl3, 'status': [status[s] for s in labs]}, index=labs)
        clus.to_csv(os.path.join(C.RESULTS_DIR, 'hca_clusters.csv'))
        print(clus)
