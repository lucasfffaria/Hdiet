# Dietary Hazard Index (H<sub>diet</sub>) and ATR-FTIR characterisation of Brazilian sociobiodiversity flours: data and analysis code

This repository contains the input data, the analysis code and the numerical results of the article *A Dietary Hazard Index (H<sub>diet</sub>) for screening radionuclides in food: application to biodiversity-sourced Brazilian flours with complementary ATR-FTIR characterisation* (L. Faria da Silva et al.). The pipeline in `pipeline/` regenerates every file in `results/` from the files in `data/`; the tables and figures of the article and of its Supplementary Material are built from these result files (see [Result files](#result-files)).

## Structure

```
data/
  FTIR/                   raw ATR-FTIR exports, one per flour (12 files, .dpt)
  published_data.csv      radiometric, elemental and consumption data of the 13 flours
  sample_metadata.csv     sample information (Table S1)
pipeline/                 analysis code: config.py, spectra_utils.py and steps 01–07
results/                  CSV outputs of the pipeline
```

## Data

**`data/FTIR/*.dpt`.** One mid-infrared spectrum for each of twelve flours (no spectrum is available for camu-camu). The spectra were recorded on a Bruker Alpha II FTIR spectrometer with a single-reflection diamond ATR accessory, at a nominal resolution of 4 cm⁻¹ with 32 co-added scans, and exported as comma-separated data-point tables (wavenumber in cm⁻¹, transmittance as a fraction). The correspondence between file names and flours is given by `SAMPLES` in `pipeline/config.py`. Five spectra were acquired against a contaminated background; how they are identified and treated is described in Section 2.4 of the article and in Section S2 of the Supplementary Material.

**`data/published_data.csv`.** Data of the thirteen flours published by Faria da Silva et al. (2026), reproduced without change. One row per flour.

| Column | Content |
|---|---|
| `sample`, `sample_code` | flour name and code (S1–S13) |
| `botanical_source`, `plant_part`, `processing_category` | botanical species, plant part and processing category (whole tissue, refined starch, pressed and roasted) |
| `Ra226_Bqkg`, `Ra226_unc`, `Ra228_Bqkg`, `Ra228_unc`, `K40_Bqkg`, `K40_unc` | activity concentrations and their uncertainties (Bq kg⁻¹ of the product as marketed), gamma spectrometry |
| `K_xrf_mgkg`, `Rb_mgkg`, `Sr_mgkg`, `Ba_mgkg`, `Zn_mgkg`, `Cu_mgkg` | element concentrations (mg kg⁻¹), EDXRF; empty where not determined |
| `CaO_pct`, `MgO_pct`, `K2O_pct`, `P2O5_pct`, `SiO2_pct` | oxide composition of the inorganic fraction (%), EDXRF |
| `consumption_kg_yr` | national per-capita consumption of the product (kg y⁻¹) |
| `E_ing_published_mSv_yr`, `IRBRF_published` | annual ingestion dose and Radiological Benefit–Risk Index for Food reported in the same study |

**`data/sample_metadata.csv`.** Content of Table S1: product and brand as stated on the purchase invoice, supplier and its location, invoice date, amount purchased, mass counted, bulk density, origin reported by Faria da Silva et al. (2026) (`origin_reported_in_ref1`), whether a purchase record exists (`purchase_record`) and botanical source. The file contains no personal data. Purchase records were not retained for the Brazil-nut and cashew-nut flours, and lot numbers, moisture and particle size were not recorded.

## Pipeline

| Step | Script | Content | Main outputs |
|---|---|---|---|
| 01 | `01_load_and_correct.py` | conversion of the exports to absorbance on a common 1 cm⁻¹ grid; negative-absorbance diagnostic of contaminated backgrounds; constrained spectral subtraction of the flagged spectra; smoothing, baseline correction and area normalisation | `absorbance_*.csv`, `diagnosis_negative_bands.csv`, `correction_report.csv`, `session_residue.csv`, `spectra_metadata.csv`, `samples_status.csv` |
| 02 | `02_descriptors.py` | band areas, peak heights, band-area ratios and Spectral Matrix Index (SMI) | `ftir_descriptors.csv` |
| 03 | `03_pca_hca.py` | principal component analysis (model A, seven artefact-free spectra; model B, ten usable spectra) and Ward hierarchical clustering | `pca_*.csv`, `hca_*.csv` |
| 04 | `04_integration.py` | integration with the published data; potassium from <sup>40</sup>K; Spearman correlations with permutation p-values, bootstrap confidence intervals, leave-one-out ranges and Benjamini–Hochberg adjustment; power of the Spearman test; class summaries | `integrated_dataset.csv`, `correlations_*.csv`, `k_consistency.csv`, `power_spearman.csv`, `class_summary.csv`, `processing_contrast.csv`, `hdiet_table.csv` |
| 05 | `05_hdiet_indices.py` | screening limits (Eq. 7), age-specific limits, building-material indices and H<sub>diet,Ra</sub> of the flours | `hdiet_screening_limits.csv`, `hdiet_age_limits.csv`, `indices_comparison.csv` |
| 06 | `06_qc_validation.py` | validation of the negative-absorbance diagnostic and of the constrained subtraction (synthetic contamination, threshold, noise, baseline drift, reference windows) | `qc_*.csv` |
| 07 | `07_hdiet_scenarios.py` | limits per daily intake (Eq. 9), critical intakes, band sensitivity, headroom for unmeasured radionuclides, Codex comparison and infant scenarios, lifetime risk indicator (Eq. 10), potassium agreement | `hdiet_*.csv`, `k_agreement.csv` |

Steps 01 and 05 also write two JSON files with details of the spectral correction and a summary of the index comparison (`correction_details.json`, `indices_summary.json`).

## How to run

Python 3.11 with NumPy, pandas and SciPy is required (tested with numpy 2.4.6, pandas 2.3.3 and scipy 1.17.1):

```
pip install numpy==2.4.6 pandas==2.3.3 scipy==1.17.1
```

From the repository root, run the steps in order:

```
python pipeline/01_load_and_correct.py
python pipeline/02_descriptors.py
python pipeline/03_pca_hca.py
python pipeline/04_integration.py
python pipeline/05_hdiet_indices.py
python pipeline/06_qc_validation.py
python pipeline/07_hdiet_scenarios.py
```

Each step reads the files written by the previous steps and writes its outputs to `results/`. A complete run takes less than a minute on a desktop computer. The random seeds of the permutation, bootstrap and Monte Carlo calculations are fixed; with Python 3.11 and these package versions, a complete run reproduces every CSV file in `results/` exactly.

## Parameters

* Spectral processing (`pipeline/config.py`): common wavenumber grid 400–3998 cm⁻¹ at 1 cm⁻¹, Savitzky–Golay smoothing (15 points, second order), analysis windows 3050–2800 and 1800–800 cm⁻¹, band windows of the descriptors. Negative-absorbance threshold (0.012 a.u.), reference windows and residue windows of the subtraction: `01_load_and_correct.py`.
* Dosimetry (`05_hdiet_indices.py`, `07_hdiet_scenarios.py`): reference dose D<sub>ref</sub> = 1 mSv y⁻¹; reference consumption M = 550 kg y⁻¹ (adults) and 200 kg y⁻¹ (infants); ICRP Publication 72 ingestion dose coefficients as compiled in ICRP Publication 119; interpretation bands I ≤ 0.1, II 0.1–1, III 1–10, IV > 10.
* Potassium (`04_integration.py`): specific activity of natural potassium, 31.7 Bq g⁻¹.
* Statistics (`04_integration.py`): 20 000 permutations, 5 000 bootstrap resamples, Benjamini–Hochberg adjustment within each family of tests.

## Result files

| Article or Supplementary Material | Result files |
|---|---|
| Table 1 | `samples_status.csv`, `integrated_dataset.csv` (with `data/published_data.csv`) |
| Table 3; Fig. 3b | `ftir_descriptors.csv` |
| Table 4 | `integrated_dataset.csv` (with `data/published_data.csv`) |
| Table 5 | `correlations_ftir_primary_clean7.csv`, `correlations_elemental_radiometric.csv` |
| Table 6 | `hdiet_screening_limits.csv`, `hdiet_limits_per_intake.csv` |
| Table 7; Fig. 5 | `indices_comparison.csv`, `hdiet_critical_intakes.csv` |
| Fig. 1 | `absorbance_normalized.csv` |
| Fig. 2 | `pca_A_scores.csv`, `pca_A_loadings.csv`, `pca_A_variance.csv` |
| Fig. 3a | `hca_linkage_7.csv`, `hca_labels_7.csv` |
| Fig. 4 | `k_consistency.csv`, `integrated_dataset.csv` |
| Fig. 6 | `hdiet_critical_intakes.csv` |
| Section 3.4 | `hca_clusters.csv` |
| Section 3.5 | `k_agreement.csv`, `processing_contrast.csv` |
| Sections 3.8–3.9 | `hdiet_table.csv`, `hdiet_scenarios_summary.csv` |
| Table S1 | `data/sample_metadata.csv` |
| Table S2; Fig. S1 | `diagnosis_negative_bands.csv`; Fig. S1 also plots the raw exports in `data/FTIR` |
| Table S3; Fig. S2 | `correction_report.csv`, `absorbance_relative.csv`, `absorbance_corrected.csv`, `session_residue.csv`, `correction_details.json` |
| Table S4 | `ftir_descriptors.csv` |
| Table S5a; Fig. S3a,b | `qc_threshold_margin.csv`, `qc_noise_level.csv`, `qc_noise_drift.csv`, `qc_anchor_residuals.csv`, `qc_window_variants.csv` |
| Table S5b; Fig. S3c,d | `qc_synthetic_recovery.csv`, `qc_synthetic_by_path.csv`, `qc_synthetic_summary.csv` |
| Table S6; Fig. S4 | `pca_A_scores.csv`, `pca_B_scores.csv`, `pca_B_loadings.csv`, `pca_B_variance.csv`, `hca_linkage_10.csv`, `hca_labels_10.csv` |
| Table S7a; Fig. S5 | `correlations_ftir_primary_clean7.csv`, `correlations_ftir_sensitivity_usable10.csv` |
| Table S7b | `correlations_elemental_radiometric.csv` |
| Table S8 | `power_spearman.csv` |
| Table S9 | `class_summary.csv`, `integrated_dataset.csv` |
| Table S10a; Fig. S6 | `hdiet_age_limits.csv`, `hdiet_infant_limits.csv` |
| Table S10b | `hdiet_infant_flours.csv` |
| Table S11 | `hdiet_codex_comparison.csv` |
| Table S12a | `hdiet_critical_intakes.csv`, `hdiet_band_uncertainty.csv` |
| Table S12b | `hdiet_band_sensitivity.csv` |
| Table S13 | `hdiet_headroom.csv` |
| Table S14 | `hdiet_elcr.csv` |
| Fig. S7 | `indices_comparison.csv`, `integrated_dataset.csv`; the Spearman coefficient between SMI and H<sub>diet,Ra</sub> equals the SMI–<sup>228</sup>Ra entry of `correlations_ftir_primary_clean7.csv`, because the two outcomes have identical ranks for the seven artefact-free spectra |

The remaining files document the spectral processing step by step: acquisition range and maximum transmittance of each export (`spectra_metadata.csv`), absorbance on the common grid before any correction (`absorbance_raw.csv`) and after baseline correction (`absorbance_baselined.csv`) and the SNV-scaled matrix analysed by PCA (`pca_matrix_snv.csv`).

## Provenance and limitations

* The activity concentrations, element concentrations and consumption data are those published by Faria da Silva et al. (2026); the gamma-ray and EDXRF spectra are not reanalysed here.
* Only <sup>226</sup>Ra and <sup>228</sup>Ra were measured among the dose-relevant radionuclides, so the index values of the flours are partial indices and lower bounds of the full index.
* Each flour is represented by one commercial product and one ATR-FTIR spectrum; the statistical unit is the flour product, and the correlations between spectral and radiometric data are exploratory.
* The consumption data are national per-capita averages that include non-consumers.

## Citation

If you use these data or code, please cite the article above and the source of the radiometric and elemental data:

L. Faria da Silva, E.L. Almeida, J.L. Thalhofer, C.O. Pastrana Orejuela, L. Barbosa da Silva, A. Xavier da Silva, Food Chem. 520, 149707 (2026). https://doi.org/10.1016/j.foodchem.2026.149707
