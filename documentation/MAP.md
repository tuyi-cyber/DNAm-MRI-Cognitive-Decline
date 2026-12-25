# Analysis map

| Paper | Main source within the package |
|---|---|
| Table 1 and post-selection coverage | `analysis/02_frames`, `analysis/09_baseline/table1.py` and `analysis/pet_threshold.py` |
| Table 2 | Single-marker models in `analysis/01_submission` and model-frame checks in `analysis/02_frames` |
| Figures 2 and 3 | `figures/inputs.py`, `figures/figure2.py`, `figures/figure3.py` and `analysis/09_baseline/pearson.R` |
| eTable 1 | Tissue fractional anisotropy and agreement between FWF workflows in `analysis/13_diffusion` |
| eTable 2 | Random-effects comparisons and cluster-robust inference in `analysis/06_random`, with inputs from modules 02 and 10 |
| eTable 3 | Initial-score specifications in `analysis/05_initial`, with matched and robust model components in modules 03 and 04 |
| eTable 4 | Coverage and visit summaries in modules 01 and 02 |
| eTable 5A–C | Common-participant analyses in `analysis/08_common` |
| eTable 5D | Single MRI markers with joint pathology and structural adjustment in module 01, block `combined_AD_pathology_structure` |
| eTable 6 | Three-marker MRI model in `analysis/01_submission/diagnosis_fixed_pairwise_joint_mri.R` |
| eTable 7 and BAG age diagnostics | `analysis/12_age` and `analysis/02_frames/scripts/aux_numeric_checks.R` |
| eTables 8–9 | Clock residuals and technical covariates in module 01, with random-effects checks in `analysis/10_technical` |
| eTable 10 | Cell estimation, quality control and paired adjustment in `analysis/11_leukocytes` |
| eTable 11 | Scanner and acquisition models in `analysis/01_submission/diagnosis_fixed_scanner_protocol_sensitivity.R` |
| eTable 12 | Restricted groups and interactions in module 01, including `check_six.R` for joint diagnosis tests |
| eTables 13–14 | Cumulative differences in module 01 and memory comparisons in `analysis/09_baseline/age.R` |
| eTables 15–16A | Threshold worsening and diagnostic progression in module 01 |
| eTables 16B–17 | Prediction, pointwise AUC intervals and paired differences in `analysis/07_auc` |
| eMethods | Mortality and visit checks in `analysis/14_followup` |

This map identifies related analyses. The supplied scripts do not automate all figure production, eTable 18 diagnostics or manuscript table assembly. Historical plot filenames and intermediate labels can differ from manuscript numbering.

Figure 1 starts upstream of the analytical tables. Figure 2 uses archived nominal intervals and within-family q values. Figure 3 uses complete baseline markers. eFigure 1 draws on modules 01, 02 and 08. eFigure 2 draws on acquisition, random-effects and timing analyses in 01, 02 and 06. eFigure 3 uses restricted and interaction models in 01. eFigure 4 uses modules 01 and 09. eFigure 5 uses the clinical and prediction branches in 01 and 07. The original supplementary graphics are outside scope. The earlier diagnosis coding in eTable 18B prevents a single-factor interpretation of changes in BAG coefficients.

Module 02 diagnostics.py calculates clock correlations with age at blood collection and variance inflation factors in both populations. The archived eTable 18A values correspond to the 234-person preselection table. The eligible cohort has 232 participants. Keep the populations separate. Confirm the intended denominator before citing the diagnostics. The same script independently estimates the six exchangeable GEE results for eFigure 2.
