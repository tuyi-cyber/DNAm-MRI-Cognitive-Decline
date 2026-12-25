# Input conventions
The 15 schema files specify variable names only. They do not define all required files. Preserve case, row order and units. Validate cohort-specific encodings with the authorized source dictionary. RID is the participant join key. Visit codes and dates identify outcomes within participant. One anchor row identifies the selected blood sample and eligible imaging visit. baseline232 and master are participant-level. main_long, old_long and outcome-specific tables are visit-level. main_cov and old_cov belong to different analysis releases. Biomarkers, scanner and matching tables hold modality-specific covariates and linkage information. `oof.csv` holds one row per participant and model with a held-out mean score. `oof_wide.csv` gives the six fields needed for targeted timeROC checks, one row per participant. The full prediction frame produced by module 02 includes additional timing and clinical fields.

Time is in years since first qualifying diffusion MRI. CDR-SB is measured in points, ADNI-MEM and ADNI-EF in composite-score units. The reported longitudinal coefficient is the marker-by-time interaction per model-specific standard deviation. BAG is age-corrected in years. Primary FWF is single-shell. Preserve native PSMD for analysis. Cell fractions are on a 0–1 scale, with no renormalization. Include and strict are separate analysis flags. Keep missing values distinct from zero. No dummy participants are provided.

## Templates

- `anchor.csv` (48 columns)
- `baseline232.csv` (55 columns)
- `biomarkers.csv` (28 columns)
- `long_cdr_cdrsb.csv` (48 columns)
- `main_cov.csv` (41 columns)
- `main_long.csv` (40 columns)
- `master.csv` (52 columns)
- `matched_BAG_and_FA_provenance.csv` (22 columns)
- `matched_methylation_technical.csv` (6 columns)
- `old_anchor.csv` (48 columns)
- `old_cov.csv` (41 columns)
- `old_long.csv` (13 columns)
- `oof.csv` (5 columns)
- `oof_wide.csv` (6 columns)
- `scanner.csv` (45 columns)

## Model fields

The fixed5 aliases have the main_cov layout. Use female and apoe4_carrier as binary indicators and baseline_diagnosis_dxsum as CN, MCI or Dementia with CN as reference. Preserve educ in years, first_dti_age in years at MRI and first_dti_time_from_dnam_years as elapsed days divided by 365.25. Use the same divisor for time_from_first_dti_years. FWF is a fraction and PSMD is in square millimeters per second. Use original visit order to resolve same-date ties. Keep the first observed outcome in the series and as a fixed covariate. The primary model excludes its interaction with time.

The pathology block needs amy_pet_centiloids, csf_ab42_ab40_bl, csf_ptau_bl, fs_hippocampal_total_icv_resid and fs_ad_signature_thinning_z. Reference models require the original outcome, marker_var, domain, random_effects, counts, coefficients, standard errors, limits, P values and applicable q values. Preserve adjustment_block, joint_model and sample_restriction where applicable. The age confirmation input requires RID, first_bag_correction_method, first_bag_mri_age_corrected_file, first_bag_cncorrected_pyment3, first_bag_image_id, first_bag_uncorrected_pyment3 and first_brain_age_pyment3. Array adjustment requires DateDrawn, the original eight clocks and include and strict flags. Never infer missing dates from export names.

The fixed5 participant table precedes the imaging eligibility filter. Use baseline232 for eligible baseline summaries and the complete-marker subset for the correlation figure. Clock diagnostics in module 02 label both populations explicitly.
