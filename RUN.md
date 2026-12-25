# Running the analysis checks

Use a clean copy in a private POSIX environment. See [environment/R.md](environment/R.md), [DATA_ACCESS.md](DATA_ACCESS.md) and [DATA_DICTIONARY.md](DATA_DICTIONARY.md). Use Python 3.12 with the packages in requirements.txt. Run without Python optimization. All work trees, temporary files, logs, scores and graphics must stay private.

## Clean start

Set INPUTS to a private directory containing the following exact relative paths. Preserve the export bytes. run.py verifies each whole-file SHA-256 before processing. The fixed5 covariate table is required under both names. Inputs under archived_inputs include comparator versions and the reduced reference scores. Primary and joint results supply historical random structures and comparison values. The two input groups serve different purposes.

- `00_inputs/adni_total_rebuilt_post_imaging_cognition_outcome_long.csv`
- `00_inputs/adni_total_rebuilt_subject_anchor_dxsum_fixed5.csv`
- `00_inputs/previous_rerun_tables/rerun_subject_covariates_dxsum_three_imaging.csv`
- `00_inputs/rerun_subject_covariates_dxsum_three_imaging_fixed5.csv`
- `AD_pathology_structural_MRI_adjustment_results.csv`
- `DNAm_clock_LMM_results.csv`
- `MRI_marker_LMM_results.csv`
- `archived_inputs/anchor.csv`
- `archived_inputs/biomarkers.csv`
- `archived_inputs/main_cov.csv`
- `archived_inputs/main_long.csv`
- `archived_inputs/old_anchor.csv`
- `archived_inputs/old_cov.csv`
- `archived_inputs/old_long.csv`
- `archived_inputs/oof.csv`
- `archived_inputs/scanner.csv`
- `interval_sensitivity_results.csv`
- `joint_MRI_pairwise_three_marker_LMM_results.csv`
- `matched_BAG_and_FA_provenance.csv`
- `scanner_adjusted_lmm_results_corrected.csv`

Set TMPDIR to a private writable folder without spaces and WORK to a new absolute path outside both INPUTS and the repository. Start at the repository root. Each run needs a new WORK. For the synthetic checks only, no study inputs are needed.

```sh
export ROOT="$PWD"
python3 -B tests/check.py
Rscript --vanilla tests/guard.R
python3 -B run.py "$INPUTS" "$WORK" --plots --cv
```

Omit --plots and --cv for the default frame, model, clinical and descriptive checks. Add --lmer in the primary R environment for the lmerTest branch. Under WORK, inspect profile/attempts.csv and the optional lmer/attempts.csv for both steps. The clinical directory holds logistic and Cox results. Under analysis/02_frames/results, fit_archive_branch_v4 holds conditional Table 2 and joint MRI checks. conditional.csv extends this check to the combined adjustment, timing windows and exploratory executive outcome. Inspect sample counts, warnings, unrounded differences and display precision independently. Internal numerical comparison flags alone cannot verify a printed number.

The plots option uses historical marker results for Figure 2 and marker records for Figure 3. The cv option runs reduced Cox training and compares the scores with frozen predictions. The paired analysis uses the frozen scores under analysis/07_auc, conditional on the validation of those predictions. It does not calculate the timeROC pointwise intervals.

The runner also creates clock_diagnostics.csv for both the preselection and eligible samples, and gee_independent.csv for a Gaussian exchangeable GEE with a participant sandwich covariance. These are independent calculations. Compare the GEE to the repaired output. The earlier failed GEE table has no usable estimates.

## Additional branches

Use the staged tree for additional checks. Do not rerun completed steps there. For separate low-level execution prepare a fresh private copy with the corresponding inputs, results, logs and checkpoints folders. Commands below assume the indicated module working directory.

```sh
export ROOT="$WORK"
cd "$ROOT" || exit 1
export BASE="$ROOT/analysis/02_frames/results/restricted"
export PRIMARY="$ROOT/analysis/01_submission/02_model_outputs/final_rebuilt_focused_BAG_FWF_PSMD_DNAm"
cd "$ROOT/analysis" || exit 1
```

Module 01 accepts data, a fresh destination and the mode profile, clinical, lmer or stability from the work root. Stability uses 1,000 participant resamples for a random-intercept sensitivity check. The optional legacy analysis scripts have their own inputs. Run them from analysis/01_submission in isolation.

- The three `diagnosis_fixed_*.R` scripts address joint MRI, technical covariates, subgroups, cumulative differences and scanner models. Supply `02_model_outputs/input_data/` with `adni_total_rebuilt_post_imaging_cognition_outcome_long.csv`, `adni_total_rebuilt_subject_anchor_dxsum_diagnosis_fixed.csv` and `rerun_subject_covariates_dxsum_three_imaging_diagnosis_fixed.csv`. Provide the archived primary_LMM_CDRSB_ADNIMEM_MMSE.csv and both marker result files in PRIMARY separately. Also provide `00_inputs/scanner_protocol_covariates_for_analysis.csv` and `00_inputs/imaging_BAG_source_vs_anchor_merge.csv`. Inspect `scanner_model1_corrected_alignment_check.csv`, the model failure log and both random-effects structures. An estimate can change with both adjustment and the random-effects structure. Keep failed fits missing.
- The earlier descriptive subset in `submitted_table1.py` requires the fixed5 and long files under 00_inputs and writes historical_subset.csv. It restricts CDR-SB contributors to complete MRI and baseline covariates. This optional command is for provenance only. Use the 232-person analysis described below for Table 1. Use the dedicated figure scripts at the end of this guide for Figures 2 and 3.

### eTable 5D

Inspect `combined_AD_pathology_structure` and `fit_lmm`. Check for the five fields `amy_pet_centiloids`, `csf_ab42_ab40_bl`, `csf_ptau_bl`, `fs_hippocampal_total_icv_resid` and `fs_ad_signature_thinning_z` alongside all primary covariates. Check factor coding, full column rank, retained fixed effects and absence of dropped columns for each of the six fits. Standardization uses the available outcome-specific assessment rows before the complete-covariate restriction. Models use maximum likelihood. Compare initial random slopes and any retained random-intercept fits separately for singularity, convergence and warnings. A combined `warning_flag` cannot attribute a warning to either step. Within each outcome and adjustment block, adjust the three unrounded MRI P values by Benjamini–Hochberg. The output is `combined_AD_pathology_structure.csv`. The three-marker MRI model in eTable 6 addresses a separate question.

### Diagnosis interactions

For the six joint tests in eTable 12B only, set `FIXED5_INPUTS` to the authorized directory with the cognitive long file and fixed5 covariates, and `DX_RESULTS` to a new private CSV path. The script creates a sibling directory for diagnostic files and model objects.

```sh
Rscript "$ROOT/analysis/01_submission/check_six.R" "$FIXED5_INPUTS" "$DX_RESULTS"
```

Inspect convergence, warnings and singularity. Diagnosis uses two simultaneous contrasts with Satterthwaite degrees of freedom. The binary PET tests are separate. The common-sample models in module 04 use a different population and mean structure.

## Model frames and sensitivity analyses

Except where indicated, run the commands from `$ROOT/analysis`. Preserve private references and stop if their versions or expected checks disagree.

1. In `$BASE/archived_inputs`, supply CSVs for main_long, main_cov, old_long, old_cov, anchor, old_anchor, biomarkers, scanner and oof, using the headers in `schemas`. Run `Rscript 02_frames/scripts/prepare_frames.R 02_frames`. Retain model frames, memberships and standardization outputs. Add `matched_BAG_and_FA_provenance.csv` in `BASE` for `Rscript 02_frames/scripts/aux_numeric_checks.R 02_frames`. Provide `02_frames/results/source_manifest.csv` with columns `role` and `relative_path`, mapping main_ref, joint_ref and scan_ref to files relative to `BASE`. Use `Rscript 02_frames/scripts/fit_original.R 02_frames archive_branch_v4` in a fresh copy to create `02_frames/results/fit_archive_branch_v4`.
2. For Table 1, run `python3 09_baseline/table1.py 02_frames 09_baseline`. For Figure 3 verification and eTable 14 use `Rscript 09_baseline/pearson.R 02_frames 09_baseline` and `Rscript 09_baseline/age.R 02_frames "$PRIMARY" 09_baseline`.
3. Within `03_matched`, run `Rscript scripts/validate.R` and then `Rscript scripts/analyze.R`. Within `04_cr2`, run `Rscript scripts/validate_cr2.R` and `Rscript scripts/run_cr2.R official`. Preserve the validation markers. Run `Rscript 05_initial/compare.R` for direct comparisons. For the extended bridge run `Rscript 05_initial/audit.R 05_initial` from `analysis`.
4. For batch adjustment, set `TECH_TSV` to a private tab-separated file containing key, description and absolute path columns. Provide L05 for technical data, M08 for clock results and L13 for earlier technical results. Run `Rscript 10_technical/batch.R "$PWD/10_technical" "$PWD/02_frames" "$TECH_TSV"`. For eTable 2 use `Rscript 06_random/scripts/run.R "$PWD/02_frames" "$PWD/02_frames/results/fit_archive_branch_v4" "$PWD/10_technical" "$PRIMARY" "$PWD/06_random"`.
5. For eTable 5A–C run `Rscript 08_common/common.R 02_frames 01_submission 08_common/results` and then `Rscript 08_common/select.R 08_common/results`.
6. Within `11_leukocytes`, supply the approved `cells/master.csv`. Run `Rscript code/model.R base` and `Rscript code/model.R adjusted`. Preserve both QC populations. The optional cell estimation helpers use private IDAT and RUN directories, `cells/mapping.csv`, `cells/reference.rds` and pilot and batch lists.
7. Within `12_age`, supply `clinical_index.csv` with RID, cohort coded clinical, ImageID, acq_date, mri_age and sex, as well as the archived `clinical_age.csv`. Run `Rscript sensitivity.R`, `Rscript confirm.R` and `Rscript ef.R`. The scripts source clinical.R and age_models.R as complete files.
8. Within `13_diffusion`, create results and figures and run `Rscript tissue_FA_ModelA.R "$BASE" results` and `Rscript technical_agreement.R results figures < pairs.csv`. Paired fields are uid, person, date, single and multi.
9. Within `14_followup`, set `Z` to the authorized trusted ADNIMERGE2 0.1.4 source archive and run `Rscript verify.R` for mortality checks.

## Dementia prediction and AUCs

These are separate operations. Use existing verified outputs for the targeted checks when available.

- **Training.** Within `07_auc`, set `DEMENTIA_BASE_MODEL=reduced` and export `DEMENTIA_AUDIT_DATA_DIR` and `DEMENTIA_AUDIT_OUT_DIR` as private input and output directories. The former requires `adni_total_rebuilt_subject_anchor_dxsum_fixed5.csv` and fixed5 covariates named `rerun_subject_covariates_dxsum_three_imaging.csv`. Set `FROZEN_OOF` to the archived long reduced `mean_OOF_predictions.csv` for score validation. Run `Rscript scripts/audit_incident_dementia_prediction.R --scores-only` only when reproducing out-of-fold prediction.
- **Paired differences.** Within `07_auc`, `Rscript scripts/auc.R` produces 2,000 participant resamples using the full module 02 prediction frame and long reference scores. `Rscript scripts/third_contrast.R` reads the saved blocks and summary to obtain the third contrast.
- **Archive and interval verification.** The command below requires the wide prediction file with at least the six fields listed in `schemas/oof_wide.csv`, 20 paired RDS blocks, and the summary with three AUCs followed by two adjacent differences in estimate, lower and upper columns. The output directory must exist and be private. The check verifies the archived draws and calculates the three AUCs without regeneration of all draws.
- **AUC intervals only.** The second command uses the `paired.csv` from `verify_timeROC.R`, including valid and failed counts. Use a separate fresh private directory. This check attaches survival before timeROC, selects the three-year pointwise confidence interval and checks percentage units before conversion. Do not use the summary from `third_contrast.R` as this input.

```sh
Rscript "$ROOT/analysis/07_auc/scripts/verify_timeROC.R" "$WIDE_OOF" "$BLOCK_DIR" "$AUC_SUMMARY" "$VERIFY_DIR"
Rscript "$ROOT/analysis/07_auc/scripts/resume_timeROC.R" "$WIDE_OOF" "$VERIFY_DIR/paired.csv" "$INTERVAL_DIR"
```

## Figure and PET checks

The figure verification environment used Python 3.12.3, numpy 1.26.4, pandas 2.1.4, scipy 1.11.4, matplotlib 3.6.3 and Pillow 10.2.0. Set `FIGURE_INPUTS` to a private directory containing `baseline232.csv`, `DNAm_clock_LMM_results.csv` and `MRI_marker_LMM_results.csv`. Set `FIGURE_WORK` to a fresh empty private directory. For manuscript typography, export `FIGURE_FONTS` as a licensed directory containing arial.ttf and arialbd.ttf. Otherwise rendering uses DejaVu Sans.

```sh
cd "$FIGURE_WORK" || exit 1
python3 "$ROOT/figures/inputs.py" "$FIGURE_INPUTS"
python3 "$ROOT/figures/figure2.py"
python3 "$ROOT/figures/figure3.py"
```

The input builder writes `forest.csv` and `matrix.csv`. Each plot script writes TIFF, PNG, SVG and PDF. For aggregate counts and percentages at inclusive PET thresholds of 24 and 24.1 Centiloids, run `python3 "$ROOT/analysis/pet_threshold.py" "$FIXED5_INPUTS/rerun_subject_covariates_dxsum_three_imaging_fixed5.csv"`. The PET helper writes aggregate results to standard output.
