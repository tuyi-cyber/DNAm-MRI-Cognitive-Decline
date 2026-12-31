# Smoking history sensitivity analysis and cognitive assessment timing

This module uses the frozen model frames and visit records from [module 02](../analysis/02_frames/scripts/prepare_frames.R). The smoking analysis compares 16 pairs of longitudinal models. The timing check independently summarizes the interval to the first eligible visit for three outcomes. These scripts run separately from the main workflow.

## Environment and files

The analyses used R 4.3.3 on 64-bit Linux with the standard R distribution, including `stats` and `utils`. No additional R packages are required. The fitting engine implements Gaussian profile maximum likelihood in R. It uses numerical Satterthwaite degrees of freedom for two-sided t tests and Wald 95% confidence limits (estimate ± 1.96 SE).

| File | Purpose |
| --- | --- |
| [smoking.R](smoking.R) | Check participant and visit alignment, fit each model pair and adjust P values. |
| [profile_lmm.R](profile_lmm.R) | Estimate the primary models and record all optimization attempts. |
| [confirm_slopes.R](confirm_slopes.R) | Check the 14 fits that include a random slope. |
| [profile_check.R](profile_check.R) | Implement the auxiliary optimizer tolerances and solution selection rule. |
| [timing.R](timing.R) | Check MRI and visit dates, then summarize intervals by outcome and sample. |
| [smoking_template.csv](smoking_template.csv) | Provide the two required column names without participant records. |

## Private inputs

Apply for ADNI access through the ADNI/LONI archive and follow [DATA_ACCESS.md](../DATA_ACCESS.md). Reproduction requires the version-matched study extracts and mappings. Keep all data, working files, logs and outputs outside the public checkout. Load serialized R objects only from a trusted source.

Use the private `WORK` directory described in [RUN.md](../RUN.md). The module expects the following files relative to that directory.

```text
smoking.csv
analysis/02_frames/results/
  standardization.csv
  restricted/
    baseline232.csv
    model_frames.rds
    long_cdr_cdrsb.csv
    long_cog_ADNI_MEM.csv
    long_cog_ADNI_EF.csv
    common11_cdr_cdrsb.csv
    common11_cog_ADNI_MEM.csv
    common11_cog_ADNI_EF.csv
    archived_inputs/
      main_cov.csv
      main_long.csv
      scanner.csv
```

**Smoking history.** Copy `smoking_template.csv` to `$WORK/smoking.csv`. Enter one record for each of the 232 study participants, including those without an eligible visit for a particular outcome. Use the numeric study identifier in `RID` and an integer in `smoking_history` (0 for no history, 1 for a history of smoking). Exclude reference-only participants. Keep the exact column order. The scripts match by identifier and check for missing values, duplicate identifiers, unmatched participants and invalid codes. Use recorded history, without substituting smoking intensity or a methylation-derived proxy.

**Model inputs.** The model frame list uses keys formed by the outcome and marker names separated by one space. Preserve the original `source_row`, `RID`, `cog_date`, `value`, baseline score, time, covariates, marker and `_z` columns. The scripts compare the frames with the outcome-specific long files and check frozen z scores against `historical_mean` and `historical_sd` on the primary rows in `standardization.csv`. The expected CDR-SB sample has 209 participants and 760 visits. ADNI-MEM has 206 participants and 684 visits.

**Timing inputs.** Use ISO calendar dates (`YYYY-MM-DD`). Retain the original row order in `main_long.csv` because `source_row` indexes that file from one. The script checks the baseline DTI date against `main_cov.csv` and links both T1 and DTI acquisitions to `scanner.csv` using `RID_420`, `sequence_type`, `acq_date` and available image identifiers. It requires the three long files and their corresponding `common11_` files. It runs independently of smoking history and model fitting.

## Execution

Set `WORK` to the absolute path of the private workspace. Run these shell commands from the repository root with a new output directory. The two model entry points locate their respective helper scripts in the same directory as the entry point.

```sh
frames="${WORK:?Set WORK to the private workspace}/analysis/02_frames/results/restricted"
out="$WORK/smoking_results"
mkdir "$out" &&
Rscript --vanilla smoking_sensitivity/smoking.R "$frames" "$out" "$WORK/smoking.csv" &&
Rscript --vanilla smoking_sensitivity/confirm_slopes.R "$frames" "$out" "$WORK/smoking.csv" &&
Rscript --vanilla smoking_sensitivity/timing.R "$frames" "$out"
```

For timing alone, define `frames` and `out`, create a new output directory and run only the final command. The model scripts also accept a single hyphen as the third argument to read the two-column CSV from standard input.

## Models and interpretation

For Horvath, Hannum, PhenoAge, GrimAge, GrimAge2, DunedinPACE, Skin and Blood, and PCBrainAge, the target coefficient is the interaction between time since baseline MRI in years and the frozen standardized clock. Both fits include the baseline outcome score as a fixed effect and retain that observation. Age at MRI, sex, education, APOE ε4 carrier status, baseline diagnosis and the blood-to-MRI interval enter as main effects. The extended model adds only `smoking_history` and `time_from_first_dti_years:smoking_history`.

The CDR-SB models use correlated participant-specific random intercepts and slopes except for PhenoAge. The PhenoAge model for CDR-SB and all ADNI-MEM models use random intercepts alone. Both fits in each pair use identical visits, scaling and random effects. Benjamini–Hochberg adjustment uses the eight unrounded clock interaction P values separately for each outcome and adjustment status. The smoking interaction does not enter these four families.

## Outputs and diagnostics

| Output | Contents |
| --- | --- |
| `models.csv` | 32 fits keyed by `outcome`, `clock` and `adjusted` (0 original, 1 extended). Compare `term`, `beta`, `SE`, `CI_lower`, `CI_upper`, `df`, `p_value`, `q`, `n_participants`, `n_observations` and `random_formula`. |
| `optimizer_attempts.csv` | Four starts or search intervals per fit, with the selected solution, return codes and warnings. |
| `secondary_models.csv`, `secondary_attempts.csv` | Auxiliary estimates and optimization traces for the random-slope fits. Retain the primary estimates and BH adjustments. |
| `timing_recomputed.csv` | Six rows indexed by `outcome` and `sample`, including `N`, `visits`, `same_day`, `median`, `Q1`, `Q3`, `min`, `max`, `median_time_days` and mismatch counts. |

Review `opt_code`, `opt_message`, `warnings`, `singular`, `projected_gradient_max` and `min_hessian_eigen` together. The boundary threshold is 1e-4 on the relative Cholesky diagonal. Diagnostic flags use a projected gradient above 0.002 and a minimum variance Hessian eigenvalue at or below 1e-8.

The primary random-slope search uses relative and parameter tolerances of 1e-13 and 1e-10. The auxiliary check uses 1e-10 and 1e-8. Among solutions within 1e-8 deviance of the minimum, the check prefers a zero return code and a projected gradient below 0.002. A successful auxiliary check leaves the primary optimization status unchanged.

For each outcome, `eligible` includes all participants with an eligible assessment. `common11` restricts that group to complete data on all eight clocks and three MRI markers. Each participant contributes one earliest valid assessment on or after baseline MRI within each summary. The interval is the assessment date minus the baseline DTI date, with same-day visits counted as zero. The script checks calendar days against `time_from_first_dti_years` multiplied by 365.25. Fields ending in `_if_plus_one` describe a hypothetical counting convention only. The timing check leaves the model time variable unchanged.
