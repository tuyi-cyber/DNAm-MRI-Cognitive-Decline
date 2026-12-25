# Evidence and limits

The verification run used frozen data to reconstruct Table 1, the primary and joint models conditional on their recorded random structures, the clinical endpoints, the reduced repeated cross-validation, conditional paired differences, and the inputs to Figures 2 and 3. The profile optimizer can select a different random structure for some markers, including CDR-SB with FWF. Retain both results for review. The historical lmerTest selection and pointwise timeROC runs require separate environments.

Models use ML, nominal Wald limits and two-sided Satterthwaite tests. The original single-marker rule tries a random slope first and uses a random intercept alone after an absent fit or singular fit at tolerance 1e-4. A warning alone does not trigger fallback. The original combined-adjustment log pooled warnings across attempts. Individual negative eigenvalue warnings cannot be attributed to one step retrospectively. CR2 and matched-observation checks are sensitivity analyses.

The clinical risk set starts at MRI. Diagnosis is used in eligibility. The reduced prediction model starts with age, sex, education and APOE status. It adds continuous PET and two CSF measures, then the three MRI markers. The models share stratified folds. The marginal censoring calculation uses three-year cases and participants followed beyond the horizon. Fixed-score paired intervals exclude retraining variability. Diagnostic extract comparability, mortality inputs and adjusted leukocyte models remain incompletely verified.

## Earlier targeted checks



- Six diagnosis interactions used two simultaneous three-way contrasts, Satterthwaite degrees of freedom and Benjamini–Hochberg adjustment across three MRI markers per outcome with lmerTest 3.1-3. PET tests form separate families.
- Three cumulative/dynamic AUCs and their pointwise 95% intervals used timeROC 0.4 with survival attached. Archive checks and the AUC interval calculations were performed in separate sessions. Paired percentile intervals for differences used 2,000 archived participant resamples conditional on fixed out-of-fold scores. They exclude training variability.
- The Figure 2 and 3 scripts were tested separately on private inputs. Figure 2 requires 11 rows per outcome, ordered by clock then MRI marker, with full-precision coefficients, nominal confidence limits and original within-family q values. Figure 3 requires an 11 × 11 Pearson matrix from 211 complete marker records. The input builder assigns the same marker labels to both plots. The independent R comparison uses `correlation_input_reconstruction.csv` in the frame results folder.
- The PET helper compares recorded Centiloids at two inclusive thresholds. It does not convert tracers or refit models.

Independent checks also covered exchangeable Gaussian GEE and clock diagnostics. The historical clock correlations with age and variance inflation factors use the earlier preselection denominator. The intended reporting population needs review.
